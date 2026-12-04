//! rusolve: relax-and-fix start heuristic for planning MIPs with a time axis (lever `mip_relax_fix`).
//!
//! Not in HiGHS. The time axis is declared through column names: the period of a column is a
//! numeric token of its name (`mip_relax_fix_index` picks which, counted from the end; tokens are
//! the maximal digit runs, so `x_3_5` and `x[3,5]` both give 5 for index 1). The heuristic runs on
//! the original model before presolve, at the place where a user start is handled, so every front
//! end gets it, and installs its point as a start through `Highs::set_solution`; the MIP adopts the
//! start only if its own feasibility check accepts it.
//!
//! Sources:
//! - Relax-and-fix: Pochet and Wolsey, "Production Planning by Mixed Integer Programming",
//!   Springer 2006, ch. 3 and 4. In window k the integer columns of earlier windows are fixed at the
//!   values found so far, those of window k stay integer and later ones are relaxed to continuous
//!   (`mip_relax_fix_future` = 0) or, with `mip_relax_fix_future` = 1, dropped together with every
//!   row that touches a dropped column, which keeps the sub-problems small when the root LP is the
//!   wall. Dropping a row that links the window to the future is a relaxation of the window and
//!   never makes it infeasible; the last window holds every row and column, so the point it returns
//!   is feasible for the whole model.
//! - Backing off: a window that is infeasible is retried once with the previous window unfixed
//!   (merged into the current one); with the future dropped, a last retry keeps it relaxed, since
//!   the dropped rows are where a window looks ahead; if that fails too nothing is installed.
//! - Improvement: Helber and Sahling, "A fix-and-optimize approach for the multi-level capacitated
//!   lot sizing problem", Int. J. Production Economics 123 (2010): free the integers of one
//!   window, then of two neighbouring windows, fix all others at the incumbent, re-solve, keep
//!   improvements. The incumbent is passed to each sub-problem as its start, so a sub-solve never
//!   returns a worse point.
//! - Rolling horizon on a MILP of operating decisions over time (the same shortening of the
//!   horizon): Marquant, Evins and Carmeliet, "Reducing computation time with a rolling horizon
//!   approach applied to a MILP formulation of multiple urban energy hub systems", Procedia
//!   Computer Science 51 (2015) 2137-2146. That paper treats energy hubs, not unit commitment;
//!   applying the windows to unit commitment is ours.
//!
//! Choices the sources leave open:
//! - Columns with no period token (global columns) stay as they are in every window (integer stays
//!   integer, continuous stays continuous) and are never fixed by the windows: a value picked before
//!   the later periods are seen would only constrain them, and the last window decides them. In the
//!   improvement passes they are free in every sub-problem.
//! - A continuous column with a period belongs to the window of the first integer period at or
//!   after its own (the last window past the end).
//! - The heuristic's time counts against the solve's `time_limit`: it may use `mip_relax_fix_time_frac`
//!   of it, and what it uses is taken off the limit the MIP then gets. With no finite limit the
//!   base is 240 s.
//! - Window sub-problems are solved to a relative gap of 1 %, improvement sub-problems to 0.1 %; a
//!   good start needs no tighter proof and the MIP proves the rest.
//!
//! Determinism. What decides when a sub-solve and each phase ends is deterministic: a node limit
//! per sub-problem (`WINDOW_NODES`, `IMPROVE_NODES`), a work limit per sub-problem in the MIP's
//! work units (`work.rs`: the simplex synthetic ticks, propagation and local-search units, which do
//! not depend on the machine), and one work budget per phase (`CONSTRUCT_SHARE` of
//! `WORK_PER_SECOND` x the heuristic's time share for the windows, the rest for the improvement
//! passes; a window gets a third of what is left of the construction budget, a half and then all
//! for the last two, and the passes also end after two sweeps without improvement). The only clock
//! is a backstop: every sub-solve gets the whole time the heuristic has left as its time limit. A
//! window's work limit ends its search only once it holds a point (a window must return one), so
//! a window may overrun its limit, by the root LP of the window at least. Guarantee: for a given
//! `random_seed`, model and options the sub-problems, their order and their stopping points are
//! the same on every machine and under any load, as long as the clock backstop does not bind;
//! `stats.phases.relax_fix.clock_bound` is set whenever the deadline passed during or between
//! sub-solves, whatever status the sub-solve reported, and then the start may depend on speed.
//! Whether it binds depends on the model, because the budget does not control the root LPs of the
//! windows or how far a sub-solve runs past its work limit before the MIP first tests it. Measured
//! (one run alone and two copies pinned to one core, identical stats in both): the pool lot-sizing
//! instances use 1.2 s alone and 2.4 s pinned of a 7.5 s share; `uc_rts_gmlc_20200127` (windows
//! keep the whole future, so each starts with the root LP of the full model) uses 25 s alone and
//! 55 s pinned, so give such a model a share of at least 90 s, or use `mip_relax_fix_future` = 1.
//!
//! With the lever off none of this runs. Every sub-solve is single threaded and uses the run's seed.

use crate::lp_data::highs_run::Highs;
use crate::prelude::*;
use std::time::Instant;

/// What one run of the heuristic did; reported in the log line and in `stats.phases.relax_fix`.
#[derive(Clone, Debug, Default)]
pub struct RelaxFixStats {
    /// Distinct periods among the integer columns.
    pub periods: i64,
    /// Windows of the construction (0 when it declined).
    pub windows: i64,
    /// Sub-problems solved, backed-off retries and improvement solves included.
    pub sub_solves: i64,
    /// Objective of the point the construction found (NaN: none).
    pub construction_objective: f64,
    /// Objective of the final point after the improvement passes (NaN: none).
    pub objective: f64,
    pub time_s: f64,
    /// Work units (`work.rs`) of all sub-solves.
    pub work: u64,
    /// The time backstop cut a sub-solve or kept one from starting: the result may depend on the
    /// speed of the machine.
    pub clock_bound: bool,
    /// A start was handed to `set_solution`.
    pub installed: bool,
    /// Why nothing was installed, or "ok".
    pub status: String,
}

/// Node limits of the sub-problems; with the work budgets below they decide when a sub-solve ends
/// (the time limit of a sub-solve is the whole time the heuristic has left, a backstop).
const WINDOW_NODES: HighsInt = 2000;
const IMPROVE_NODES: HighsInt = 500;
/// Work budget (the MIP's deterministic work counter, `work.rs`) per second of the heuristic's
/// time share, for all sub-solves together. One second is about 5e8 units on the lot-sizing and
/// unit-commitment pools; the budget is a fifth of that, so that on a model whose sub-problems stay
/// under their limits the budget binds before the clock does, with headroom for a loaded machine.
const WORK_PER_SECOND: f64 = 1.0e8;
/// The share of that budget for the windows; the improvement passes get the rest.
const CONSTRUCT_SHARE: f64 = 0.6;

enum Sub {
    Solved(Vec<f64>, f64),
    Infeasible,
    /// No point; the reason is for the log line.
    Failed(String),
}

/// Period of a column name: the `index`-th maximal digit run counted from the end (1 = last).
pub(crate) fn period_of(name: &str, index: usize) -> Option<i64> {
    let mut runs: Vec<&str> = Vec::new();
    let bytes = name.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i].is_ascii_digit() {
            let s = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            runs.push(&name[s..i]);
        } else {
            i += 1;
        }
    }
    if index == 0 || index > runs.len() {
        return None;
    }
    runs[runs.len() - index].parse::<i64>().ok()
}

/// How a column enters a sub-problem.
#[derive(Clone, Copy, PartialEq)]
enum Mode {
    /// With its own type and bounds.
    Keep,
    /// Fixed at the value.
    Fix(f64),
    /// Integrality dropped.
    Relax,
}

fn objective_of(lp: &HighsLp, x: &[f64]) -> f64 {
    let mut o = lp.offset_;
    for j in 0..lp.num_col_ as usize {
        o += lp.col_cost_[j] * x[j];
    }
    o
}

/// Rows and bounds respected to 1e-6 (scaled by the size of the bound).
fn point_is_feasible(lp: &HighsLp, x: &[f64]) -> bool {
    let n = lp.num_col_ as usize;
    let mut act = vec![0.0f64; lp.num_row_ as usize];
    for j in 0..n {
        let tol = 1e-6 * (1.0 + x[j].abs());
        if x[j] < lp.col_lower_[j] - tol || x[j] > lp.col_upper_[j] + tol {
            return false;
        }
        for k in lp.a_matrix_.start_[j] as usize..lp.a_matrix_.start_[j + 1] as usize {
            act[lp.a_matrix_.index_[k] as usize] += lp.a_matrix_.value_[k] * x[j];
        }
    }
    for (i, a) in act.iter().enumerate() {
        let tol = 1e-6 * (1.0 + a.abs());
        if *a < lp.row_lower_[i] - tol || *a > lp.row_upper_[i] + tol {
            return false;
        }
    }
    true
}

/// The sub-LP over the columns and rows kept, with the columns' modes applied.
fn build_sub(lp: &HighsLp, mode: &[Mode], keep_col: &[bool], keep_row: &[bool]) -> HighsLp {
    let mut row_map = vec![-1 as HighsInt; lp.num_row_ as usize];
    let mut sub = HighsLp::default();
    for i in 0..lp.num_row_ as usize {
        if keep_row[i] {
            row_map[i] = sub.num_row_;
            sub.num_row_ += 1;
            sub.row_lower_.push(lp.row_lower_[i]);
            sub.row_upper_.push(lp.row_upper_[i]);
        }
    }
    for j in 0..lp.num_col_ as usize {
        if !keep_col[j] {
            continue;
        }
        sub.num_col_ += 1;
        sub.col_cost_.push(lp.col_cost_[j]);
        let int = lp.integrality_[j];
        match mode[j] {
            Mode::Keep => {
                sub.col_lower_.push(lp.col_lower_[j]);
                sub.col_upper_.push(lp.col_upper_[j]);
                sub.integrality_.push(int);
            }
            Mode::Fix(v) => {
                sub.col_lower_.push(v);
                sub.col_upper_.push(v);
                sub.integrality_.push(HighsVarType::kContinuous);
            }
            Mode::Relax => {
                sub.col_lower_.push(lp.col_lower_[j]);
                sub.col_upper_.push(lp.col_upper_[j]);
                sub.integrality_.push(HighsVarType::kContinuous);
            }
        }
        for k in lp.a_matrix_.start_[j] as usize..lp.a_matrix_.start_[j + 1] as usize {
            let r = row_map[lp.a_matrix_.index_[k] as usize];
            if r >= 0 {
                sub.a_matrix_.index_.push(r);
                sub.a_matrix_.value_.push(lp.a_matrix_.value_[k]);
            }
        }
        sub.a_matrix_
            .start_
            .push(sub.a_matrix_.index_.len() as HighsInt);
    }
    sub.sense_ = lp.sense_;
    sub.offset_ = lp.offset_;
    sub.a_matrix_.format_ = MatrixFormat::kColwise;
    sub.a_matrix_.num_col_ = sub.num_col_;
    sub.a_matrix_.num_row_ = sub.num_row_;
    sub
}

struct Ctx {
    options: HighsOptions,
    sub_solves: i64,
    /// Work units of all sub-solves so far.
    work: u64,
    /// A sub-solve ended on the time limit or found no time to start.
    clock_bound: bool,
    deadline: Instant,
}

impl Ctx {
    /// Solve a sub-problem with the lever off, one thread, no output, stopping at `work_limit` work
    /// units or `nodes` nodes, whichever comes first.
    fn solve(
        &mut self,
        sub: HighsLp,
        work_limit: u64,
        gap: f64,
        nodes: HighsInt,
        start: Option<&[f64]>,
    ) -> Sub {
        // the time limit is the whole time left to the heuristic: a backstop, never the budget
        let seconds = self
            .deadline
            .saturating_duration_since(Instant::now())
            .as_secs_f64();
        if seconds < 0.05 {
            self.clock_bound = true;
            return Sub::Failed("no time left".to_string());
        }
        let mut o = self.options.clone();
        o.mip_relax_fix = false;
        o.threads = 1;
        o.time_limit = seconds;
        o.mip_rel_gap = gap;
        o.mip_max_nodes = nodes;
        o.solve_relaxation = false;
        o.mip_racing_threads = 0;
        o.mip_improving_solution_file = String::new();
        o.output_flag = false;
        o.log_to_console = false;
        o.sync_log_options();
        o.user_objective_scale = 0;
        o.user_bound_scale = 0;
        o.mip_branch_oracle_file = String::new();
        o.mip_branch_oracle_log = String::new();
        o.mip_node_trace_file = String::new();
        o.mip_debug_solution_file = String::new();
        let mut h = Highs::with_options(o);
        h.mip_work_limit_ = Some(work_limit.max(1));
        if h.pass_model(sub) == HighsStatus::kError {
            return Sub::Failed("a sub-problem was rejected".to_string());
        }
        if let Some(s) = start {
            let sol = HighsSolution {
                col_value: s.to_vec(),
                ..HighsSolution::default()
            };
            h.set_solution(&sol);
        }
        self.sub_solves += 1;
        h.run();
        self.work += h.mip_stats_.as_ref().map_or(0, |m| m.work);
        // the clock cut the sub-solve if it ran out: the status alone does not say so, because the
        // MIP tests its work limit before its time limit and then reports a solution limit
        if h.get_model_status() == HighsModelStatus::kTimeLimit || Instant::now() >= self.deadline {
            self.clock_bound = true;
        }
        if h.get_info().primal_solution_status == kSolutionStatusFeasible
            && h.get_solution().col_value.len() == h.get_lp().num_col_ as usize
        {
            return Sub::Solved(
                h.get_solution().col_value.clone(),
                h.get_info().objective_function_value,
            );
        }
        match h.get_model_status() {
            HighsModelStatus::kInfeasible => Sub::Infeasible,
            m => Sub::Failed(h.model_status_to_string(m).to_lowercase()),
        }
    }
}

/// The windows of a horizon of `p` periods: (first integer rank, one past the last) for each.
fn windows_of(p: usize, w: usize, overlap: usize) -> Vec<(usize, usize)> {
    let w = w.clamp(1, p - 1);
    let step = (w - overlap.min(w - 1)).max(1);
    let mut v = Vec::new();
    let mut lo = 0;
    loop {
        let hi = lo + w;
        if hi >= p {
            v.push((lo, p));
            break;
        }
        v.push((lo, hi));
        lo += step;
    }
    v
}

impl Highs {
    /// Run the heuristic on `model_lp_` and, when it found a point, install it as the user start.
    /// Returns what it did, or `None` when the lever does not apply (not a MIP, a start is
    /// already set, a nested run).
    pub(crate) fn relax_fix_start(&mut self) -> Option<RelaxFixStats> {
        if !self.options_.mip_relax_fix
            || self.solution_.value_valid
            || !self.model_lp_.is_mip()
            || self.options_.solve_relaxation
            || self.model_hessian_.dim_ > 0
        {
            return None;
        }
        let t0 = Instant::now();
        let mut st = RelaxFixStats {
            construction_objective: f64::NAN,
            objective: f64::NAN,
            status: "ok".to_string(),
            ..Default::default()
        };
        let mut lp = self.model_lp_.clone();
        lp.ensure_colwise();
        let n = lp.num_col_ as usize;
        let log = |h: &Highs, st: &RelaxFixStats| {
            crate::highs_log_user!(
                &h.options_.log_options,
                HighsLogType::kInfo,
                "relax-and-fix: {} (periods {}, windows {}, sub-solves {}, objective {}, {:.2}s{})\n",
                if st.installed {
                    "start installed".to_string()
                } else {
                    format!("no start: {}", st.status)
                },
                st.periods,
                st.windows,
                st.sub_solves,
                crate::util::c_printf::c_fmt_g(st.objective, 10),
                st.time_s,
                if st.clock_bound {
                    ", time backstop reached: the start depends on machine speed"
                } else {
                    ""
                }
            );
        };
        let decline = |h: &Highs, mut st: RelaxFixStats, why: &str| {
            st.status = why.to_string();
            st.time_s = t0.elapsed().as_secs_f64();
            log(h, &st);
            Some(st)
        };
        if lp.col_names_.len() != n {
            return decline(self, st, "the columns have no names");
        }
        if lp.integrality_.iter().any(|t| {
            matches!(
                t,
                HighsVarType::kSemiContinuous | HighsVarType::kSemiInteger
            )
        }) {
            return decline(self, st, "semi-continuous columns");
        }
        let is_int =
            |t: HighsVarType| matches!(t, HighsVarType::kInteger | HighsVarType::kImplicitInteger);
        let index = self.options_.mip_relax_fix_index.max(1) as usize;
        let period: Vec<Option<i64>> = lp.col_names_.iter().map(|s| period_of(s, index)).collect();
        let mut distinct: Vec<i64> = (0..n)
            .filter(|&j| is_int(lp.integrality_[j]))
            .filter_map(|j| period[j])
            .collect();
        distinct.sort_unstable();
        distinct.dedup();
        let p = distinct.len();
        st.periods = p as i64;
        if p < 2 {
            return decline(self, st, "fewer than 2 periods among the integer columns");
        }
        // rank of a column: the first integer period at or after its own, the last one past the end
        let rank: Vec<Option<usize>> = period
            .iter()
            .map(|pe| pe.map(|v| distinct.partition_point(|&d| d < v).min(p - 1)))
            .collect();
        let w_opt = self.options_.mip_relax_fix_window.max(0) as usize;
        let w = if w_opt > 0 { w_opt } else { p.div_ceil(8) };
        let wins = windows_of(p, w, self.options_.mip_relax_fix_overlap.max(0) as usize);
        st.windows = wins.len() as i64;
        let step = if wins.len() > 1 {
            wins[1].0 - wins[0].0
        } else {
            1
        };
        let width = wins[0].1 - wins[0].0;

        let limit = self.options_.time_limit;
        let base = if limit.is_finite() { limit } else { 240.0 };
        let total = (self.options_.mip_relax_fix_time_frac.clamp(0.0, 1.0) * base).max(0.0);
        let deadline = t0 + std::time::Duration::from_secs_f64(total);
        // deterministic budgets in the MIP's work units: construction and improvement each have
        // their own, so a hard construction cannot starve the improvement passes
        let work_total = WORK_PER_SECOND * total;
        let build_budget = (CONSTRUCT_SHARE * work_total) as u64;
        let improve_budget = ((1.0 - CONSTRUCT_SHARE) * work_total) as u64;
        let drop_future = self.options_.mip_relax_fix_future == 1;
        let mut ctx = Ctx {
            options: self.options_.clone(),
            sub_solves: 0,
            work: 0,
            clock_bound: false,
            deadline,
        };

        // ---- relax-and-fix over the windows
        let mut fixed_val = vec![0.0f64; n];
        let mut last: Option<(Vec<f64>, f64)> = None;
        let mut why = String::from("a window had no feasible point");
        'windows: for (k, &(lo, hi)) in wins.iter().enumerate() {
            let remaining = wins.len() - k;
            // a third of the construction work that is left (a half, then all, for the last two
            // windows): the first windows carry the large relaxations, unused work rolls over
            // a window never gets less than half an equal share, so that the windows after an
            // overrun still get to look for a good point instead of stopping at their first
            let floor = build_budget / (2 * wins.len()) as u64;
            let share = |ctx: &Ctx| {
                (build_budget.saturating_sub(ctx.work) / remaining.min(3) as u64).max(floor)
            };
            // attempt 0 as planned; attempt 1 with the previous window unfixed
            // with the future dropped, a last attempt keeps it relaxed: the dropped rows are
            // where the window looks ahead (ramps, minimum up and down times)
            let mut attempts = vec![(lo, drop_future)];
            if k > 0 {
                attempts.push((wins[k - 1].0, drop_future));
            }
            if drop_future {
                attempts.push((attempts[attempts.len() - 1].0, false));
            }
            for (attempt, &(from, drop_future)) in attempts.iter().enumerate() {
                // columns: fixed below `from`, integer in [from, hi), relaxed or dropped above
                let mut mode = vec![Mode::Keep; n];
                let mut keep_col = vec![true; n];
                for j in 0..n {
                    let Some(r) = rank[j] else { continue };
                    let int = is_int(lp.integrality_[j]);
                    if r < from {
                        if int {
                            mode[j] = Mode::Fix(fixed_val[j]);
                        }
                    } else if r >= hi {
                        if drop_future {
                            keep_col[j] = false;
                        } else if int {
                            mode[j] = Mode::Relax;
                        }
                    }
                }
                let mut keep_row = vec![true; lp.num_row_ as usize];
                if drop_future {
                    for j in 0..n {
                        if !keep_col[j] {
                            for q in
                                lp.a_matrix_.start_[j] as usize..lp.a_matrix_.start_[j + 1] as usize
                            {
                                keep_row[lp.a_matrix_.index_[q] as usize] = false;
                            }
                        }
                    }
                }
                let sub = build_sub(&lp, &mode, &keep_col, &keep_row);
                let lim = share(&ctx);
                match ctx.solve(sub, lim, 0.01, WINDOW_NODES, None) {
                    Sub::Solved(xs, obj) => {
                        // scatter back to full space
                        let mut x = vec![0.0f64; n];
                        let mut jj = 0;
                        for j in 0..n {
                            if keep_col[j] {
                                x[j] = xs[jj];
                                jj += 1;
                            } else {
                                x[j] = 0.0f64.clamp(lp.col_lower_[j], lp.col_upper_[j]);
                            }
                        }
                        let next = if k + 1 == wins.len() {
                            p
                        } else {
                            wins[k + 1].0
                        };
                        for j in 0..n {
                            if let Some(r) = rank[j] {
                                if is_int(lp.integrality_[j]) && r < next && keep_col[j] {
                                    fixed_val[j] =
                                        x[j].round().clamp(lp.col_lower_[j], lp.col_upper_[j]);
                                }
                            }
                        }
                        last = Some((x, obj));
                        continue 'windows;
                    }
                    Sub::Infeasible if attempt + 1 < attempts.len() => continue,
                    Sub::Infeasible => {
                        why = format!("window {k} is infeasible");
                        last = None;
                        break 'windows;
                    }
                    Sub::Failed(r) => {
                        why = format!("window {k} found no point ({r})");
                        last = None;
                        break 'windows;
                    }
                }
            }
            break;
        }
        st.sub_solves = ctx.sub_solves;
        st.work = ctx.work;
        st.clock_bound = ctx.clock_bound;
        let Some((mut x, _)) = last else {
            st.sub_solves = ctx.sub_solves;
            st.work = ctx.work;
            st.clock_bound = ctx.clock_bound;
            return decline(self, st, &why);
        };
        // the last window held every column and row; make the integers exact
        for j in 0..n {
            if is_int(lp.integrality_[j]) {
                x[j] = x[j].round().clamp(lp.col_lower_[j], lp.col_upper_[j]);
            }
        }
        if !point_is_feasible(&lp, &x) {
            st.sub_solves = ctx.sub_solves;
            st.work = ctx.work;
            st.clock_bound = ctx.clock_bound;
            return decline(self, st, "the windows' point violates the model");
        }
        let mut best = objective_of(&lp, &x);
        st.construction_objective = best;
        let work_after_build = ctx.work;

        // ---- fix-and-optimize passes over blocks of `width` periods
        let blocks: Vec<(usize, usize)> = (0..p.div_ceil(width))
            .map(|b| (b * width, ((b + 1) * width).min(p)))
            .collect();
        let minimize = lp.sense_ == ObjSense::kMinimize;
        let better = |a: f64, b: f64| {
            let d = if minimize { b - a } else { a - b };
            d > 1e-6 * b.abs().max(1.0)
        };
        let mut pair = false;
        let mut stalled = 0;
        while blocks.len() > 1 && stalled < 2 {
            let units: Vec<(usize, usize)> = if pair {
                (0..blocks.len() - 1)
                    .map(|b| (blocks[b].0, blocks[b + 1].1))
                    .collect()
            } else {
                blocks.clone()
            };
            let mut improved = false;
            for (u, &(a, b)) in units.iter().enumerate() {
                // the work budget ends the passes; the clock is only the overall backstop
                let used = ctx.work - work_after_build;
                if Instant::now() >= deadline {
                    ctx.clock_bound = true;
                    stalled = 2;
                    break;
                }
                if used >= improve_budget {
                    stalled = 2;
                    break;
                }
                let mut mode = vec![Mode::Keep; n];
                for j in 0..n {
                    if let Some(r) = rank[j] {
                        if is_int(lp.integrality_[j]) && !(a..b).contains(&r) {
                            mode[j] = Mode::Fix(x[j]);
                        }
                    }
                }
                let keep_col = vec![true; n];
                let keep_row = vec![true; lp.num_row_ as usize];
                let sub = build_sub(&lp, &mode, &keep_col, &keep_row);
                let lim = (improve_budget - used) / (units.len() - u) as u64;
                if let Sub::Solved(xs, _) = ctx.solve(sub, lim, 1e-3, IMPROVE_NODES, Some(&x)) {
                    let mut xn = xs;
                    for j in 0..n {
                        if is_int(lp.integrality_[j]) {
                            xn[j] = xn[j].round().clamp(lp.col_lower_[j], lp.col_upper_[j]);
                        }
                    }
                    let o = objective_of(&lp, &xn);
                    if better(o, best) && point_is_feasible(&lp, &xn) {
                        best = o;
                        x = xn;
                        improved = true;
                    }
                }
            }
            stalled = if improved { 0 } else { stalled + 1 };
            pair = !pair;
        }
        st.sub_solves = ctx.sub_solves;
        st.work = ctx.work;
        st.clock_bound = ctx.clock_bound;
        st.objective = best;
        let sol = HighsSolution {
            col_value: x,
            ..HighsSolution::default()
        };
        st.installed = self.set_solution(&sol) != HighsStatus::kError;
        if !st.installed {
            st.status = "set_solution rejected the point".to_string();
        }
        st.time_s = t0.elapsed().as_secs_f64();
        log(self, &st);
        Some(st)
    }

    /// The guarded call in `Highs::run`: runs the heuristic when the lever is on and this is the
    /// outermost run, takes its time off `time_limit`, and returns what to put back.
    pub(crate) fn relax_fix_before(&mut self, outermost: bool) -> Option<(f64, RelaxFixStats)> {
        if !outermost || !self.options_.mip_relax_fix {
            return None;
        }
        let limit = self.options_.time_limit;
        let st = self.relax_fix_start()?;
        if limit.is_finite() {
            self.options_.time_limit = (limit - st.time_s).max(0.0);
        }
        Some((limit, st))
    }

    /// Undo `relax_fix_before`: restore the limit and put the report into the MIP statistics.
    pub(crate) fn relax_fix_after(&mut self, saved: Option<(f64, RelaxFixStats)>) {
        if let Some((limit, st)) = saved {
            self.options_.time_limit = limit;
            if let Some(m) = self.mip_stats_.as_mut() {
                m.relax_fix = Some(st);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Multi-item capacitated lot sizing, `items` items over `t` periods, column names `x<i>_<t>`
    /// (production), `s<i>_<t>` (stock) and `y<i>_<t>` (setup, binary).
    fn lot_sizing(items: usize, t: usize, named: bool, prefix_digits: bool) -> HighsLp {
        let mut lp = HighsLp::default();
        let mut cols: Vec<(f64, f64, f64, bool, String)> = Vec::new();
        let id = |kind: usize, i: usize, p: usize| (p * items + i) * 3 + kind;
        for p in 0..t {
            for i in 0..items {
                let nm = |k: &str| {
                    if !named {
                        String::new()
                    } else if prefix_digits {
                        format!("{k}{i}_{p}")
                    } else {
                        format!("{k}_{}", ["a", "b", "c", "d"][i])
                    }
                };
                cols.push((1.0, 0.0, 1e3, false, nm("x")));
                cols.push((0.5 + i as f64 * 0.1, 0.0, 1e3, false, nm("s")));
                cols.push((40.0 + 10.0 * i as f64, 0.0, 1.0, true, nm("y")));
            }
        }
        let mut rows: Vec<(f64, f64, Vec<(usize, f64)>)> = Vec::new();
        for p in 0..t {
            for i in 0..items {
                let d = 8.0 + ((p * 7 + i * 5) % 11) as f64;
                let mut r = vec![(id(0, i, p), 1.0), (id(1, i, p), -1.0)];
                if p > 0 {
                    r.push((id(1, i, p - 1), 1.0));
                }
                rows.push((d, d, r));
                rows.push((
                    f64::NEG_INFINITY,
                    0.0,
                    vec![(id(0, i, p), 1.0), (id(2, i, p), -100.0)],
                ));
            }
            let mut cap = vec![];
            for i in 0..items {
                cap.push((id(0, i, p), 1.0));
                cap.push((id(2, i, p), 3.0));
            }
            rows.push((f64::NEG_INFINITY, 45.0 * items as f64 / 2.0, cap));
        }
        lp.num_col_ = cols.len() as HighsInt;
        lp.num_row_ = rows.len() as HighsInt;
        for (cost, l, u, int, nm) in &cols {
            lp.col_cost_.push(*cost);
            lp.col_lower_.push(*l);
            lp.col_upper_.push(*u);
            lp.integrality_.push(if *int {
                HighsVarType::kInteger
            } else {
                HighsVarType::kContinuous
            });
            if named {
                lp.col_names_.push(nm.clone());
            }
        }
        for (lo, hi, _) in &rows {
            lp.row_lower_.push(*lo);
            lp.row_upper_.push(*hi);
        }
        let mut per_col: Vec<Vec<(HighsInt, f64)>> = vec![vec![]; cols.len()];
        for (i, (_, _, r)) in rows.iter().enumerate() {
            for (cj, v) in r {
                per_col[*cj].push((i as HighsInt, *v));
            }
        }
        for col in per_col {
            for (i, v) in col {
                lp.a_matrix_.index_.push(i);
                lp.a_matrix_.value_.push(v);
            }
            lp.a_matrix_
                .start_
                .push(lp.a_matrix_.index_.len() as HighsInt);
        }
        lp.a_matrix_.num_col_ = lp.num_col_;
        lp.a_matrix_.num_row_ = lp.num_row_;
        lp
    }

    fn quiet(lever: bool) -> HighsOptions {
        let mut o = HighsOptions::default();
        o.output_flag = false;
        o.log_to_console = false;
        o.sync_log_options();
        o.threads = 1;
        o.time_limit = 60.0;
        o.mip_relax_fix = lever;
        o
    }

    fn solve(lp: HighsLp, lever: bool) -> Highs {
        let mut h = Highs::with_options(quiet(lever));
        h.pass_model(lp);
        h.run();
        h
    }

    #[test]
    fn relax_and_fix_gives_a_feasible_start_near_the_optimum() {
        let base = solve(lot_sizing(3, 12, true, true), false);
        assert_eq!(base.get_model_status(), HighsModelStatus::kOptimal);
        let opt = base.get_info().objective_function_value;
        for (window, future) in [(0, 0), (3, 0), (3, 1), (2, 1)] {
            let mut o = quiet(true);
            o.mip_relax_fix_window = window;
            o.mip_relax_fix_future = future;
            let mut h = Highs::with_options(o);
            h.pass_model(lot_sizing(3, 12, true, true));
            let st = h.relax_fix_start().expect("the lever applies");
            assert!(
                st.installed,
                "window {window} future {future}: {}",
                st.status
            );
            assert_eq!(st.periods, 12);
            assert!(st.sub_solves >= 2);
            assert!(h.solution_.value_valid);
            let x = h.solution_.col_value.clone();
            assert!(point_is_feasible(&h.model_lp_, &x));
            let obj = objective_of(&h.model_lp_, &x);
            assert!(
                obj >= opt - 1e-6,
                "start {obj} better than the optimum {opt}"
            );
            assert!(
                obj <= 1.5 * opt,
                "window {window} future {future}: start {obj}, optimum {opt}"
            );
            assert!((st.objective - obj).abs() < 1e-6);
        }
    }

    #[test]
    fn lever_keeps_the_optimum() {
        for (items, t) in [(2, 6), (3, 10)] {
            let off = solve(lot_sizing(items, t, true, true), false);
            let on = solve(lot_sizing(items, t, true, true), true);
            assert_eq!(on.get_model_status(), HighsModelStatus::kOptimal);
            let (a, b) = (
                off.get_info().objective_function_value,
                on.get_info().objective_function_value,
            );
            assert!((a - b).abs() <= 1e-6 * a.abs().max(1.0), "off {a} on {b}");
            let rf = on
                .mip_stats_
                .as_ref()
                .and_then(|m| m.relax_fix.as_ref())
                .expect("reported");
            assert!(rf.installed && rf.periods == t as i64);
            assert!(
                off.mip_stats_
                    .as_ref()
                    .is_some_and(|m| m.relax_fix.is_none())
            );
        }
    }

    #[test]
    fn no_period_tokens_or_no_names_is_a_no_op() {
        for (named, digits) in [(true, false), (false, false)] {
            let mut h = Highs::with_options(quiet(true));
            h.pass_model(lot_sizing(2, 6, named, digits));
            let st = h.relax_fix_start().expect("the lever applies");
            assert!(!st.installed);
            assert_eq!(st.sub_solves, 0);
            assert!(!h.solution_.value_valid);
            // the solve still works and reports the same optimum
            let off = solve(lot_sizing(2, 6, named, digits), false);
            let on = solve(lot_sizing(2, 6, named, digits), true);
            assert_eq!(
                off.get_info().objective_function_value,
                on.get_info().objective_function_value
            );
        }
    }

    #[test]
    fn same_seed_same_start_and_relaxation_is_skipped() {
        let run = || {
            let mut h = Highs::with_options(quiet(true));
            h.pass_model(lot_sizing(3, 12, true, true));
            let st = h.relax_fix_start().expect("the lever applies");
            assert!(!st.clock_bound);
            (
                st.sub_solves,
                st.work,
                st.objective,
                h.solution_.col_value.clone(),
            )
        };
        assert_eq!(run(), run());
        let mut o = quiet(true);
        o.solve_relaxation = true;
        let mut h = Highs::with_options(o);
        h.pass_model(lot_sizing(3, 12, true, true));
        assert!(h.relax_fix_start().is_none());
    }

    #[test]
    fn period_tokens() {
        assert_eq!(period_of("u_GEN7773_34", 1), Some(34));
        assert_eq!(period_of("u_GEN7773_34", 2), Some(7773));
        assert_eq!(period_of("x[3,5]", 1), Some(5));
        assert_eq!(period_of("x_3_5", 2), Some(3));
        assert_eq!(period_of("x0_1_398", 1), Some(398));
        assert_eq!(period_of("total", 1), None);
        assert_eq!(period_of("x_3", 2), None);
    }

    #[test]
    fn window_layout() {
        assert_eq!(windows_of(6, 2, 0), vec![(0, 2), (2, 4), (4, 6)]);
        assert_eq!(windows_of(6, 3, 1), vec![(0, 3), (2, 5), (4, 6)]);
        assert_eq!(windows_of(5, 9, 0), vec![(0, 4), (4, 5)]);
    }
}
