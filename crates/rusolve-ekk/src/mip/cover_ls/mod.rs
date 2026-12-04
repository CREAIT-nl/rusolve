//! rusolve `mip_cover_ls`: a primal heuristic for set covering and set partitioning MIPs and
//! their close relatives.
//!
//! Not part of HiGHS. The class: every column binary; every row has only 0/1 coefficients and
//! is a cover row (`sum >= b`, `b >= 1`, multicover when `b > 1`), a partition row (`sum = 1`)
//! or a packing row (`sum <= 1`, the GUB side constraints of rostering models); minimisation
//! with non-negative costs. Airline crew pairing and rostering (set partitioning), shift and
//! staff scheduling, facility and sensor covering and many generated scheduling models have
//! this shape. Their LP relaxations are often close to integral, but the instances are large
//! (tens of thousands to millions of columns) and the dedicated heuristics of the literature
//! find near-optimal covers far faster than branching does.
//!
//! `gate.rs` declines a model outside the class in one pass over the solver's arrays (its
//! header gives the rules); `detect.rs` builds the instance (`Cover`: rows as ranges, incidence
//! both ways, costs, fixings). `greedy.rs` runs the greedy of Chvatal (1979) with redundant
//! column removal. Each new best feasible point goes to the MIP at once (`try_solution`); when
//! the last best one is rejected, it alone gets the LP completion of HiGHS's `tryRoundedPoint`.
//!
//! It runs once, before the root node and not in sub-MIPs, under its own work budget
//! (`mip_cover_ls_work`, elementary operations) and at most `TIME_SHARE` of the time left. A
//! model the gate declines is read once in place and left untouched: no copy, no write to the
//! solver except the counters.
//!
//! # The API the lanes build on
//!
//! - **Instance** (`detect::Cover`): `n`, `m`, `row(i)` / `col(j)` (the incidence both ways),
//!   `lo[i]..=up[i]` (the count of chosen columns row `i` needs), `kind[i]`, `cost[j]`,
//!   `fixed[j]` (domain fixings), `viol(i, c)` (the violation of row `i` at count `c`).
//!   Columns keep the model's indices.
//! - **Solution state** (`State`): the chosen columns `x`, the per-row counts `cov`, the
//!   objective and the total violation. `Run::delta` gives the change of both for flipping a
//!   column in time proportional to its entries (a handful on these models), `Run::flip` applies
//!   it. Both charge the work. `State::point` is the MIP point.
//! - **Evaluator and submit**: `Run::offer(state, sink)` sends a feasible state to the MIP when
//!   it beats every point offered before, and keeps it as `Run::best`.
//! - **Work** (`Work`): every elementary operation (a matrix entry read or updated, a heap
//!   operation) is one unit, spent with `Run::spend`; `Run::exhausted` is the stop test. The
//!   budget decides the result; the clock (`TIME_SHARE` of the time left) is only a safety net,
//!   read at most once every `CLOCK_EVERY` units. Randomness comes from `Run::rng` only.
//! - **The LP**: the hook runs before the root, so no root LP solution or duals exist yet
//!   (`mipdata_.rootlpsol` is empty there). The Lagrangian lane computes its own multipliers by
//!   subgradient optimisation, as Caprara, Fischetti and Toth do anyway; a lane that needs the LP
//!   relaxation solves it with `submip::relaxation` (primal values and row duals, charged to the
//!   work).
//! - **Restricted sub-MIPs** (`submip::restricted`): the model with every column outside an
//!   allowed set fixed at zero, started from `Run::best` with its objective as the cutoff, on the
//!   solve's scheduler and with every `mip_cover_ls*` option off, as in
//!   `fcnd_ls/polish.rs`. Its LP iterations are charged to the work.
//!
//! Extensions, one file each, each behind its own default-off option and called from one line
//! of `methods` after the greedy: `lagr.rs` (`mip_cover_ls_lagr`, the Lagrangian heuristic of
//! Caprara, Fischetti and Toth 1999), `wls.rs` (`mip_cover_ls_wls`, weighting local search,
//! Yagiura, Kishida and Ibaraki 2006 and Umetani 2017), `kernel.rs` (`mip_cover_ls_kernel`,
//! kernel search, Angelelli, Mansini and Speranza 2010). See `AGENTS.md` in this directory.
//!
//! Further default-off levers: `mip_cover_ls_stall` (the methods run in the order lagr, wls,
//! kernel, each with at most an equal part of the work left and its own stall stop, so the
//! kernel search runs when all are on), `mip_cover_ls_negcost` (a free column with a
//! negative cost that no partition or packing row holds is fixed at one instead of declining the
//! model), `mip_cover_ls_kernel_pay` (the kernel search runs its sub-MIPs only when the gap
//! between the incumbent and the LP bound leaves them something to gain; `kernel.rs`) and
//! `mip_cover_ls_sub_probing_off` (the restricted sub-MIPs skip presolve probing; `submip.rs`).
//!
//! `mip_cover_ls_pre` (`pre.rs`) runs the greedy, and lagr when it is on, once more on the
//! original model before presolve, and hands the point to the solver as a start, for models
//! whose presolve outlasts the time limit.

mod detect;
mod gate;
mod greedy;
mod kernel;
mod lagr;
pub(crate) mod pre;
mod submip;
mod wls;

use crate::lp_data::hconst::ObjSense;
use crate::lp_data::highs_options::HighsOptions;
use crate::mip::HighsMipSolver;
use crate::mip::mip_solver_data::kSolutionSourceCoverLs;
use crate::mip::prod_ls::view::ModelView;
use crate::util::highs_random::HighsRandom;
use detect::Cover;

/// Share of the time left that the call may use at most.
const TIME_SHARE: f64 = 0.3;
/// Work units between two readings of the clock.
const CLOCK_EVERY: u64 = 1 << 20;

/// The options the heuristic reads, taken once per call. The only place outside the report
/// that reads the `mip_cover_ls*` fields.
#[derive(Default, Clone, Copy, Debug)]
pub(crate) struct Cfg {
    pub on: bool,
    pub work: f64,
    pub lagr: bool,
    pub wls: bool,
    pub kernel: bool,
    pub stall: bool,
    pub negcost: bool,
    pub kernel_pay: bool,
    pub sub_probing_off: bool,
    pub pre: bool,
}

impl Cfg {
    pub(crate) fn from_options(o: &HighsOptions) -> Cfg {
        Cfg {
            on: o.mip_cover_ls,
            work: o.mip_cover_ls_work,
            lagr: o.mip_cover_ls_lagr,
            wls: o.mip_cover_ls_wls,
            kernel: o.mip_cover_ls_kernel,
            stall: o.mip_cover_ls_stall,
            negcost: o.mip_cover_ls_negcost,
            kernel_pay: o.mip_cover_ls_kernel_pay,
            sub_probing_off: o.mip_cover_ls_sub_probing_off,
            pre: o.mip_cover_ls_pre,
        }
    }
}

/// Where the heuristic's points go: the point and its objective; returns whether the MIP
/// accepted it. In the solver, `try_solution`; in the unit tests, a checker.
pub(crate) type Sink<'s> = dyn FnMut(&[f64], f64) -> bool + 's;

/// The work budget and the clock.
pub(crate) struct Work {
    /// Units spent so far.
    pub used: u64,
    pub budget: u64,
    /// Seconds left to the heuristic's deadline (`None`: no clock).
    clock: Option<Box<dyn Fn() -> f64>>,
    next_check: u64,
    /// The clock ran out at a reading.
    pub timed_out: bool,
}

impl Work {
    pub(crate) fn new(budget: f64, clock: Option<Box<dyn Fn() -> f64>>) -> Work {
        Work {
            used: 0,
            budget: budget.clamp(0.0, u64::MAX as f64 / 2.0) as u64,
            clock,
            next_check: 0,
            timed_out: false,
        }
    }

    /// Units left of the budget.
    pub(crate) fn left(&self) -> u64 {
        self.budget.saturating_sub(self.used)
    }

    /// Seconds left to the deadline (infinite without a clock). Reads the clock.
    pub(crate) fn seconds_left(&self) -> f64 {
        self.clock.as_ref().map_or(f64::INFINITY, |f| f())
    }
}

/// A 0/1 point of the instance with its row counts, objective and total violation.
#[derive(Clone, Debug)]
pub(crate) struct State {
    pub x: Vec<bool>,
    /// Per kept row: chosen columns.
    pub cov: Vec<u32>,
    /// `sum cost x`.
    pub obj: f64,
    /// `sum_i viol(i, cov[i])`.
    pub viol: u64,
}

impl State {
    /// The point with exactly the columns the domain fixes at one chosen.
    pub(crate) fn new(cv: &Cover) -> State {
        let x: Vec<bool> = cv.fixed.iter().map(|f| *f == Some(true)).collect();
        State::from_x(cv, x)
    }

    /// The state of the point `x`.
    pub(crate) fn from_x(cv: &Cover, x: Vec<bool>) -> State {
        let mut cov = vec![0u32; cv.m];
        let mut obj = 0.0;
        for j in (0..cv.n).filter(|&j| x[j]) {
            obj += cv.cost[j];
            for &i in cv.col(j) {
                cov[i] += 1;
            }
        }
        let viol = (0..cv.m).map(|i| u64::from(cv.viol(i, cov[i]))).sum();
        State { x, cov, obj, viol }
    }

    /// The state of a MIP point (a sub-MIP's, say): each column chosen when above one half.
    pub(crate) fn from_point(cv: &Cover, x: &[f64]) -> State {
        // a column the instance fixes keeps its value, whatever the sub-MIP did with it
        State::from_x(
            cv,
            (0..cv.n)
                .map(|j| cv.fixed[j].unwrap_or(x[j] > 0.5))
                .collect(),
        )
    }

    pub(crate) fn feasible(&self) -> bool {
        self.viol == 0
    }

    /// The MIP point.
    pub(crate) fn point(&self) -> Vec<f64> {
        self.x.iter().map(|&b| if b { 1.0 } else { 0.0 }).collect()
    }
}

/// The state every method shares: the instance, the work, the best point, the counters.
pub(crate) struct Run<'a> {
    pub cv: &'a Cover,
    pub work: Work,
    /// For the lanes that randomise; seeded from `random_seed`.
    pub rng: HighsRandom,
    /// The best feasible state offered so far.
    pub best: Option<State>,
    /// Objective of the greedy's point (`None`: it found none).
    pub greedy: Option<f64>,
    /// Points sent to the sink.
    pub submitted: i64,
    /// Why the last method stopped.
    pub stop: &'static str,
    /// `mip_cover_ls_stall`: the methods stop on stall (set by `methods`).
    pub stall: bool,
    /// `mip_cover_ls_kernel_pay`: the kernel search runs its sub-MIPs only when they can pay
    /// (set by `methods`; `kernel.rs`).
    pub kernel_pay: bool,
    /// `mip_cover_ls_sub_probing_off`: the restricted sub-MIPs skip presolve probing (set by
    /// `methods`; `submip.rs`).
    pub sub_probing_off: bool,
    /// The best lower bound on the instance's optimum a method proved (`-inf`: none yet): the
    /// Lagrangian bound of `lagr.rs`.
    pub lb: f64,
    /// Per method run, for the report: its name, seconds (`NaN` without a clock), work units
    /// and the best objective after it.
    pub trace: Vec<(&'static str, f64, u64, f64)>,
    /// Free-form per-step notes of a method, appended to the report (reporting only).
    pub notes: Vec<String>,
    /// For the tests, with `mip_cover_ls_stall`: per method run, its name, the work used before
    /// it, its cap and the work used after it.
    #[cfg(test)]
    pub shares: Vec<(&'static str, u64, u64, u64)>,
}

impl<'a> Run<'a> {
    pub(crate) fn new(cv: &'a Cover, work: Work, seed: u32) -> Run<'a> {
        Run {
            cv,
            work,
            rng: HighsRandom::new(seed),
            best: None,
            greedy: None,
            submitted: 0,
            stop: "",
            stall: false,
            kernel_pay: false,
            sub_probing_off: false,
            lb: f64::NEG_INFINITY,
            trace: vec![],
            notes: vec![],
            #[cfg(test)]
            shares: vec![],
        }
    }

    /// Charges `units` of work.
    #[inline]
    pub(crate) fn spend(&mut self, units: u64) {
        self.work.used = self.work.used.saturating_add(units);
    }

    /// The budget is spent or the clock ran out (read at most once per `CLOCK_EVERY` units).
    pub(crate) fn exhausted(&mut self) -> bool {
        let w = &mut self.work;
        if w.used >= w.budget {
            return true;
        }
        if !w.timed_out && w.used >= w.next_check {
            w.next_check = w.used.saturating_add(CLOCK_EVERY);
            w.timed_out = w.clock.as_ref().is_some_and(|f| f() <= 0.0);
        }
        w.timed_out
    }

    /// Objective of the best point so far (`+inf` before the first).
    pub(crate) fn best_obj(&self) -> f64 {
        self.best.as_ref().map_or(f64::INFINITY, |s| s.obj)
    }

    /// The change of the objective and of the total violation if column `j` were flipped.
    /// Costs (and charges) one unit per entry of the column.
    pub(crate) fn delta(&mut self, st: &State, j: usize) -> (f64, i64) {
        let cv = self.cv;
        let rows = cv.col(j);
        self.spend(rows.len() as u64 + 1);
        let on = !st.x[j];
        let mut dv = 0i64;
        for &i in rows {
            let c = st.cov[i];
            let c2 = if on { c + 1 } else { c - 1 };
            dv += i64::from(cv.viol(i, c2)) - i64::from(cv.viol(i, c));
        }
        let dobj = if on { cv.cost[j] } else { -cv.cost[j] };
        (dobj, dv)
    }

    /// Flips column `j` in `st`. Costs (and charges) one unit per entry of the column.
    pub(crate) fn flip(&mut self, st: &mut State, j: usize) {
        let cv = self.cv;
        let rows = cv.col(j);
        self.spend(rows.len() as u64 + 1);
        let on = !st.x[j];
        st.x[j] = on;
        let mut viol = st.viol as i64;
        for &i in rows {
            let c = st.cov[i];
            let c2 = if on { c + 1 } else { c - 1 };
            viol += i64::from(cv.viol(i, c2)) - i64::from(cv.viol(i, c));
            st.cov[i] = c2;
        }
        st.viol = viol as u64;
        st.obj += if on { cv.cost[j] } else { -cv.cost[j] };
    }

    /// Offers a state: when it is feasible and beats every point offered before, it becomes
    /// `best` and goes to `sink`. Returns whether it did.
    pub(crate) fn offer(&mut self, st: &State, sink: &mut Sink) -> bool {
        if !st.feasible() {
            return false;
        }
        let best = self.best_obj();
        if best.is_finite() && st.obj >= best - 1e-9 * best.abs().max(1.0) {
            return false;
        }
        // the objective from scratch, so drift in `st.obj` never reaches the MIP
        let x = st.point();
        let obj: f64 = (0..self.cv.n).map(|j| self.cv.cost[j] * x[j]).sum();
        self.spend(self.cv.n as u64);
        self.submitted += 1;
        sink(&x, obj);
        let mut kept = st.clone();
        kept.obj = obj;
        self.best = Some(kept);
        true
    }
}

/// Runs the heuristic once per solve when `mip_cover_ls` is on (never in a sub-MIP).
pub(crate) fn cover_ls_if_new(ms: &mut HighsMipSolver) {
    if !ms.options_mip_.mip_cover_ls || ms.submip || ms.stats_.coverls_calls > 0 {
        return;
    }
    let cfg = Cfg::from_options(&ms.options_mip_);
    cover_ls(ms, &cfg);
}

/// The methods `cfg` turns on, in order, on an admitted model. With `cfg.stall`
/// (`mip_cover_ls_stall`) the order is lagr, wls, kernel (cheapest first) and each method may
/// spend at most an equal part of what is left, `left / methods still to run`, so the kernel
/// search runs when all three are on; what a method does not spend goes to the next. Each
/// method also stops on its own stall rule.
pub(crate) fn methods(r: &mut Run, cfg: &Cfg, sink: &mut Sink) {
    traced(r, "greedy", sink, greedy::run);
    r.stall = cfg.stall;
    r.kernel_pay = cfg.kernel_pay;
    r.sub_probing_off = cfg.sub_probing_off;
    let mut todo = u64::from(cfg.lagr) + u64::from(cfg.wls) + u64::from(cfg.kernel);
    for (on, name, run) in [
        (cfg.lagr, "lagr", lagr::run as fn(&mut Run, &mut Sink)),
        (cfg.wls, "wls", wls::run),
        (cfg.kernel, "kernel", kernel::run),
    ] {
        if !on || r.exhausted() {
            continue;
        }
        if !cfg.stall {
            traced(r, name, sink, run);
            continue;
        }
        let total = r.work.budget;
        r.work.budget = r.work.used.saturating_add(r.work.left() / todo);
        let cap = r.work.budget;
        #[cfg(test)]
        let before = r.work.used;
        traced(r, name, sink, run);
        #[cfg(test)]
        r.shares.push((name, before, cap, r.work.used));
        if r.work.used >= cap && !r.work.timed_out {
            r.stop = match name {
                "lagr" => "lagr share",
                "wls" => "wls share",
                _ => "kernel share",
            };
        }
        r.work.budget = total;
        todo -= 1;
    }
    if r.exhausted() {
        r.stop = if r.work.timed_out { "time" } else { "budget" };
    }
}

/// Runs one method and records its seconds, work and the best objective after it in
/// `Run::trace` (reporting only: the clock reading here decides nothing).
fn traced(r: &mut Run, name: &'static str, sink: &mut Sink, run: fn(&mut Run, &mut Sink)) {
    let (w0, s0) = (r.work.used, r.work.seconds_left());
    run(r, sink);
    let secs = s0 - r.work.seconds_left();
    let best = r.best_obj();
    r.trace.push((name, secs, r.work.used - w0, best));
}

/// The trace and the bound as one report field: `name secs s work w obj best; ...; lb lb`.
fn trace_text(r: &Run) -> String {
    let mut t: Vec<String> = r
        .trace
        .iter()
        .map(|&(name, secs, work, best)| {
            let secs = if secs.is_finite() {
                format!("{secs:.3}")
            } else {
                "-".to_string()
            };
            format!("{name} {secs} s {work} w obj {best}")
        })
        .collect();
    if r.lb.is_finite() {
        t.push(format!("lb {}", r.lb));
    }
    t.extend(r.notes.iter().cloned());
    t.join("; ")
}

/// One run: the gate, the detection, then the methods; the stats are written at the end.
fn cover_ls(ms: &mut HighsMipSolver, cfg: &Cfg) {
    if ms.terminate() {
        return;
    }
    let t0 = ms.timer_.read();
    ms.stats_.coverls_calls += 1;
    let maximise = mip_model!(ms).sense_ == ObjSense::kMaximize;
    if gate::decline(ms, maximise, cfg.negcost, t0) {
        return;
    }
    let view = ModelView::from_solver(ms);
    let cv = match detect::detect_with(&view, maximise, cfg.negcost) {
        Ok(cv) => cv,
        Err(why) => {
            ms.stats_.coverls_declined = why;
            ms.stats_.coverls_s += ms.timer_.read() - t0;
            return;
        }
    };
    drop(view);
    let limit = ms.options_mip_.time_limit;
    let clock: Option<Box<dyn Fn() -> f64>> = limit.is_finite().then(|| {
        let deadline = t0 + TIME_SHARE * (limit - t0).max(0.0);
        let timer = ms.timer_.clone();
        Box::new(move || deadline - timer.read()) as Box<dyn Fn() -> f64>
    });
    let seed = (0x434f_5652u32 ^ ms.options_mip_.random_seed as u32).wrapping_add(1);
    let mut r = Run::new(&cv, Work::new(cfg.work, clock), seed);
    // the last new best the rows rejected, completed by the LP at the end
    let mut pending: Option<Vec<f64>> = None;
    {
        let mut sink = |x: &[f64], _obj: f64| {
            let accepted = submit(ms, x, false);
            pending = if accepted { None } else { Some(x.to_vec()) };
            accepted
        };
        methods(&mut r, cfg, &mut sink);
    }
    if let Some(x) = pending {
        submit(ms, &x, true);
    }
    let s = &mut ms.stats_;
    s.coverls_cover_rows = cv.cover_rows as i64;
    s.coverls_part_rows = cv.part_rows as i64;
    s.coverls_pack_rows = cv.pack_rows as i64;
    s.coverls_cols = cv.free_cols as i64;
    s.coverls_greedy = r.greedy;
    s.coverls_work = r.work.used.min(i64::MAX as u64) as i64;
    s.coverls_stop = r.stop;
    s.coverls_methods = trace_text(&r);
    s.coverls_s += ms.timer_.read() - t0;
}

/// Submits a point (`try_solution` checks bounds, integrality and rows); with `lp`, a point it
/// rejects goes to the LP over the continuous columns with the integers fixed, as HiGHS's
/// `tryRoundedPoint` does. Returns whether `try_solution` accepted the point.
fn submit(ms: &mut HighsMipSolver, x: &[f64], lp: bool) -> bool {
    let ub = ms.mipdata_.upper_bound;
    ms.stats_.coverls_submitted += 1;
    let accepted = ms.try_solution(x, kSolutionSourceCoverLs);
    if !accepted && lp {
        ms.stats_.coverls_lp += 1;
        let _ = detach!(ms.mipdata_.heuristics, |h| {
            h.try_rounded_point(ms, 0, x, kSolutionSourceCoverLs)
        });
    }
    if ms.mipdata_.upper_bound < ub {
        ms.stats_.coverls_found += 1;
    }
    accepted
}

#[cfg(test)]
mod tests;
