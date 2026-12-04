//! rusolve `mip_fcnd_ls`: a primal heuristic for fixed-charge network design and other MIPs
//! with fixed-charge structure.
//!
//! Not part of HiGHS. In these models every integer column is a binary *design* column `y` that
//! appears only in the objective (its fixed cost `f`) and in *linking rows* `sum a_k x_k - u y
//! <= 0` over continuous flow columns; every other row holds flows only. Multicommodity
//! capacitated fixed-charge network design is the flagship; capacitated facility location with
//! multi-sourcing has the same shape. The LP relaxation spreads `y` thinly (`y = flow / u`), so
//! its roundings are poor, while the flows of any LP over the flows alone, with the designs they
//! use opened, are a feasible point. Slope-scaling methods exploit exactly that.
//!
//! `detect.rs` reads the structure from the presolved matrix (its header gives the rules).
//! `flow.rs` holds the flow LP: the model with the design columns fixed at one, so each linking
//! row is a capacity, solved by the port's simplex with the basis kept between solves.
//! `slope.rs` runs dynamic slope scaling (Kim and Pardalos, Operations Research Letters 24 (1999)
//! 195-203). `Run::offer` turns each LP solution into a MIP point: the flows as they are, each
//! design at one exactly when one of its linking rows carries flow, cost `sum f y + c x`. Every
//! new best point goes to the MIP at once (`try_solution`); when the last best one is rejected
//! (a row the structure does not model), it alone gets the LP completion over the continuous
//! columns with the integers fixed, as HiGHS's `tryRoundedPoint` does.
//!
//! It runs once, before the root node and not in sub-MIPs, under its own work budget
//! (`mip_fcnd_ls_work`, simplex iterations, cut by `work_cap` on large models) and at most
//! `TIME_SHARE` of the time left. A model the detection declines is read once and left
//! untouched: no write to the solver except the counters.
//!
//! Extensions, one file each, each behind its own default-off option and called from one line
//! of `fcnd_ls` after slope scaling: `perturb.rs` (`mip_fcnd_ls_memory`, Lagrangean perturbation
//! and long-term memory, Crainic, Gendron and Hernu 2004), `capscale.rs` (`mip_fcnd_ls_capscale`,
//! capacity scaling, Katayama, Chen and Kubo 2009), `polish.rs` (`mip_fcnd_ls_polish`, a
//! restricted MIP over the best patterns, Gendron, Hanafi and Todosijevic 2018). See `AGENTS.md`
//! in this directory. `mip_fcnd_ls_cold` changes how every method's LPs are solved: each one from
//! scratch with the dual simplex (`flow.rs` gives the measurements).

mod capscale;
mod detect;
mod flow;
mod perturb;
mod polish;
mod slope;

use std::collections::HashSet;

use crate::lp_data::highs_options::HighsOptions;
use crate::mip::HighsMipSolver;
use crate::mip::mip_solver_data::kSolutionSourceFcndLs;
use crate::mip::prod_ls::view::ModelView;
use crate::util::highs_random::HighsRandom;
use detect::Fcnd;
use flow::{FlowLp, Solve};

/// Share of the time left that the call may use at most: a backstop (the wall clock is not
/// deterministic) for a run the work budget and `work_cap` do not end first.
const TIME_SHARE: f64 = 0.3;
/// Share of the time limit that the work cap lets the heuristic spend, at `WORK_RATE`.
const WORK_SHARE: f64 = 0.1;
/// Simplex throughput the work cap assumes, in matrix nonzeros times iterations per second.
/// Measured on the flow LPs of the largest network design models (canad c54 to c64, 625k to 820k
/// nonzeros): 1.8e9 to 1.9e9 on a quiet machine, 0.7e9 under load; 2e9 is the quiet figure.
const WORK_RATE: f64 = 2e9;
/// Work the cap always allows, in nonzeros times iterations (5 s at `WORK_RATE`), so that the
/// cap only cuts models whose whole run is dear in absolute terms. On the network design and
/// facility location bench at 60 s every model the heuristic improved except canad c54 and c56
/// finished its whole run within 5.6e9 (capc_5000: 14 000 iterations on 400 000 nonzeros),
/// while the four largest Canad C models need 1.8e10 and more (c54 6e10 to reach its last
/// better pattern) and r18.9 1.35e10. Without the floor, `WORK_SHARE` of a short limit cut the
/// whole runs the clock share lets finish: at 10 s it stopped capa_8000 after 2 of its 7 LPs
/// and c46 and c48 after 5 of 11 and 17, and gave up most of their gain.
const WORK_FLOOR: f64 = 1e10;

/// The most simplex iterations the flow LPs may spend, as a function of the model's size and
/// the time limit `limit`: `WORK_SHARE` of the limit at `WORK_RATE`, at least `WORK_FLOOR`, so
/// an iteration costs in proportion to the nonzeros `nnz` of the LP. It reads the limit, not
/// the time left at the call, so that the budget does not depend on the wall clock: the same
/// model, options and seed give the same run. Slope scaling keeps improving for many LPs, each
/// dearer than the last (on canad c62 the 7th LP costs about ten times the first), so on a
/// large model the whole procedure does not fit in a share of the limit the root can spare;
/// what fits is the first LPs, the cheap ones. Without the cap, on the four largest models the
/// heuristic ran into the 0.3 clock share (17 s of 60) after 3 to 5 LPs, and the root behind
/// it had 17 s less. With the cap (about 14 000 to 19 000 iterations there, 4 to 5 s) the root
/// keeps most of that time. Whether that is better on those four models is not settled: in one
/// run per arm at 60 s the cap removed losses on c62 and c64 and gave up wins on c54 and c56,
/// but repeated runs of the same arm move their end result by up to 5 %, as much as those
/// differences. At 60 s every other model of the bench finishes below the cap, but r18.9,
/// whose last LP (the completion of the best pattern) the cap cuts. The cap counts work, not
/// time, so it does not move with the machine's load; the clock stays a backstop. Our rule, not
/// the paper's: Kim and Pardalos stop at a fixed point or an iteration cap, which bounds LPs,
/// not their cost. The stagnation stop (`slope::STALL` LPs without a better pattern) stays at
/// 20: on the 23 traced models of the bench the longest run of LPs without a better pattern
/// before a new best was 12 (c60, from the 2nd LP to the 13th), so a smaller k would cut
/// improving runs. No finite limit, no cap.
pub(crate) fn work_cap(limit: f64, nnz: usize) -> f64 {
    if !limit.is_finite() {
        return f64::INFINITY;
    }
    (WORK_SHARE * limit.max(0.0) * WORK_RATE).max(WORK_FLOOR) / nnz.max(1) as f64
}

/// The absolute work budget of a run, in simplex iterations: `mip_fcnd_ls_work` cut by
/// `work_cap`. The same with `mip_fcnd_ls_relbudget`, whose relative stop (`REL_UNITS`) only
/// ends the loop earlier, so the work, not the clock, ends every run the cap can end.
pub(crate) fn hard_budget(cfg: &Cfg, limit: f64, nnz: usize) -> f64 {
    cfg.work.min(work_cap(limit, nnz))
}

/// `mip_fcnd_ls_relbudget`: the slope-scaling loop may spend this many times the simplex work of
/// its first flow LP (iterations times nonzeros; the nonzeros are the same for every LP of the
/// run, so it is iterations). The first LP is the unit because its cost follows the model's,
/// like the root LP's: the flow LP is the model with the designs fixed, and the root LP behind
/// the heuristic has the same rows and columns. So this stop scales with the model, not with the
/// time limit. It only shortens the run: the absolute budget (`mip_fcnd_ls_work` cut by
/// `work_cap`) stays the hard cap, because without it the five largest models of the bench
/// do not reach 30 units before the clock share `TIME_SHARE` (3 to 5 LPs, 15 to 17 s of 60 on a
/// loaded machine), and the wall clock, not the work, decided their result. The loop ends on
/// this budget, on `work_cap`, or on stagnation (`slope::STALL` LPs without a better pattern,
/// 20), whichever comes first; the clock stays a backstop.
///
/// Why 30: on the 23 traced models of the bench (a slope-scaling run to 50 s) the cumulative
/// work at the last better pattern, in units of the first LP, is 1 to 29 on 17 models (c38 9,
/// c40 19, c46 21, c48 29, c52 27, c58 13, c60 21, c72 25, c74 21, r13.6 22, r14.5 16, r16.3
/// 28, r18.1 7, capa 6, capb 12, capc 5, c76 1), so a budget of 30 lets the whole improving run
/// of each finish. The runs that take 38 to 53 units (c50 40, c54 44, c56 53, c62 40, c64 38)
/// are the large ones where the heuristic's later LPs cost ten times the first; `work_cap`
/// usually stops those first (c54 at 60 s: 4 LPs, on work). r18.9 is the large model it does
/// cut: 8 LPs, on relative work, where the cap alone runs 17 and has its completion cut. The longest gap before a new best in that trace is 12 LPs (c60),
/// under `STALL`, which therefore stays. Whether 30 is the best figure is for the benchmark to
/// say; it is a constant of ours, not the paper's.
pub(crate) const REL_UNITS: f64 = 30.0;

/// Patterns kept in `Run::pool`.
pub(crate) const POOL: usize = 8;

/// The options the heuristic reads, taken once per call. The only place outside the report
/// that reads the `mip_fcnd_ls*` fields.
#[derive(Default, Clone, Copy, Debug)]
pub(crate) struct Cfg {
    pub on: bool,
    pub work: f64,
    pub memory: bool,
    pub capscale: bool,
    pub polish: bool,
    pub relbudget: bool,
    pub cold: bool,
}

impl Cfg {
    pub(crate) fn from_options(o: &HighsOptions) -> Cfg {
        Cfg {
            on: o.mip_fcnd_ls,
            work: o.mip_fcnd_ls_work,
            memory: o.mip_fcnd_ls_memory,
            capscale: o.mip_fcnd_ls_capscale,
            polish: o.mip_fcnd_ls_polish,
            relbudget: o.mip_fcnd_ls_relbudget,
            cold: o.mip_fcnd_ls_cold,
        }
    }
}

/// A design pattern and the point it came with.
#[derive(Clone, Debug)]
pub(crate) struct Pattern {
    /// Per design: open.
    pub open: Vec<bool>,
    /// The MIP point: the flows of the LP and the designs at `open`.
    pub x: Vec<f64>,
    /// Its objective, `sum f y + c x` (without the objective offset).
    pub obj: f64,
}

/// Where the heuristic's points go: the point and its objective; returns whether the MIP
/// accepted it. In the solver, `try_solution`; in the unit tests, a checker.
pub(crate) type Sink<'s> = dyn FnMut(&[f64], f64) -> bool + 's;

/// The state every method of the heuristic shares: the structure, the flow LP, the best
/// patterns, the counters.
pub(crate) struct Run<'a> {
    pub fc: &'a Fcnd,
    pub lp: FlowLp,
    /// For the lanes that randomise; seeded from `random_seed`.
    pub rng: HighsRandom,
    /// The best distinct patterns found, best first, at most `POOL`.
    pub pool: Vec<Pattern>,
    /// The open designs of the last point offered.
    pub last_open: Vec<bool>,
    /// LPs of the slope-scaling loop.
    pub slope_iters: i64,
    /// Distinct patterns offered.
    pub patterns: i64,
    /// Why the last method stopped.
    pub stop: &'static str,
    seen: HashSet<Vec<bool>>,
}

impl<'a> Run<'a> {
    pub(crate) fn new(fc: &'a Fcnd, lp: FlowLp, seed: u32) -> Run<'a> {
        Run {
            fc,
            lp,
            rng: HighsRandom::new(seed),
            pool: Vec::new(),
            last_open: Vec::new(),
            slope_iters: 0,
            patterns: 0,
            stop: "",
            seen: HashSet::new(),
        }
    }

    /// Objective of the best pattern so far (`+inf` before the first).
    pub(crate) fn best_obj(&self) -> f64 {
        self.pool.first().map_or(f64::INFINITY, |p| p.obj)
    }

    /// The MIP point of the flows `x` (the LP's columns): each design open exactly when the
    /// domain fixes it open or one of its linking rows carries flow (`Fcnd::needs_open`).
    pub(crate) fn pattern(&self, x: &[f64]) -> Pattern {
        let fc = self.fc;
        let mut p = x.to_vec();
        let mut open = vec![false; fc.designs.len()];
        for (d, des) in fc.designs.iter().enumerate() {
            open[d] = match des.fixed {
                Some(v) => v,
                None => fc.needs_open(d, x),
            };
            p[des.col] = if open[d] { 1.0 } else { 0.0 };
        }
        let obj = (0..fc.n).map(|j| self.lp.true_cost(j) * p[j]).sum();
        Pattern { open, x: p, obj }
    }

    /// Offers the flows `x`: builds their pattern, keeps it in the pool when it is among the
    /// best, and sends it to `sink` when it beats every point offered before. Returns whether
    /// it did.
    pub(crate) fn offer(&mut self, x: &[f64], sink: &mut Sink) -> bool {
        let p = self.pattern(x);
        self.last_open.clone_from(&p.open);
        if self.seen.insert(p.open.clone()) {
            self.patterns += 1;
        }
        let best = self.best_obj();
        let improved = best == f64::INFINITY || p.obj < best - 1e-9 * best.abs().max(1.0);
        if improved {
            sink(&p.x, p.obj);
        }
        // the pool: one entry per pattern, its best point
        match self.pool.iter().position(|q| q.open == p.open) {
            Some(i) if self.pool[i].obj <= p.obj => {}
            Some(i) => {
                self.pool[i] = p;
            }
            None => self.pool.push(p),
        }
        self.pool.sort_by(|a, b| a.obj.total_cmp(&b.obj));
        self.pool.truncate(POOL);
        improved
    }

    /// The cheapest flows of the designs `open`: the LP with every other (unfixed) design
    /// closed and the true costs, offered like any other point. Every design is reopened
    /// afterwards; the costs stay the true ones.
    pub(crate) fn complete(&mut self, open: &[bool], sink: &mut Sink) -> Solve {
        let fc = self.fc;
        for (d, des) in fc.designs.iter().enumerate() {
            if des.fixed.is_none() {
                self.lp.set_level(des.col, if open[d] { 1.0 } else { 0.0 });
            }
        }
        self.lp.restore_costs(fc);
        let s = self.lp.solve();
        if s == Solve::Optimal {
            let x = self.lp.x().to_vec();
            self.offer(&x, sink);
        }
        self.lp.reset_bounds();
        s
    }
}

/// Runs the heuristic once per solve when `mip_fcnd_ls` is on (never in a sub-MIP).
pub(crate) fn fcnd_ls_if_new(ms: &mut HighsMipSolver) {
    if !ms.options_mip_.mip_fcnd_ls || ms.submip || ms.stats_.fcndls_calls > 0 {
        return;
    }
    let cfg = Cfg::from_options(&ms.options_mip_);
    fcnd_ls(ms, &cfg);
}

/// The heuristic admitted the model, offered at least one point, and `mip_fcnd_ls_skip_nh` asks
/// `mip_netdesign_heur` to stand aside (`netdesign_separator.rs` asks). A declined model, one the
/// heuristic never ran on, or one it found no point for keeps `mip_netdesign_heur`. Measured on
/// the network design and facility location bench: with the heuristic on, that pass adds no
/// better final result and loses on four models.
pub(crate) fn skips_netdesign_heur(ms: &HighsMipSolver) -> bool {
    let o = &ms.options_mip_;
    let s = &ms.stats_;
    // `fcndls_patterns`: at least one flow LP gave a point; a run the budget or the clock
    // ended before its first LP leaves the model to `mip_netdesign_heur`
    o.mip_fcnd_ls
        && o.mip_fcnd_ls_skip_nh
        && s.fcndls_calls > 0
        && s.fcndls_declined.is_empty()
        && s.fcndls_designs > 0
        && s.fcndls_patterns > 0
}

/// The methods `cfg` turns on, in order, on an admitted model.
pub(crate) fn methods(r: &mut Run, cfg: &Cfg, sink: &mut Sink) {
    if cfg.cold {
        r.lp.set_cold(true);
    }
    if cfg.relbudget {
        r.lp.set_relative(REL_UNITS);
    }
    slope::run(r, sink);
    // a relative budget that stopped the loop leaves nothing to the extensions
    let more = |r: &Run| !r.lp.exhausted() && !r.lp.soft_exhausted();
    if cfg.memory && more(r) {
        perturb::run(r, sink);
    }
    if cfg.capscale && more(r) {
        capscale::run(r, sink);
    }
    if cfg.polish && more(r) {
        polish::run(r, sink);
    }
}

/// One run: detection, then the methods; the stats are written at the end.
fn fcnd_ls(ms: &mut HighsMipSolver, cfg: &Cfg) {
    if ms.terminate() {
        return;
    }
    let t0 = ms.timer_.read();
    ms.stats_.fcndls_calls += 1;
    let view = ModelView::from_solver(ms);
    let fc = match detect::detect(&view) {
        Ok(fc) => fc,
        Err(why) => {
            ms.stats_.fcndls_declined = why;
            ms.stats_.fcndls_s += ms.timer_.read() - t0;
            return;
        }
    };
    let limit = ms.options_mip_.time_limit;
    let mut lp = FlowLp::new(&view, &fc, hard_budget(cfg, limit, view.ari.len()));
    drop(view);
    if limit.is_finite() {
        let deadline = t0 + TIME_SHARE * (limit - t0).max(0.0);
        let timer = ms.timer_.clone();
        lp.set_clock(Box::new(move || deadline - timer.read()));
    }
    let seed = (0x4643_4e44u32 ^ ms.options_mip_.random_seed as u32).wrapping_add(1);
    let mut r = Run::new(&fc, lp, seed);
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
    s.fcndls_designs = fc.designs.len() as i64;
    s.fcndls_links = fc.links.len() as i64;
    s.fcndls_iters = r.slope_iters;
    s.fcndls_patterns = r.patterns;
    s.fcndls_lp_solves = r.lp.solves;
    s.fcndls_lp_iters = r.lp.iters;
    s.fcndls_stop = r.stop;
    s.fcndls_s += ms.timer_.read() - t0;
}

/// Submits a point (`try_solution` checks bounds, integrality and rows); with `lp`, a point it
/// rejects goes to the LP over the continuous columns with the integers fixed, as HiGHS's
/// `tryRoundedPoint` does. Returns whether `try_solution` accepted the point.
fn submit(ms: &mut HighsMipSolver, x: &[f64], lp: bool) -> bool {
    let ub = ms.mipdata_.upper_bound;
    ms.stats_.fcndls_submitted += 1;
    let accepted = ms.try_solution(x, kSolutionSourceFcndLs);
    if !accepted && lp {
        ms.stats_.fcndls_lp += 1;
        let _ = detach!(ms.mipdata_.heuristics, |h| {
            h.try_rounded_point(ms, 0, x, kSolutionSourceFcndLs)
        });
    }
    if ms.mipdata_.upper_bound < ub {
        ms.stats_.fcndls_found += 1;
    }
    accepted
}

#[cfg(test)]
mod tests;
