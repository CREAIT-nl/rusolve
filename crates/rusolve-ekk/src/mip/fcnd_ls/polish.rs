//! `mip_fcnd_ls_polish` (default off): restricted MIPs over the designs of the best patterns
//! found. Source: Gendron, Hanafi and Todosijevic, "Matheuristics based on iterative linear
//! programming and slope scaling for multicommodity capacitated fixed charge network design",
//! European Journal of Operational Research 268(1) (2018) 70-81. Their matheuristics alternate
//! linear programs (the LP relaxation with pseudo-cuts added) and restricted MIPs handed to a
//! general MIP solver, with the slope-scaling solution as the solver's start.
//!
//! What is taken from the paper: the restricted MIP of the model, warm-started from the best
//! slope-scaling point, with its objective as the cutoff. What is ours: how the restrictions are
//! chosen. The paper derives each restricted MIP from the LP solution and excludes it from the
//! later LPs by a pseudo-cut; here no pseudo-cut is added and the LP relaxation is solved once.
//!
//! - Round 0 solves the model with every design closed except the ones open in a pattern of
//!   `Run::pool` (the best patterns, at most `POOL`). When those patterns open every free design
//!   the round is skipped: that is the whole model, which the MIP solves anyway.
//! - The refinement rounds: the LP relaxation of the whole model (designs continuous in
//!   `[0, 1]`, true costs) ranks the free designs by their value `y`, highest first. Each round
//!   opens the designs of the best pattern so far plus the next `step` designs of that order not
//!   open in it; `step` starts at `STEP` of the free designs and grows by `GROWTH` per round. A
//!   round that would open every free design is not run. At most `MAX_ROUNDS` rounds.
//!
//! The sub-MIPs are `Highs` instances of their own, with every `mip_fcnd_ls*` lever off (a
//! sub-MIP never runs this heuristic), capped by `NODES` nodes and `SHARE` of the seconds left
//! each. They take `threads = 0`, i.e. the scheduler the solve already runs on: a nested `Highs`
//! that asks for a thread count other than the one its thread's scheduler was started with is
//! refused by `initialize_multi_threading`. Their LP iterations (`mip_stats_.lp_iterations_total`)
//! are charged to the run's iteration budget in full. The budget is checked before each
//! sub-solve, not inside it, so the last sub-MIP may run past it, by at most what `NODES` nodes
//! cost. Their points go to the MIP through `Run::offer`, so every point is a model point with
//! the flows of the sub-MIP and the designs those flows need.

use super::detect::Fcnd;
use super::{Run, Sink};
use crate::lp_data::highs_run::Highs;
use crate::prelude::*;

/// Node cap of one sub-MIP.
const NODES: HighsInt = 2000;
/// Share of the seconds left that one sub-MIP may use at most.
const SHARE: f64 = 0.4;
/// Refinement rounds after round 0.
const MAX_ROUNDS: usize = 4;
/// Share of the free designs the first refinement round opens on top of the best pattern.
const STEP: f64 = 0.1;
/// Factor by which the neighbourhood grows per round.
const GROWTH: f64 = 2.0;

/// What one sub-MIP gave.
enum Sub {
    /// Flows of its best point, if any.
    Done(Option<Vec<f64>>),
    /// No time or work was left to start it.
    Skipped,
    /// The sub-MIP could not be set up or run.
    Failed,
}

/// Solves the model with the designs outside `allowed` closed, from the best pattern as a start
/// and with its objective as the cutoff.
fn restricted(r: &mut Run, allowed: &[bool]) -> Sub {
    let fc = r.fc;
    let secs = r.lp.seconds_left();
    let work = r.lp.work_left();
    if work <= 0 || secs < 0.05 {
        return Sub::Skipped;
    }
    let mut lp = r.lp.lp().clone();
    for j in 0..fc.n {
        lp.col_cost_[j] = r.lp.true_cost(j);
    }
    lp.integrality_ = vec![HighsVarType::kContinuous; fc.n];
    for (d, des) in fc.designs.iter().enumerate() {
        let (lo, up) = match des.fixed {
            Some(v) => (v as u8 as f64, v as u8 as f64),
            None if allowed[d] => (0.0, 1.0),
            None => (0.0, 0.0),
        };
        lp.col_lower_[des.col] = lo;
        lp.col_upper_[des.col] = up;
        lp.integrality_[des.col] = HighsVarType::kInteger;
    }
    let best = r.best_obj();
    let mut o = HighsOptions::default();
    o.output_flag = false;
    o.log_to_console = false;
    o.sync_log_options();
    // the scheduler this thread already runs: any other count makes `run` refuse the model
    o.threads = 0;
    o.mip_racing_threads = 0;
    // each sub-MIP takes at most `SHARE` of what is left, so the rounds after it still run
    o.time_limit = if secs.is_finite() { SHARE * secs } else { 1e30 };
    o.mip_max_nodes = NODES;
    o.mip_rel_gap = 0.0;
    // the sub-MIP never runs the heuristic it is part of
    o.mip_fcnd_ls = false;
    o.mip_fcnd_ls_memory = false;
    o.mip_fcnd_ls_capscale = false;
    o.mip_fcnd_ls_polish = false;
    if best.is_finite() {
        o.objective_bound = best + 1e-6 * best.abs().max(1.0);
    }
    let mut h = Highs::with_options(o);
    if h.pass_model(lp) == HighsStatus::kError {
        return Sub::Failed;
    }
    if let Some(p) = r.pool.first() {
        let sol = HighsSolution {
            col_value: p.x.clone(),
            ..HighsSolution::default()
        };
        h.set_solution(&sol);
    }
    let status = h.run();
    // the sub-MIP's LP iterations count against the run's budget, all of them
    let used = h.mip_stats_.as_ref().map_or(0, |m| m.lp_iterations_total);
    r.lp.iters += used.max(0);
    if status == HighsStatus::kError {
        return Sub::Failed;
    }
    let ok = h.get_info().primal_solution_status == kSolutionStatusFeasible
        && h.get_solution().col_value.len() == fc.n;
    Sub::Done(ok.then(|| h.get_solution().col_value.clone()))
}

/// The values `y` of the LP relaxation of the whole model, charged to the work budget.
fn relaxation(r: &mut Run) -> Option<Vec<f64>> {
    let fc = r.fc;
    let secs = r.lp.seconds_left();
    let work = r.lp.work_left();
    if work <= 0 || secs < 0.05 {
        return None;
    }
    let mut lp = r.lp.lp().clone();
    for j in 0..fc.n {
        lp.col_cost_[j] = r.lp.true_cost(j);
    }
    for des in &fc.designs {
        let (lo, up) = match des.fixed {
            Some(v) => (v as u8 as f64, v as u8 as f64),
            None => (0.0, 1.0),
        };
        lp.col_lower_[des.col] = lo;
        lp.col_upper_[des.col] = up;
    }
    let mut o = HighsOptions::default();
    o.output_flag = false;
    o.log_to_console = false;
    o.sync_log_options();
    o.threads = 1;
    o.presolve = kHighsOffString.to_string();
    o.solver = kSimplexString.to_string();
    o.time_limit = if secs.is_finite() { secs } else { 1e30 };
    o.simplex_iteration_limit = work.min(kHighsIInf as i64) as HighsInt;
    let mut h = Highs::with_options(o);
    let _ = h.pass_model(lp);
    let _ = h.optimize_lp();
    r.lp.iters += i64::from(h.get_info().simplex_iteration_count.max(0));
    (h.get_model_status() == HighsModelStatus::kOptimal).then(|| {
        let x = &h.get_solution().col_value;
        fc.designs.iter().map(|d| x[d.col]).collect()
    })
}

/// The free designs (not fixed by the domain), highest `y` first, ties by index.
fn ranked(fc: &Fcnd, y: &[f64]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..fc.designs.len())
        .filter(|&d| fc.designs[d].fixed.is_none())
        .collect();
    order.sort_by(|&a, &b| y[b].total_cmp(&y[a]).then(a.cmp(&b)));
    order
}

/// Every free design is open in `a`.
fn every_free(fc: &Fcnd, a: &[bool]) -> bool {
    (0..fc.designs.len())
        .filter(|&d| fc.designs[d].fixed.is_none())
        .all(|d| a[d])
}

/// `base` plus the first `step` designs of `order` closed in it; `None` when that adds none or
/// opens every free design (the whole model, not a restriction).
fn neighbourhood(fc: &Fcnd, base: &[bool], order: &[usize], step: usize) -> Option<Vec<bool>> {
    let mut a = base.to_vec();
    let mut added = 0usize;
    for &d in order {
        if added >= step {
            break;
        }
        if !a[d] {
            a[d] = true;
            added += 1;
        }
    }
    (added > 0 && !every_free(fc, &a)).then_some(a)
}

/// Runs the restricted MIPs: the best patterns first, then the LP-ranked refinement rounds.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    r.stop = match rounds(r, sink, &mut Vec::new()) {
        Stop::Rounds => "polish rounds",
        Stop::Budget => "polish budget",
        Stop::Failed => "polish failed",
    };
}

/// Why the rounds ended.
#[derive(Debug, PartialEq, Eq)]
enum Stop {
    /// Every round ran (or none was left to run).
    Rounds,
    /// The work or the clock stopped them.
    Budget,
    /// A sub-MIP could not be run.
    Failed,
}

/// The rounds; each restriction solved is appended to `solved`.
fn rounds(r: &mut Run, sink: &mut Sink, solved: &mut Vec<Vec<bool>>) -> Stop {
    let fc = r.fc;
    let nd = fc.designs.len();
    if r.pool.is_empty() || nd == 0 {
        return Stop::Rounds;
    }
    let mut allowed = vec![false; nd];
    for p in &r.pool {
        for d in 0..nd {
            allowed[d] |= p.open[d];
        }
    }
    // round 0: the union of the best patterns, unless that is the whole model
    if !every_free(fc, &allowed) {
        solved.push(allowed.clone());
        match restricted(r, &allowed) {
            Sub::Done(Some(x)) => {
                r.offer(&x, sink);
            }
            Sub::Done(None) => {}
            Sub::Skipped => return Stop::Budget,
            Sub::Failed => return Stop::Failed,
        }
    }
    // refinement: the best pattern plus the next designs in LP-relaxation order
    let Some(y) = relaxation(r) else {
        return Stop::Budget;
    };
    let order = ranked(fc, &y);
    let mut step = (STEP * order.len() as f64).ceil().max(1.0);
    for _ in 0..MAX_ROUNDS {
        let base = r.pool[0].open.clone();
        let Some(a) = neighbourhood(fc, &base, &order, step as usize) else {
            break;
        };
        solved.push(a.clone());
        match restricted(r, &a) {
            Sub::Done(Some(x)) => {
                r.offer(&x, sink);
            }
            Sub::Done(None) => {}
            Sub::Skipped => return Stop::Budget,
            Sub::Failed => return Stop::Failed,
        }
        step *= GROWTH;
    }
    Stop::Rounds
}

#[cfg(test)]
mod tests {
    use super::super::detect;
    use super::super::flow::{FlowLp, Solve};
    use super::super::tests::{fcnf6, feasible, mcnd4, objective, optimum};
    use super::super::{Cfg, Run, methods};
    use super::{Stop, Sub};
    use crate::mip::prod_ls::view::ModelView;

    /// A poor start: the costliest pattern that a design-pattern enumeration finds feasible
    /// among those that leave a design closed, alone in the pool. A genuine restriction.
    fn poor_start(r: &mut Run) {
        let nd = r.fc.designs.len();
        assert!(nd <= 16);
        let mut worst: Option<super::super::Pattern> = None;
        for mask in 0..(1u32 << nd) {
            let open: Vec<bool> = (0..nd).map(|d| mask >> d & 1 == 1).collect();
            if r.complete(&open, &mut |_: &[f64], _: f64| true) != Solve::Optimal {
                continue;
            }
            let p = r.pattern(r.lp.x());
            if p.open.iter().any(|&o| !o) && worst.as_ref().is_none_or(|w| p.obj > w.obj) {
                worst = Some(p);
            }
        }
        r.pool = vec![worst.expect("a feasible restriction")];
    }

    /// Runs polish, after slope scaling or from a poor start, checking every point submitted;
    /// returns the best objective, the points in order and the restrictions solved.
    fn polished(v: &ModelView, poor: bool) -> (f64, Vec<f64>, Vec<Vec<bool>>) {
        let fc = detect::detect(v).expect("admitted");
        let lp = FlowLp::new(v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        let mut pts: Vec<f64> = Vec::new();
        let mut sink = |x: &[f64], obj: f64| {
            feasible(v, x).unwrap();
            let o = objective(v, x);
            assert!((o - obj).abs() < 1e-6 * o.abs().max(1.0), "{o} {obj}");
            pts.push(obj);
            true
        };
        if poor {
            poor_start(&mut r);
        } else {
            let cfg = Cfg {
                on: true,
                work: 1e6,
                ..Cfg::default()
            };
            methods(&mut r, &cfg, &mut sink);
        }
        let mut solved = Vec::new();
        let stop = super::rounds(&mut r, &mut sink, &mut solved);
        assert_eq!(stop, Stop::Rounds);
        (r.best_obj(), pts, solved)
    }

    #[test]
    fn after_slope_scaling_no_row_breaks_and_the_best_does_not_worsen() {
        for v in [fcnf6(), mcnd4(false), mcnd4(true)] {
            let opt = optimum(&v);
            let fc = detect::detect(&v).unwrap();
            let lp = FlowLp::new(&v, &fc, 1e6);
            let mut r = Run::new(&fc, lp, 1);
            let cfg = Cfg {
                on: true,
                work: 1e6,
                ..Cfg::default()
            };
            let mut sink = |x: &[f64], _: f64| {
                feasible(&v, x).unwrap();
                true
            };
            methods(&mut r, &cfg, &mut sink);
            let slope_best = r.best_obj();
            let (best, _, _) = polished(&v, false);
            assert!(best <= slope_best + 1e-6, "{best} worse than {slope_best}");
            assert!(best >= opt - 1e-6, "{best} below the optimum {opt}");
        }
    }

    #[test]
    fn a_poor_start_is_polished_to_the_enumerated_optimum() {
        for v in [fcnf6(), mcnd4(false), mcnd4(true)] {
            let opt = optimum(&v);
            let fc = detect::detect(&v).unwrap();
            let mut r = Run::new(&fc, FlowLp::new(&v, &fc, 1e6), 1);
            poor_start(&mut r);
            let start = r.best_obj();
            assert!(start > opt + 1e-6, "the start {start} is already optimal");
            let (best, pts, solved) = polished(&v, true);
            assert!(!solved.is_empty());
            assert!(
                (best - opt).abs() < 1e-6,
                "polish gave {best}, optimum {opt} (points {pts:?})"
            );
        }
    }

    #[test]
    fn every_sub_mip_is_a_restriction_and_keeps_the_start() {
        // a pool that opens every design: round 0 would be the whole model, so it is skipped
        let v = mcnd4(true);
        let fc = detect::detect(&v).unwrap();
        let mut r = Run::new(&fc, FlowLp::new(&v, &fc, 1e6), 1);
        let all = vec![true; fc.designs.len()];
        r.complete(&all, &mut |_: &[f64], _: f64| true);
        let mut p = r.pool[0].clone();
        p.open = all.clone();
        r.pool = vec![p];
        let mut solved = Vec::new();
        super::rounds(&mut r, &mut |_: &[f64], _: f64| true, &mut solved);
        assert!(solved.iter().all(|a| a != &all), "{solved:?}");
        // and from a poor start every neighbourhood holds the start's designs and closes one
        for v in [fcnf6(), mcnd4(false), mcnd4(true)] {
            let fc = detect::detect(&v).unwrap();
            let mut r = Run::new(&fc, FlowLp::new(&v, &fc, 1e6), 1);
            poor_start(&mut r);
            let start = r.pool[0].open.clone();
            let mut solved = Vec::new();
            super::rounds(&mut r, &mut |_: &[f64], _: f64| true, &mut solved);
            for a in &solved {
                assert!(a.iter().any(|&o| !o), "the whole model: {a:?}");
            }
            assert!((0..start.len()).all(|d| !start[d] || solved[0][d]));
        }
    }

    #[test]
    fn the_restriction_closes_the_other_designs() {
        let v = fcnf6();
        let fc = detect::detect(&v).unwrap();
        let lp = FlowLp::new(&v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        let mut sink = |_: &[f64], _: f64| true;
        let all = vec![true; fc.designs.len()];
        r.complete(&all, &mut sink);
        let mut allowed = all.clone();
        allowed[8] = false;
        allowed[9] = false;
        match super::restricted(&mut r, &allowed) {
            Sub::Done(Some(x)) => {
                feasible(&v, &x).unwrap();
                assert_eq!(x[fc.designs[8].col], 0.0);
                assert_eq!(x[fc.designs[9].col], 0.0);
            }
            _ => panic!("the restriction is feasible: the other arcs carry the flow"),
        }
    }

    #[test]
    fn a_sub_mip_runs_inside_a_solve_with_several_threads() {
        // the solve's thread runs a 2-thread scheduler; a nested `Highs` asking for 1 thread
        // would be refused by `initialize_multi_threading`
        let found = std::thread::spawn(|| {
            crate::parallel::highs_parallel::initialize_scheduler(2);
            let v = fcnf6();
            let fc = detect::detect(&v).unwrap();
            let mut r = Run::new(&fc, FlowLp::new(&v, &fc, 1e6), 1);
            poor_start(&mut r);
            let allowed = vec![true; fc.designs.len()];
            let sub = super::restricted(&mut r, &allowed);
            crate::parallel::highs_task_executor::HighsTaskExecutor::shutdown(true);
            matches!(sub, Sub::Done(Some(_)))
        })
        .join()
        .unwrap();
        assert!(found);
    }

    #[test]
    fn every_lp_iteration_of_a_sub_mip_is_charged() {
        let v = mcnd4(true);
        let fc = detect::detect(&v).unwrap();
        let used = |budget: f64| {
            let mut r = Run::new(&fc, FlowLp::new(&v, &fc, budget), 1);
            poor_start(&mut r);
            let before = r.lp.iters;
            let allowed = vec![true; fc.designs.len()];
            let _ = super::restricted(&mut r, &allowed);
            (before, r.lp.iters - before)
        };
        let (before, full) = used(1e6);
        assert!(full > 1, "the sub-MIP used {full} iterations");
        // a budget that ends inside the sub-MIP: the charge is still what it used
        let (_, charged) = used((before + full / 2) as f64);
        assert_eq!(charged, full);
    }

    #[test]
    fn domain_fixed_designs_take_no_slot_of_a_neighbourhood() {
        let mut v = fcnf6();
        let fc0 = detect::detect(&v).unwrap();
        // fix design 0 closed in the domain
        let c = fc0.designs[0].col;
        v.dom_lower[c] = 0.0;
        v.dom_upper[c] = 0.0;
        let fc = detect::detect(&v).unwrap();
        assert_eq!(fc.designs[0].fixed, Some(false));
        // the fixed design has the highest LP value: it must not be ranked
        let mut y = vec![0.0; fc.designs.len()];
        y[0] = 1.0;
        y[3] = 0.5;
        let order = super::ranked(&fc, &y);
        assert!(!order.contains(&0));
        assert_eq!(order[0], 3);
        let base = vec![false; fc.designs.len()];
        let a = super::neighbourhood(&fc, &base, &order, 1).unwrap();
        assert!(a[3] && !a[0]);
        assert_eq!(a.iter().filter(|&&o| o).count(), 1);
        // a step that would open every free design gives no neighbourhood
        assert!(super::neighbourhood(&fc, &base, &order, order.len()).is_none());
    }

    #[test]
    fn deterministic() {
        let v = mcnd4(true);
        let a = polished(&v, true);
        let b = polished(&v, true);
        assert_eq!(a.0.to_bits(), b.0.to_bits());
        assert_eq!(a.1, b.1);
        assert_eq!(a.2, b.2);
    }

    #[test]
    fn empty_pool_does_nothing() {
        let v = fcnf6();
        let fc = detect::detect(&v).unwrap();
        let lp = FlowLp::new(&v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        let mut n = 0;
        super::run(&mut r, &mut |_: &[f64], _: f64| {
            n += 1;
            true
        });
        assert_eq!(n, 0);
        assert_eq!(r.stop, "polish rounds");
    }
}
