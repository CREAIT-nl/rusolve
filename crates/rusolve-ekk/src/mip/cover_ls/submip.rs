//! The LP relaxation and restricted sub-MIPs of the instance, for the lanes that need them
//! (`kernel.rs`; `lagr.rs` for an exact refinement of a small core). The pattern is the one of
//! `fcnd_ls/polish.rs`:
//!
//! - The model is rebuilt from `Cover` (the kept rows as ranges, the free rows left out, the
//!   columns with the model's indices and costs and their domain bounds), so a sub-MIP's point
//!   is a point of the presolved model as it is.
//! - `relaxation` solves the LP relaxation in a nested `Highs` (simplex, presolve off, one
//!   thread) with the work left as its iteration limit.
//! - `restricted` fixes every column outside an allowed set at zero (a column the domain fixes at
//!   one stays at one), gives `Run::best` as the start and its objective as the cutoff, and caps
//!   nodes and time. It runs on the scheduler the solve already runs (`threads = 0`: a nested
//!   `Highs` asking for another thread count is refused by `initialize_multi_threading`), with
//!   every `mip_cover_ls*` option off, so a sub-MIP never runs this heuristic.
//! - With `Run::sub_probing_off` (`mip_cover_ls_sub_probing_off`, default off) `restricted` also
//!   switches off presolve probing (`presolve_rule_off` bit `kPresolveRuleProbing`), as SCIP's
//!   sub-MIP heuristics do with fast presolving (SCIP 9, Apache-2.0: `paramset.c`
//!   `paramsetSetPresolvingFast` sets `propagating/probing/maxprerounds` to 0; `heur_rins.c`
//!   calls it for its sub-MIP). Why: probing fixes a column at one and propagates, so on dense
//!   partition rows one probe fixes every column that shares a row with it, and a pass over
//!   `n` columns costs about `n` times that. On a sppnw04 bucket sub-MIP (35 rows, 4637
//!   columns) up-probes fix about 3300 columns each; three passes (8805 probes, 2.9e7 fixings)
//!   take 6.9 s against a time share of 3.7 s, and the sub-MIP returns at its limit with no LP
//!   solved. HiGHS 1.16.0 does the same on that sub-MIP. Whether a pass is repeated turns on
//!   HiGHS's re-entry rule (early abort when the columns probing fixed exceed a twentieth of
//!   the model after 2500 probes, then again while presolve shrinks the model by more than 1 %),
//!   so a bucket a few columns different can finish in one pass, 2.8 s on an idle host. That
//!   one pass is still close to its 3.8 s share: on a loaded host it ran out at 2412 of 3479
//!   probes. Since the limit is in seconds, host speed decides whether such a sub-MIP reaches
//!   its LP. Without probing both solve to optimality in 2 to 3 s, though probing would have
//!   removed 6 % of the columns.
//!
//! Work: each simplex iteration of either is charged `iter_work` units (one per kept row, about
//! what an iteration of the dual simplex reads), all of a sub-MIP's iterations in full. The
//! budget is checked before each solve, not inside a sub-MIP, so the last one may run past it by
//! what its node cap costs.

use super::Run;
use super::detect::Cover;
use crate::lp_data::highs_run::Highs;
use crate::prelude::*;

/// What one sub-MIP gave.
#[derive(Debug)]
pub(crate) enum Sub {
    /// Its best point, if it found one.
    Done(Option<Vec<f64>>),
    /// No time or work was left to start it.
    Skipped,
    /// The sub-MIP could not be set up or run.
    Failed,
}

/// The LP relaxation's solution.
#[derive(Debug)]
pub(crate) struct Relax {
    /// Column values (the model's columns).
    pub x: Vec<f64>,
    /// Duals of the kept rows (HiGHS's sign convention: `>= 0` on a binding lower bound of a
    /// minimisation).
    pub row_dual: Vec<f64>,
    /// Reduced costs.
    pub col_dual: Vec<f64>,
    pub obj: f64,
}

/// Work units charged per simplex iteration.
pub(crate) fn iter_work(cv: &Cover) -> u64 {
    (cv.m as u64).max(1)
}

/// The instance as an LP over the model's columns (domain bounds, no integrality).
pub(crate) fn model_lp(cv: &Cover) -> HighsLp {
    let (n, m) = (cv.n, cv.m);
    let mut lower = vec![0.0; n];
    let mut upper = vec![1.0; n];
    for j in 0..n {
        if let Some(v) = cv.fixed[j] {
            let v = if v { 1.0 } else { 0.0 };
            lower[j] = v;
            upper[j] = v;
        }
    }
    let mut lp = HighsLp {
        num_col_: n as HighsInt,
        num_row_: m as HighsInt,
        col_cost_: cv.cost.clone(),
        col_lower_: lower,
        col_upper_: upper,
        row_lower_: cv.lo.iter().map(|&l| f64::from(l)).collect(),
        row_upper_: cv
            .up
            .iter()
            .map(|&u| {
                if u == u32::MAX {
                    kHighsInf
                } else {
                    f64::from(u)
                }
            })
            .collect(),
        ..HighsLp::default()
    };
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.num_col_ = n as HighsInt;
    lp.a_matrix_.num_row_ = m as HighsInt;
    lp.a_matrix_.start_ = cv.cs.iter().map(|&s| s as HighsInt).collect();
    lp.a_matrix_.index_ = cv.ci.iter().map(|&i| i as HighsInt).collect();
    lp.a_matrix_.value_ = vec![1.0; cv.ci.len()];
    lp
}

fn quiet() -> HighsOptions {
    let mut o = HighsOptions::default();
    o.output_flag = false;
    o.log_to_console = false;
    o.sync_log_options();
    o
}

/// The LP relaxation, charged to the work; `None` when no work or time is left or it does not
/// end optimal.
pub(crate) fn relaxation(r: &mut Run) -> Option<Relax> {
    let cv = r.cv;
    let secs = r.work.seconds_left();
    let iters_left = r.work.left() / iter_work(cv);
    if iters_left == 0 || secs < 0.05 || r.exhausted() {
        return None;
    }
    let mut o = quiet();
    o.threads = 1;
    o.presolve = kHighsOffString.to_string();
    o.solver = kSimplexString.to_string();
    o.time_limit = if secs.is_finite() { secs } else { 1e30 };
    o.simplex_iteration_limit = iters_left.min(kHighsIInf as u64) as HighsInt;
    let mut h = Highs::with_options(o);
    if h.pass_model(model_lp(cv)) == HighsStatus::kError {
        return None;
    }
    let _ = h.optimize_lp();
    let iters = h.get_info().simplex_iteration_count.max(0) as u64;
    r.spend(iters * iter_work(cv));
    if h.get_model_status() != HighsModelStatus::kOptimal {
        return None;
    }
    let s = h.get_solution();
    (s.col_value.len() == cv.n && s.row_dual.len() == cv.m).then(|| Relax {
        x: s.col_value.clone(),
        row_dual: s.row_dual.clone(),
        col_dual: s.col_dual.clone(),
        obj: h.get_info().objective_function_value,
    })
}

/// The options of a restricted sub-MIP: `share` of `secs`, at most `nodes` nodes, the cutoff at
/// the best objective, every `mip_cover_ls*` option off.
pub(crate) fn sub_options(r: &Run, secs: f64, nodes: HighsInt, share: f64) -> HighsOptions {
    let best = r.best_obj();
    let mut o = quiet();
    // the scheduler this thread already runs: any other count makes `run` refuse the model
    o.threads = 0;
    o.mip_racing_threads = 0;
    o.time_limit = if secs.is_finite() { share * secs } else { 1e30 };
    o.mip_max_nodes = nodes;
    o.mip_rel_gap = 0.0;
    // the sub-MIP never runs the heuristic it is part of
    o.mip_cover_ls = false;
    o.mip_cover_ls_lagr = false;
    o.mip_cover_ls_wls = false;
    o.mip_cover_ls_kernel = false;
    if r.sub_probing_off {
        o.presolve_rule_off |= 1 << kPresolveRuleProbing;
    }
    if best.is_finite() {
        o.objective_bound = best + 1e-6 * best.abs().max(1.0);
    }
    o
}

/// Solves the model with the free columns outside `allowed` fixed at zero, from `Run::best` as
/// the start and with its objective as the cutoff, at most `nodes` nodes and `share` of the
/// seconds left.
pub(crate) fn restricted(r: &mut Run, allowed: &[bool], nodes: HighsInt, share: f64) -> Sub {
    let cv = r.cv;
    let secs = r.work.seconds_left();
    if r.work.left() < iter_work(cv) || secs < 0.05 || r.exhausted() {
        return Sub::Skipped;
    }
    let mut lp = model_lp(cv);
    for j in 0..cv.n {
        if cv.fixed[j].is_none() && !allowed[j] {
            lp.col_upper_[j] = 0.0;
        }
    }
    lp.integrality_ = vec![HighsVarType::kInteger; cv.n];
    let o = sub_options(r, secs, nodes, share);
    let mut h = Highs::with_options(o);
    if h.pass_model(lp) == HighsStatus::kError {
        return Sub::Failed;
    }
    if let Some(b) = &r.best {
        let sol = HighsSolution {
            col_value: b.point(),
            ..HighsSolution::default()
        };
        h.set_solution(&sol);
    }
    let status = h.run();
    let used = h.mip_stats_.as_ref().map_or(0, |m| m.lp_iterations_total);
    r.spend(used.max(0) as u64 * iter_work(cv));
    let probing_s = h.mip_stats_.as_ref().map_or(0.0, |m| m.probing_presolve_s);
    r.notes.push(format!(
        "sub {:?} nodes {} iters {} dual {} probing {probing_s:.3} s",
        h.get_model_status(),
        h.get_info().mip_node_count,
        used,
        h.get_info().mip_dual_bound
    ));
    if status == HighsStatus::kError {
        return Sub::Failed;
    }
    let ok = h.get_info().primal_solution_status == kSolutionStatusFeasible
        && h.get_solution().col_value.len() == cv.n;
    Sub::Done(ok.then(|| h.get_solution().col_value.clone()))
}
