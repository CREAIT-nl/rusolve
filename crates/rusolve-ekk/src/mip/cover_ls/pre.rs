//! `mip_cover_ls_pre`: the greedy (and, with `mip_cover_ls_lagr`, the Lagrangian heuristic) on
//! the original model, before presolve, with the point handed to the solver as a start.
//!
//! On the large rail crew models presolve alone runs past a short time limit (its dominated
//! column pass has no time check, as in HiGHS), so the in-solve heuristic never runs and the
//! solve returns with no solution, although the greedy finds a good point in a fraction of a
//! second on the model the user wrote. Here the same detection and methods run on the solver's
//! copy of the original model (`HighsMipSolver::orig_model_`, read through
//! `route_ls::orig::view_of`) before presolve starts, under the work budget of
//! `mip_cover_ls_work` and with no clock, so the run is deterministic.
//!
//! After presolve the point goes in through the path of a user-supplied start: it becomes
//! `solution_` with its objective and violations, exactly what `HighsMipSolver::new` stores for
//! a start, so `check_add_solution` maps it to the presolved space
//! (`HighsPostsolveStack::getReducedPrimalSolution`, the mapping `route_ls::orig::reduce`
//! wraps) in `run_setup`, or in `cleanup_solve` when presolve hits the time limit. No new
//! presolve transform. The start path trusts a start: it takes the mapped point's objective
//! and the violations measured in the original space. So the point is set only after checking
//! that its mapped image is feasible in the presolved model and has the same objective. When it
//! is not (presolve fixed a column the point uses, as dominated columns do), the image is
//! completed by the greedy on the presolved model (`greedy::construct` from the image, then
//! `greedy::reduce`, under a fresh `mip_cover_ls_work` budget), postsolved
//! (`HighsPostsolveStack::undoPrimal`), and checked the same way. A point that fails is dropped
//! and counted, never forced.
//!
//! Original to this port: no published source. The methods are those of `greedy.rs` and
//! `lagr.rs`, with their sources.

use super::detect::{self, Cover};
use super::{Cfg, Run, State, Work, greedy, methods, trace_text};
use crate::lp_data::hconst::ObjSense;
use crate::lp_data::highs_lp::HighsLp;
use crate::mip::prod_ls::view::ModelView;
use crate::mip::route_ls::orig;
use crate::mip::{HighsMipModel, HighsMipSolver};
use crate::prelude::*;

/// What the search on the original model found: the best point, its objective, the greedy's
/// objective, the work, the stop reason and the method trace.
pub(super) struct Found {
    pub x: Option<Vec<f64>>,
    pub obj: Option<f64>,
    pub greedy: Option<f64>,
    pub work: u64,
    pub stop: &'static str,
    pub trace: String,
    pub rows: usize,
    pub cols: usize,
}

/// The greedy and, with `cfg.lagr`, the Lagrangian heuristic on `v` (no weighting search, no
/// kernel search: both lean on the solver), under `cfg.work` units and no clock.
pub(super) fn search(
    v: &ModelView,
    cfg: &Cfg,
    negcost: bool,
    seed: u32,
) -> Result<Found, &'static str> {
    let cv = detect::detect_with(v, false, negcost)?;
    let pre = Cfg {
        wls: false,
        kernel: false,
        ..*cfg
    };
    let mut r = Run::new(&cv, Work::new(cfg.work, None), seed);
    let mut sink = |_: &[f64], _: f64| true;
    methods(&mut r, &pre, &mut sink);
    Ok(Found {
        x: r.best.as_ref().map(State::point),
        obj: r.best.as_ref().map(|s| s.obj),
        greedy: r.greedy,
        work: r.work.used,
        stop: r.stop,
        trace: trace_text(&r),
        rows: cv.m,
        cols: cv.free_cols,
    })
}

/// The greedy completion of the point `x` of the instance `cv` (columns `x` chooses stay
/// chosen, a column the domain fixes takes its fixed value), then the redundancy removal; `None`
/// when no completion exists or the budget runs out. The second value is the work spent either
/// way.
pub(super) fn complete(cv: &Cover, x: &[f64], budget: f64) -> (Option<Vec<f64>>, u64) {
    let mut r = Run::new(cv, Work::new(budget, None), 1);
    let st = State::from_point(cv, x);
    let point = greedy::construct(&mut r, st).and_then(|mut st| {
        greedy::reduce(&mut r, &mut st);
        st.feasible().then(|| st.point())
    });
    (point, r.work.used)
}

/// Runs the search on the original model once, before presolve, when `mip_cover_ls` and
/// `mip_cover_ls_pre` are on, outside sub-MIPs, and the user gave no start.
pub(crate) fn before_presolve(ms: &mut HighsMipSolver) {
    let o = &ms.options_mip_;
    let cfg = Cfg::from_options(o);
    if !(cfg.on && cfg.pre) || ms.submip || ms.solution_objective_ != kHighsInf {
        return;
    }
    let t0 = ms.timer_.read();
    let seed = (0x434f_5652u32 ^ o.random_seed as u32).wrapping_add(1);
    ms.stats_.coverls_pre_calls += 1;
    let found = match orig::view_of(&ms.orig_model_, o.mip_feasibility_tolerance) {
        None => Err("original model is empty or maximises"),
        Some(v) => search(&v, &cfg, cfg.negcost, seed),
    };
    let s = &mut ms.stats_;
    match found {
        Err(why) => s.coverls_pre_declined = why,
        Ok(f) => {
            s.coverls_pre_rows = f.rows as i64;
            s.coverls_pre_cols = f.cols as i64;
            s.coverls_pre_greedy = f.greedy;
            s.coverls_pre_obj = f.obj;
            s.coverls_pre_work = f.work.min(i64::MAX as u64) as i64;
            s.coverls_pre_stop = f.stop;
            s.coverls_pre_methods = f.trace;
            s.coverls_pre_start = if f.x.is_some() { "pending" } else { "no point" };
            ms.coverls_pre_point = f.x;
        }
    }
    ms.stats_.coverls_pre_s = ms.timer_.read() - t0;
}

/// After presolve: sets the point as the solver's start when it, or its completion in the
/// presolved space, passes the checks of the module comment.
pub(crate) fn after_presolve(ms: &mut HighsMipSolver) {
    let Some(x0) = ms.coverls_pre_point.take() else {
        return;
    };
    let t0 = ms.timer_.read();
    place(ms, x0);
    // reporting only: the clock reading decides nothing
    ms.stats_.coverls_pre_after_s = ms.timer_.read() - t0;
}

/// The body of `after_presolve`: the checks, the completion and the start.
fn place(ms: &mut HighsMipSolver, x0: Vec<f64>) {
    if ms.modelstatus_ != HighsModelStatus::kNotset {
        ms.stats_.coverls_pre_start = "presolve ended the solve";
        return;
    }
    if set_start(ms, x0.clone()) {
        ms.stats_.coverls_pre_start = "start";
        return;
    }
    ms.stats_.coverls_pre_start = match repaired(ms, &x0) {
        Err(why) => why,
        Ok(x) => {
            if set_start(ms, x) {
                "start (completed)"
            } else {
                "completion rejected"
            }
        }
    };
}

/// The image of `x0` in the presolved space completed by the greedy there, postsolved.
fn repaired(ms: &mut HighsMipSolver, x0: &[f64]) -> Result<Vec<f64>, &'static str> {
    let r = image(ms, x0).ok_or("unmapped")?;
    let cfg = Cfg::from_options(&ms.options_mip_);
    let v = orig::view_of(mip_model!(ms), ms.options_mip_.mip_feasibility_tolerance)
        .ok_or("presolved model is empty")?;
    let cv = detect::detect_with(&v, false, cfg.negcost).map_err(|_| "presolved model declined")?;
    drop(v);
    let (rp, work) = complete(&cv, &r, cfg.work);
    ms.stats_.coverls_pre_complete_work = work.min(i64::MAX as u64) as i64;
    let rp = rp.ok_or("no completion")?;
    if matches!(ms.model_, HighsMipModel::Orig) {
        return Ok(rp);
    }
    let mut sol = HighsSolution::default();
    sol.col_value = rp;
    sol.value_valid = true;
    ms.mipdata_
        .post_solve_stack
        .undo_primal(&ms.options_mip_, &mut sol, -1, false);
    sol.col_value.truncate(ms.orig_model_.num_col_ as usize);
    Ok(sol.col_value)
}

/// `x` in the solver's space: itself without presolve, else its reduced image.
fn image(ms: &mut HighsMipSolver, x: &[f64]) -> Option<Vec<f64>> {
    if matches!(ms.model_, HighsMipModel::Orig) {
        (x.len() == ms.orig_model_.num_col_ as usize).then(|| x.to_vec())
    } else {
        orig::reduce(ms, x)
    }
}

/// Feasibility of `x` in `lp` and its objective (with the offset), at the MIP tolerance.
fn feasible_in(ms: &HighsMipSolver, lp: &HighsLp, x: &[f64]) -> Option<f64> {
    let (mut bv, mut rv, mut iv) = (0.0, 0.0, 0.0);
    let mut obj = HighsCDouble::from(0.0);
    ms.solution_feasible(Some(lp), x, None, &mut bv, &mut rv, &mut iv, &mut obj)
        .then(|| f64::from(obj))
}

/// Sets `x` (original space) as the start when it is feasible in the original model, its
/// image is feasible in the presolved model, and the two objectives agree to the tolerance
/// `check_add_solution` uses to report a difference. Returns whether it did.
fn set_start(ms: &mut HighsMipSolver, x: Vec<f64>) -> bool {
    if ms.orig_model_.sense_ != ObjSense::kMinimize {
        return false;
    }
    let Some(obj) = feasible_in(ms, &ms.orig_model_, &x) else {
        return false;
    };
    let Some(r) = image(ms, &x) else {
        return false;
    };
    let Some(robj) = feasible_in(ms, mip_model!(ms), &r) else {
        return false;
    };
    if (robj - obj).abs() / (1.0 + obj.abs()) > ms.options_mip_.mip_feasibility_tolerance {
        return false;
    }
    // what `HighsMipSolver::new` stores for a user-supplied start
    let (mut bv, mut rv, mut iv) = (0.0, 0.0, 0.0);
    let mut o = HighsCDouble::from(0.0);
    ms.solution_feasible(None, &x, None, &mut bv, &mut rv, &mut iv, &mut o);
    ms.bound_violation_ = bv;
    ms.row_violation_ = rv;
    ms.integrality_violation_ = iv;
    ms.solution_objective_ = f64::from(o);
    ms.solution_ = x;
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mip::prod_ls::test_util::Mb;

    /// A set covering model: 6 rows, 8 columns.
    fn scp() -> ModelView {
        let mut b = Mb::new();
        let cost = [3.0, 2.0, 4.0, 1.0, 5.0, 2.0, 3.0, 6.0];
        let cols: Vec<usize> = cost.iter().map(|&w| b.bin(w)).collect();
        let rows: [&[usize]; 6] = [
            &[0, 1, 7],
            &[1, 2],
            &[2, 3, 7],
            &[3, 4],
            &[4, 5, 6],
            &[0, 5, 6, 7],
        ];
        for r in rows {
            let terms: Vec<(usize, f64)> = r.iter().map(|&j| (cols[j], 1.0)).collect();
            b.row(&terms, 1.0, f64::INFINITY);
        }
        b.view()
    }

    fn covers(v: &ModelView, x: &[f64]) -> bool {
        (0..v.m).all(|r| {
            let act: f64 = (v.ars[r]..v.ars[r + 1])
                .map(|k| v.arv[k] * x[v.ari[k]])
                .sum();
            act >= v.rlo[r] - 1e-9 && act <= v.rup[r] + 1e-9
        })
    }

    fn cfg(lagr: bool) -> Cfg {
        Cfg {
            on: true,
            work: 1e7,
            lagr,
            ..Cfg::default()
        }
    }

    #[test]
    fn search_finds_a_feasible_point_and_is_deterministic() {
        let v = scp();
        for lagr in [false, true] {
            let a = search(&v, &cfg(lagr), false, 7).expect("admitted");
            let b = search(&v, &cfg(lagr), false, 7).expect("admitted");
            let x = a.x.clone().expect("a point");
            assert!(covers(&v, &x));
            let obj: f64 = (0..v.n).map(|j| v.cost[j] * x[j]).sum();
            assert!((obj - a.obj.unwrap()).abs() < 1e-9);
            assert!(a.obj.unwrap() <= a.greedy.unwrap() + 1e-9);
            assert_eq!(a.x, b.x);
            assert_eq!(a.work, b.work);
            assert!(a.trace.starts_with("greedy"), "{}", a.trace);
            assert_eq!(a.trace.contains("lagr"), lagr, "{}", a.trace);
        }
    }

    #[test]
    fn complete_covers_what_a_dropped_column_left_open() {
        let v = scp();
        let cv = detect::detect_with(&v, false, false).unwrap();
        let x = search(&v, &cfg(false), false, 1).unwrap().x.unwrap();
        // drop each chosen column in turn, as a presolve fixing would
        for j in (0..v.n).filter(|&j| x[j] > 0.5) {
            let mut y = x.clone();
            y[j] = 0.0;
            let (z, work) = complete(&cv, &y, 1e7);
            let z = z.expect("a completion");
            assert!(covers(&v, &z), "{z:?}");
            // the completion's work is reported (mip_cover_ls_pre's report line counts it)
            assert!(work > 0);
        }
        // no budget: no completion, and the work spent is still returned
        let j = (0..v.n).find(|&j| x[j] > 0.5).unwrap();
        let mut y = x.clone();
        y[j] = 0.0;
        assert_eq!(complete(&cv, &y, 0.0).0, None);
        // a point already feasible comes back feasible and no dearer
        let z = complete(&cv, &x, 1e7).0.unwrap();
        let cost = |p: &[f64]| (0..v.n).map(|j| v.cost[j] * p[j]).sum::<f64>();
        assert!(cost(&z) <= cost(&x) + 1e-9);
    }

    #[test]
    fn declined_outside_the_class() {
        let mut b = Mb::new();
        let x = b.bin(1.0);
        let y = b.bin(1.0);
        b.row(&[(x, 2.0), (y, 1.0)], 1.0, f64::INFINITY);
        assert!(search(&b.view(), &cfg(false), false, 1).is_err());
    }
}
