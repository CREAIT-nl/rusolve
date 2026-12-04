//! `mip_route_ls_orig`: read the original model when the presolved one is declined.
//!
//! Presolve reshapes some routing models (bounds merged into the degree rows, time rows
//! tightened or removed, columns substituted), so the detection declines the presolved matrix
//! while the model the user wrote is a plain two-index routing model. This lever runs the same
//! detection on the solver's copy of the original model (`HighsMipSolver::orig_model_`), searches
//! there, and maps each solution into the presolved space the way HiGHS maps a user-supplied
//! start: `HighsPostsolveStack::getReducedPrimalSolution`, as in
//! `HighsMipSolverData::queryExternalSolution`. No new presolve transform. The mapped point still
//! goes through `try_solution`; a point that does not map (the column maps disagree, or the
//! presolved model does not carry the point: a reduction that is optimality-preserving but not
//! solution-preserving) is dropped and counted, never forced.
//!
//! Original to this port: no published source.

use super::detect::{self, Routing};
use super::gate;
use crate::lp_data::hconst::{HighsVarType, ObjSense};
use crate::lp_data::highs_lp::HighsLp;
use crate::mip::prod_ls::view::ModelView;
use crate::mip::{HighsMipModel, HighsMipSolver};

/// The `ModelView` of a model held column-wise or row-wise, with the column bounds as the
/// domain. `None` for a model with no columns, or one that maximises.
pub(crate) fn view_of(lp: &HighsLp, feastol: f64) -> Option<ModelView> {
    if lp.sense_ != ObjSense::kMinimize || lp.num_col_ <= 0 {
        return None;
    }
    let (n, m) = (lp.num_col_ as usize, lp.num_row_ as usize);
    let mut a = lp.a_matrix_.clone();
    a.ensure_rowwise();
    let nnz = if m == 0 { 0 } else { a.start_[m] as usize };
    Some(ModelView {
        n,
        m,
        ars: if m == 0 {
            vec![0]
        } else {
            a.start_[..=m].iter().map(|&s| s as usize).collect()
        },
        ari: a.index_[..nnz].iter().map(|&c| c as usize).collect(),
        arv: a.value_[..nnz].to_vec(),
        rlo: lp.row_lower_[..m].to_vec(),
        rup: lp.row_upper_[..m].to_vec(),
        cost: lp.col_cost_[..n].to_vec(),
        col_lower: lp.col_lower_[..n].to_vec(),
        col_upper: lp.col_upper_[..n].to_vec(),
        dom_lower: lp.col_lower_[..n].to_vec(),
        dom_upper: lp.col_upper_[..n].to_vec(),
        integer: (0..n)
            .map(|j| {
                lp.integrality_
                    .get(j)
                    .is_some_and(|&t| t != HighsVarType::kContinuous)
            })
            .collect(),
        inc: Vec::new(),
        lp: Vec::new(),
        feastol,
    })
}

/// The routing graph of the original model and the base point (every column at its bound
/// nearest zero), or why the original cannot be used.
pub(super) fn read(ms: &HighsMipSolver) -> Result<(Routing, Vec<f64>), &'static str> {
    if matches!(ms.model_, HighsMipModel::Orig) {
        return Err("no presolved model");
    }
    let st = &ms.mipdata_.post_solve_stack;
    if st.get_orig_cols_index().len() != mip_model!(ms).num_col_ as usize {
        return Err("no column map to the presolved model");
    }
    let view = view_of(&ms.orig_model_, ms.mipdata_.feastol)
        .ok_or("original model is empty or maximises")?;
    // the presolved side's pre-check, on the copy: most models that are not routing stop here
    // instead of in the full detection (the gate never declines a model `detect` admits, and
    // gives the reason `detect` would)
    if let Some(why) = gate::check(&view) {
        return Err(why);
    }
    let g = detect::detect(&view)?;
    let base = (0..view.n)
        .map(|j| 0.0f64.clamp(view.dom_lower[j], view.dom_upper[j].max(view.dom_lower[j])))
        .collect();
    Ok((g, base))
}

/// A point of the original model in the presolved space, or `None` when it does not map.
pub(crate) fn reduce(ms: &mut HighsMipSolver, x: &[f64]) -> Option<Vec<f64>> {
    let n_pre = mip_model!(ms).num_col_ as usize;
    if x.len() != ms.orig_model_.num_col_ as usize
        || ms.mipdata_.post_solve_stack.get_orig_cols_index().len() != n_pre
        || x.iter().any(|v| !v.is_finite())
    {
        return None;
    }
    let r = ms.mipdata_.post_solve_stack.get_reduced_primal_solution(x);
    (r.len() == n_pre).then_some(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lp_data::hconst::MatrixFormat;
    use crate::lp_data::highs_options::HighsOptions;
    use crate::mip::prod_ls::test_util::Mb;
    use crate::mip::route_ls::detect::detect;
    use crate::presolve::highs_postsolve_stack::HighsPostsolveStack;

    /// A row-wise `HighsLp` holding the model of `v`.
    fn lp_of(v: &ModelView) -> HighsLp {
        let mut lp = HighsLp::default();
        lp.num_col_ = v.n as _;
        lp.num_row_ = v.m as _;
        lp.col_cost_ = v.cost.clone();
        lp.col_lower_ = v.col_lower.clone();
        lp.col_upper_ = v.col_upper.clone();
        lp.row_lower_ = v.rlo.clone();
        lp.row_upper_ = v.rup.clone();
        lp.integrality_ = v
            .integer
            .iter()
            .map(|&i| {
                if i {
                    HighsVarType::kInteger
                } else {
                    HighsVarType::kContinuous
                }
            })
            .collect();
        lp.a_matrix_.format_ = MatrixFormat::kRowwise;
        lp.a_matrix_.num_col_ = v.n as _;
        lp.a_matrix_.num_row_ = v.m as _;
        lp.a_matrix_.start_ = v.ars.iter().map(|&s| s as _).collect();
        lp.a_matrix_.index_ = v.ari.iter().map(|&c| c as _).collect();
        lp.a_matrix_.value_ = v.arv.clone();
        lp
    }

    /// TSP on `n` nodes with Miller-Tucker-Zemlin rows, as a model view.
    fn tsp(n: usize) -> ModelView {
        let mut b = Mb::new();
        let mut x = vec![vec![usize::MAX; n]; n];
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    x[i][j] = b.bin(1.0 + ((i * 7 + j * 3) % 5) as f64);
                }
            }
        }
        let u: Vec<usize> = (0..n)
            .map(|i| {
                if i == 0 {
                    0
                } else {
                    b.col(0.0, 1.0, (n - 1) as f64, false)
                }
            })
            .collect();
        for i in 0..n {
            let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[i][j], 1.0)).collect();
            let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[j][i], 1.0)).collect();
            b.row(&out, 1.0, 1.0);
            b.row(&inn, 1.0, 1.0);
        }
        let nf = n as f64;
        for i in 1..n {
            for j in 1..n {
                if i != j {
                    b.row(
                        &[(u[i], 1.0), (u[j], -1.0), (x[i][j], nf)],
                        f64::NEG_INFINITY,
                        nf - 1.0,
                    );
                }
            }
        }
        b.view()
    }

    fn solver(lp: &HighsLp) -> HighsMipSolver {
        let mut cb = Default::default();
        HighsMipSolver::new(
            &mut cb,
            &HighsOptions::default(),
            lp,
            &Default::default(),
            false,
            0,
        )
    }

    #[test]
    fn the_original_model_is_read_like_a_view_of_it() {
        let v = tsp(5);
        let mut lp = lp_of(&v);
        let back = view_of(&lp, 1e-6).unwrap();
        assert_eq!(
            (back.n, back.m, &back.ars, &back.ari),
            (v.n, v.m, &v.ars, &v.ari)
        );
        assert_eq!((&back.arv, &back.rlo, &back.rup), (&v.arv, &v.rlo, &v.rup));
        assert_eq!(
            (&back.dom_lower, &back.dom_upper),
            (&v.col_lower, &v.col_upper)
        );
        let (a, b) = (detect(&v).unwrap(), detect(&back).unwrap());
        assert_eq!(a.nn, b.nn);
        // the same model held column-wise reads the same
        lp.a_matrix_.ensure_colwise();
        let col = view_of(&lp, 1e-6).unwrap();
        assert_eq!(col.ars, v.ars);
        // (the transpose orders each row by column)
        let row = |w: &ModelView, r: usize| {
            let mut e: Vec<(usize, u64)> = (w.ars[r]..w.ars[r + 1])
                .map(|k| (w.ari[k], w.arv[k].to_bits()))
                .collect();
            e.sort();
            e
        };
        assert!((0..v.m).all(|r| row(&col, r) == row(&v, r)));
        assert_eq!(detect(&col).unwrap().nn, 5);
    }

    #[test]
    fn a_maximisation_model_is_not_read() {
        let mut lp = lp_of(&tsp(5));
        lp.sense_ = ObjSense::kMaximize;
        assert!(view_of(&lp, 1e-6).is_none());
    }

    #[test]
    fn without_a_presolved_model_there_is_nothing_to_map_to() {
        let ms = solver(&lp_of(&tsp(5)));
        assert_eq!(read(&ms).err(), Some("no presolved model"));
    }

    /// The original model of the test is read through the presolved side of the solver, whose
    /// column map drops original column 0.
    fn presolved(lp: &HighsLp, kept: &[i32]) -> HighsMipSolver {
        let mut ms = solver(lp);
        let n = lp.num_col_;
        let mut stack = HighsPostsolveStack::default();
        stack.initialize_index_maps(lp.num_row_, n);
        let map: Vec<i32> = (0..n)
            .map(|j| kept.iter().position(|&k| k == j).map_or(-1, |p| p as i32))
            .collect();
        stack.compress_index_maps(
            &vec![0; lp.num_row_ as usize]
                .iter()
                .enumerate()
                .map(|(i, _)| i as i32)
                .collect::<Vec<_>>(),
            &map,
        );
        ms.mipdata_.post_solve_stack = stack;
        ms.mipdata_.presolved_model.num_col_ = kept.len() as _;
        ms.model_ = HighsMipModel::Presolved;
        ms
    }

    #[test]
    fn a_point_maps_through_the_column_map_and_a_bad_one_is_dropped() {
        let lp = lp_of(&tsp(5));
        let n = lp.num_col_ as usize;
        let kept: Vec<i32> = (1..n as i32).collect();
        let mut ms = presolved(&lp, &kept);
        let x: Vec<f64> = (0..n).map(|j| j as f64).collect();
        let r = reduce(&mut ms, &x).unwrap();
        assert_eq!(r, x[1..].to_vec());
        // the original model is declined for its own reasons, not for the map
        assert_ne!(read(&ms).err(), Some("no presolved model"));
        // a point of the wrong length, or with a value that is not a number, is dropped
        assert!(reduce(&mut ms, &x[1..]).is_none());
        let mut bad = x.clone();
        bad[3] = f64::NAN;
        assert!(reduce(&mut ms, &bad).is_none());
        // a presolved model whose columns the map does not cover is dropped as well
        ms.mipdata_.presolved_model.num_col_ += 1;
        assert!(reduce(&mut ms, &x).is_none());
        assert_eq!(
            read(&ms).err(),
            Some("no column map to the presolved model")
        );
    }

    #[test]
    fn an_original_model_that_is_not_routing_stops_at_the_gate() {
        // a generalised assignment model: unit rows, but no binary in two of them (unequal
        // weights, so no capacity row reads as a degree row)
        let cost: Vec<Vec<f64>> = (0..5)
            .map(|i| vec![1.0 + i as f64, 6.0 - i as f64])
            .collect();
        let weight: Vec<Vec<f64>> = (0..5)
            .map(|i| vec![2.0 + (i % 3) as f64, 1.0 + (i % 2) as f64])
            .collect();
        let v = crate::mip::prod_ls::test_util::gap(&cost, &weight, &[7.0, 7.0]);
        let lp = lp_of(&v);
        let ms = presolved(&lp, &(0..lp.num_col_).collect::<Vec<_>>());
        let why = gate::check(&v).expect("the gate declines it");
        assert_eq!(read(&ms).err(), Some(why));
        assert_eq!(detect(&v).err(), Some(why));
    }

    #[test]
    fn the_original_routing_model_is_admitted_through_a_presolved_solver() {
        let lp = lp_of(&tsp(5));
        let n = lp.num_col_;
        let ms = presolved(&lp, &(0..n).collect::<Vec<_>>());
        let (g, base) = read(&ms).unwrap();
        assert_eq!(g.nn, 5);
        assert_eq!(base.len(), n as usize);
    }
}
