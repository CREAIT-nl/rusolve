//! Gate, detection, greedy and helper tests on small covering models built as `ModelView`s: a
//! set covering model against enumeration, a multicover, a set partitioning model, a covering
//! model with GUB packing rows, and models the gate must decline. Every point the heuristic
//! submits is checked against every row and bound of the model.

use super::detect::{self, Cover};
use super::gate::{self, Kind};
use super::{Cfg, Run, State, Work, greedy, methods, submip};
use crate::mip::prod_ls::test_util::{Mb, gap};
use crate::mip::prod_ls::view::ModelView;

const INF: f64 = f64::INFINITY;

/// Bounds, integrality and rows of `v` hold at `x` (absolute tolerance 1e-6).
fn feasible(v: &ModelView, x: &[f64]) -> Result<(), String> {
    let tol = 1e-6;
    for j in 0..v.n {
        if x[j] < v.col_lower[j] - tol || x[j] > v.col_upper[j] + tol {
            return Err(format!("column {j} = {} out of bounds", x[j]));
        }
        if v.integer[j] && (x[j] - x[j].round()).abs() > tol {
            return Err(format!("column {j} = {} fractional", x[j]));
        }
    }
    for r in 0..v.m {
        let act: f64 = (v.ars[r]..v.ars[r + 1])
            .map(|k| v.arv[k] * x[v.ari[k]])
            .sum();
        if act < v.rlo[r] - tol || act > v.rup[r] + tol {
            return Err(format!(
                "row {r}: {act} not in [{}, {}]",
                v.rlo[r], v.rup[r]
            ));
        }
    }
    Ok(())
}

fn objective(v: &ModelView, x: &[f64]) -> f64 {
    (0..v.n).map(|j| v.cost[j] * x[j]).sum()
}

/// The optimum over every 0/1 point (at most 20 columns), `INF` when none is feasible.
fn optimum(v: &ModelView) -> f64 {
    assert!(v.n <= 20);
    let mut best = INF;
    for mask in 0u32..(1 << v.n) {
        let x: Vec<f64> = (0..v.n).map(|j| f64::from((mask >> j) & 1)).collect();
        if feasible(v, &x).is_ok() {
            best = best.min(objective(v, &x));
        }
    }
    best
}

/// Runs the methods `cfg` turns on and checks every point submitted; returns the best objective
/// (`INF` when none), the points submitted, the greedy's objective and the stop reason.
fn heuristic(v: &ModelView, cfg: &Cfg) -> (f64, usize, Option<f64>, &'static str) {
    let cv = detect::detect_with(v, false, cfg.negcost).expect("admitted");
    let mut r = Run::new(&cv, Work::new(cfg.work, None), 1);
    let mut points = 0;
    let mut best = INF;
    let mut sink = |x: &[f64], obj: f64| {
        feasible(v, x).unwrap();
        let o = objective(v, x);
        assert!((o - obj).abs() < 1e-9 * o.abs().max(1.0), "{o} {obj}");
        assert!(
            obj < best,
            "a submitted point must improve: {obj} after {best}"
        );
        best = obj;
        points += 1;
        true
    };
    methods(&mut r, cfg, &mut sink);
    assert_eq!(r.best_obj(), best);
    assert_eq!(r.submitted as usize, points);
    (best, points, r.greedy, r.stop)
}

fn on() -> Cfg {
    Cfg {
        on: true,
        work: 1e7,
        ..Cfg::default()
    }
}

/// Every lane on together: each point they offer is checked against every row by the sink.
fn all_on() -> Cfg {
    Cfg {
        lagr: true,
        wls: true,
        kernel: true,
        ..on()
    }
}

/// A set covering model: `rows[i]` lists the columns of row `i`, each row `>= b[i]`.
fn scp(cost: &[f64], rows: &[&[usize]], b: &[f64]) -> ModelView {
    let mut m = Mb::new();
    for &c in cost {
        m.bin(c);
    }
    for (i, r) in rows.iter().enumerate() {
        let e: Vec<_> = r.iter().map(|&j| (j, 1.0)).collect();
        m.row(&e, b[i], INF);
    }
    m.view()
}

/// Twelve columns over ten rows; the cheap columns overlap so the ratio rule is tempted.
fn scp12() -> ModelView {
    let cost = [3.0, 2.0, 4.0, 1.0, 5.0, 2.0, 3.0, 6.0, 2.0, 4.0, 3.0, 7.0];
    let rows: [&[usize]; 10] = [
        &[0, 3, 7],
        &[0, 1, 8],
        &[1, 4, 11],
        &[2, 3, 9],
        &[2, 5, 10],
        &[4, 6, 11],
        &[5, 7, 8],
        &[6, 9, 10],
        &[0, 6, 11],
        &[1, 5, 9],
    ];
    scp(&cost, &rows, &[1.0; 10])
}

#[test]
fn scp_greedy_is_feasible_and_near_the_enumerated_optimum() {
    let v = scp12();
    let opt = optimum(&v);
    assert!(opt.is_finite());
    let (best, points, greedy, stop) = heuristic(&v, &on());
    assert_eq!(points, 1);
    assert_eq!(greedy, Some(best));
    assert_eq!(stop, "greedy");
    assert!(best >= opt - 1e-9);
    // Chvatal's bound: H(3) = 11/6 times the optimum
    assert!(best <= opt * 11.0 / 6.0 + 1e-9, "{best} vs {opt}");
}

#[test]
fn greedy_reduction_leaves_no_redundant_column() {
    let v = scp12();
    let cv = detect::detect(&v, false).unwrap();
    let mut r = Run::new(&cv, Work::new(1e7, None), 1);
    let mut st = greedy::construct(&mut r, State::new(&cv)).unwrap();
    greedy::reduce(&mut r, &mut st);
    assert!(st.feasible());
    for j in (0..cv.n).filter(|&j| st.x[j]) {
        assert!(
            cv.col(j).iter().any(|&i| st.cov[i] <= cv.lo[i]),
            "column {j} is redundant"
        );
    }
}

#[test]
fn greedy_picks_the_known_ratio_order() {
    // column 2 covers all three rows at ratio 4/3 < 2, beating the singletons of cost 2
    let v = scp(
        &[2.0, 2.0, 4.0, 2.0],
        &[&[0, 2], &[1, 2], &[2, 3]],
        &[1.0; 3],
    );
    let (best, ..) = heuristic(&v, &on());
    assert_eq!(best, 4.0);
    assert_eq!(optimum(&v), 4.0);
}

#[test]
fn multicover_rows_get_their_demand() {
    let cost = [1.0, 2.0, 1.0, 3.0, 2.0, 1.0, 2.0];
    let rows: [&[usize]; 5] = [
        &[0, 1, 2, 3],
        &[1, 3, 4],
        &[0, 4, 5, 6],
        &[2, 5, 6],
        &[3, 4, 6],
    ];
    let v = scp(&cost, &rows, &[2.0, 2.0, 3.0, 1.0, 2.0]);
    let cv = detect::detect(&v, false).unwrap();
    assert_eq!(cv.kind[0], Kind::Cover(2));
    assert_eq!(cv.kind[2], Kind::Cover(3));
    let opt = optimum(&v);
    let (best, points, ..) = heuristic(&v, &on());
    assert_eq!(points, 1);
    assert!(best >= opt - 1e-9 && best.is_finite());
}

/// A small set partitioning model: six rows, ten columns (crew pairings).
fn spp() -> ModelView {
    let cost = [5.0, 4.0, 6.0, 3.0, 7.0, 2.0, 4.0, 5.0, 3.0, 8.0];
    let cols: [&[usize]; 10] = [
        &[0, 1],
        &[2, 3],
        &[4, 5],
        &[0, 2],
        &[1, 3, 5],
        &[4],
        &[1, 4],
        &[3, 5],
        &[0],
        &[0, 1, 2, 3, 4, 5],
    ];
    let mut m = Mb::new();
    for &c in &cost {
        m.bin(c);
    }
    for i in 0..6 {
        let e: Vec<_> = (0..10)
            .filter(|&j| cols[j].contains(&i))
            .map(|j| (j, 1.0))
            .collect();
        m.row(&e, 1.0, 1.0);
    }
    m.view()
}

#[test]
fn spp_points_never_over_cover() {
    let v = spp();
    let cv = detect::detect(&v, false).unwrap();
    assert_eq!(cv.part_rows, 6);
    let opt = optimum(&v);
    assert!(opt.is_finite());
    let (best, points, greedy, stop) = heuristic(&v, &all_on());
    // the greedy either finds a partition (checked by the sink) or submits nothing
    match greedy {
        Some(g) => {
            assert_eq!(points, 1);
            assert_eq!(best, g);
            assert!(g >= opt - 1e-9);
        }
        None => {
            assert_eq!(points, 0);
            assert_eq!(stop, "greedy infeasible");
        }
    }
}

#[test]
fn spp_greedy_respects_partition_rows() {
    // d is cheapest per row and fills row 2, which blocks a; b completes the partition
    let mut m = Mb::new();
    let a = m.bin(1.0); // rows 0, 1, 2
    let b = m.bin(10.0); // rows 0, 1
    let c = m.bin(10.0); // row 2
    let d = m.bin(0.1); // rows 2, 3
    m.row(&[(a, 1.0), (b, 1.0)], 1.0, 1.0);
    m.row(&[(a, 1.0), (b, 1.0)], 1.0, 1.0);
    m.row(&[(a, 1.0), (c, 1.0), (d, 1.0)], 1.0, 1.0);
    m.row(&[(d, 1.0)], 1.0, 1.0);
    let v = m.view();
    assert_eq!(optimum(&v), 10.1);
    let (best, points, greedy, stop) = heuristic(&v, &on());
    // the greedy picks d first (ratio 0.05), then b; a is blocked: a partition after all
    assert_eq!((points, greedy, best), (1, Some(10.1), 10.1));
    assert_eq!(stop, "greedy");
    // a (ratio 1/2) is picked first and blocks b, row 2's only column: no partition exists
    // with a, the greedy gives up and submits nothing (the optimum is b + c)
    let mut m = Mb::new();
    let a = m.bin(1.0); // rows 0, 1
    let b = m.bin(3.0); // rows 1, 2
    let c = m.bin(3.0); // row 0
    m.row(&[(a, 1.0), (c, 1.0)], 1.0, 1.0);
    m.row(&[(a, 1.0), (b, 1.0)], 1.0, 1.0);
    m.row(&[(b, 1.0)], 1.0, 1.0);
    let v = m.view();
    assert_eq!(optimum(&v), 6.0);
    // the greedy alone: the Lagrangian lane (lagr.rs) does find this partition
    let (best, points, greedy, stop) = heuristic(&v, &on());
    assert_eq!((best, points, greedy), (INF, 0, None));
    assert_eq!(stop, "greedy infeasible");
    // the weighting local search repairs it
    let wls = Cfg { wls: true, ..on() };
    let (best, points, greedy, _) = heuristic(&v, &wls);
    assert_eq!((best, points, greedy), (6.0, 1, None));
}

#[test]
fn scp_with_gub_packing_rows() {
    // shifts: rows 0-4 are periods to cover, rows 5 and 6 allow one shift per worker
    let cost = [4.0, 3.0, 5.0, 4.0, 3.0, 5.0];
    let periods: [&[usize]; 5] = [&[0, 3], &[0, 1, 3, 4], &[1, 4], &[1, 2, 4, 5], &[2, 5]];
    let mut m = Mb::new();
    for &c in &cost {
        m.bin(c);
    }
    for p in periods {
        let e: Vec<_> = p.iter().map(|&j| (j, 1.0)).collect();
        m.row(&e, 1.0, INF);
    }
    m.row(&[(0, 1.0), (1, 1.0), (2, 1.0)], -INF, 1.0);
    m.row(&[(3, 1.0), (4, 1.0), (5, 1.0)], -INF, 1.0);
    let v = m.view();
    let cv = detect::detect(&v, false).unwrap();
    assert_eq!((cv.cover_rows, cv.pack_rows), (5, 2));
    let opt = optimum(&v);
    let (best, _, greedy, _) = heuristic(&v, &all_on());
    if let Some(g) = greedy {
        assert!(g >= opt - 1e-9);
        assert_eq!(best, g);
    }
}

#[test]
fn negated_rows_and_fixed_columns_are_read() {
    // -x0 - x1 <= -1 is a cover row; x2 fixed at one by its domain counts, x3 fixed at zero
    // may have any cost
    let mut m = Mb::new();
    let x0 = m.bin(3.0);
    let x1 = m.bin(2.0);
    let x2 = m.col(1.0, 1.0, 1.0, true);
    let x3 = m.col(-5.0, 0.0, 0.0, true);
    m.row(&[(x0, -1.0), (x1, -1.0)], -INF, -1.0);
    m.row(&[(x1, 1.0), (x2, 1.0), (x3, 1.0)], 1.0, INF);
    let v = m.view();
    let cv = detect::detect(&v, false).unwrap();
    assert_eq!(cv.kind, vec![Kind::Cover(1), Kind::Cover(1)]);
    assert_eq!(cv.fixed, vec![None, None, Some(true), Some(false)]);
    assert_eq!(cv.free_cols, 2);
    let (best, ..) = heuristic(&v, &on());
    assert_eq!(best, 3.0);
}

fn declined(v: &ModelView) -> &'static str {
    let why = gate::check(v, false).expect("declined");
    assert_eq!(detect::detect(v, false).err(), Some(why));
    why
}

#[test]
fn declines_outside_the_class() {
    // knapsack
    let mut m = Mb::new();
    let a = m.bin(-3.0);
    let b = m.bin(-4.0);
    m.row(&[(a, 2.0), (b, 3.0)], -INF, 4.0);
    assert_eq!(declined(&m.view()), "a free column has a negative cost");
    let mut m = Mb::new();
    let a = m.bin(3.0);
    let b = m.bin(4.0);
    m.row(&[(a, 2.0), (b, 3.0)], 4.0, INF);
    assert_eq!(
        declined(&m.view()),
        "a row has a coefficient other than one"
    );
    // routing (assignment rows plus a capacity row): the generalised assignment model
    let v = gap(
        &[vec![1.0, 2.0], vec![2.0, 1.0]],
        &[vec![3.0, 2.0], vec![2.0, 3.0]],
        &[4.0, 4.0],
    );
    assert_eq!(declined(&v), "a row has a coefficient other than one");
    // routing: the degree rows of a four-city tour, sum = 2 over three edges
    let mut m = Mb::new();
    let e: Vec<_> = (0..6).map(|_| m.bin(1.0)).collect();
    for city in [[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]] {
        let r: Vec<_> = city.iter().map(|&k| (e[k], 1.0)).collect();
        m.row(&r, 2.0, 2.0);
    }
    assert_eq!(
        declined(&m.view()),
        "a row is neither a cover, a partition nor a packing row"
    );
    // a general integer
    let mut m = Mb::new();
    let a = m.col(1.0, 0.0, 3.0, true);
    let b = m.bin(1.0);
    m.row(&[(a, 1.0), (b, 1.0)], 1.0, INF);
    assert_eq!(declined(&m.view()), "a column is not binary");
    // a continuous column
    let mut m = Mb::new();
    let a = m.col(1.0, 0.0, 1.0, false);
    m.row(&[(a, 1.0)], 1.0, INF);
    assert_eq!(declined(&m.view()), "a column is not binary");
    // a coefficient of 2 in an otherwise covering model
    let mut m = Mb::new();
    let a = m.bin(1.0);
    let b = m.bin(1.0);
    m.row(&[(a, 1.0), (b, 2.0)], 1.0, INF);
    assert_eq!(
        declined(&m.view()),
        "a row has a coefficient other than one"
    );
    // mixed signs
    let mut m = Mb::new();
    let a = m.bin(1.0);
    let b = m.bin(1.0);
    m.row(&[(a, 1.0), (b, -1.0)], 0.0, INF);
    assert_eq!(
        declined(&m.view()),
        "a row has a coefficient other than one"
    );
    // sum <= 2 over three columns, sum = 2, a two-sided cover row
    for (lo, up) in [(-INF, 2.0), (2.0, 2.0), (1.0, 2.0)] {
        let mut m = Mb::new();
        let c: Vec<_> = (0..3).map(|_| (m.bin(1.0), 1.0)).collect();
        m.row(&c, lo, up);
        m.row(&c, 1.0, INF);
        assert_eq!(
            declined(&m.view()),
            "a row is neither a cover, a partition nor a packing row",
            "{lo} {up}"
        );
    }
    // packing rows only
    let mut m = Mb::new();
    let c: Vec<_> = (0..3).map(|_| (m.bin(1.0), 1.0)).collect();
    m.row(&c, -INF, 1.0);
    assert_eq!(declined(&m.view()), "no cover or partition row");
    // a row no 0/1 point satisfies
    let mut m = Mb::new();
    let c: Vec<_> = (0..2).map(|_| (m.bin(1.0), 1.0)).collect();
    m.row(&c, 3.0, INF);
    assert_eq!(declined(&m.view()), "a row cannot be satisfied");
    // maximisation
    assert_eq!(gate::check(&scp12(), true), Some("the model maximises"));
}

#[test]
fn rows_round_inward() {
    // 0.5 <= x0 + x1 + x2 <= 1.7 is a partition row; sum >= 1.000000000001 is a cover row
    let mut m = Mb::new();
    let c: Vec<_> = (0..3).map(|_| (m.bin(1.0), 1.0)).collect();
    m.row(&c, 0.5, 1.7);
    m.row(&c, 1.0 + 1e-12, INF);
    m.row(&c, -2.0, 7.0);
    let v = m.view();
    assert_eq!(gate::row(&v, 0).unwrap().0, Kind::Partition);
    assert_eq!(gate::row(&v, 1).unwrap().0, Kind::Cover(1));
    assert_eq!(gate::row(&v, 2).unwrap().0, Kind::Free);
    let cv = detect::detect(&v, false).unwrap();
    assert_eq!(cv.m, 2);
}

#[test]
fn flip_delta_matches_recomputation() {
    let v = spp();
    let cv = detect::detect(&v, false).unwrap();
    let mut r = Run::new(&cv, Work::new(1e7, None), 7);
    let mut st = State::new(&cv);
    for step in 0..200 {
        let j = r.rng.integer_sup(cv.n as i32) as usize;
        let (dobj, dviol) = r.delta(&st, j);
        let before = (st.obj, st.viol);
        r.flip(&mut st, j);
        let fresh = State::from_x(&cv, st.x.clone());
        assert_eq!(st.cov, fresh.cov, "step {step}");
        assert_eq!(st.viol, fresh.viol);
        assert!((st.obj - fresh.obj).abs() < 1e-9);
        assert_eq!(st.viol as i64 - before.1 as i64, dviol);
        assert!((st.obj - before.0 - dobj).abs() < 1e-9);
    }
    assert!(r.work.used > 0);
}

#[test]
fn deterministic_and_bounded_by_work() {
    let v = scp12();
    let a = heuristic(&v, &on());
    let b = heuristic(&v, &on());
    assert_eq!(a, b);
    // no work: nothing found, stop says why
    let cfg = Cfg { work: 0.0, ..on() };
    let (best, points, greedy, stop) = heuristic(&v, &cfg);
    assert_eq!((best, points, greedy), (INF, 0, None));
    assert_eq!(stop, "budget");
}

fn cover_of(v: &ModelView) -> Cover {
    detect::detect(v, false).unwrap()
}

#[test]
fn relaxation_and_restricted_submip() {
    let v = scp12();
    let cv = cover_of(&v);
    let opt = optimum(&v);
    let mut r = Run::new(&cv, Work::new(1e9, None), 1);
    let lp = submip::relaxation(&mut r).expect("LP optimal");
    assert!(lp.obj <= opt + 1e-6);
    assert_eq!(lp.row_dual.len(), cv.m);
    assert!(r.work.used > 0);
    // the greedy's point as the start, every column allowed: the sub-MIP reaches the optimum
    // or proves the start optimal (no better point under the cutoff)
    let mut sink = |_: &[f64], _: f64| true;
    greedy::run(&mut r, &mut sink);
    let start = r.best_obj();
    let used = r.work.used;
    match submip::restricted(&mut r, &vec![true; cv.n], 1000, 1.0) {
        submip::Sub::Done(Some(x)) => {
            feasible(&v, &x).unwrap();
            assert!((objective(&v, &x) - opt).abs() < 1e-6);
        }
        submip::Sub::Done(None) => assert!((start - opt).abs() < 1e-6),
        other => panic!("{other:?}"),
    }
    assert!(r.work.used >= used);
    // nothing allowed: only the all-zero point, which covers nothing
    r.best = None;
    match submip::restricted(&mut r, &vec![false; cv.n], 1000, 1.0) {
        submip::Sub::Done(x) => assert!(x.is_none()),
        other => panic!("{other:?}"),
    }
}

/// A deterministic set partitioning model with dense rows: `rows` rows (a multiple of 4), a
/// planted partition of `rows / 4` columns of 4 consecutive rows each (cost 40 each), and `cols`
/// random columns of 4 distinct rows each (integer costs 20 to 59). Every column shares a row
/// with about half of the others, so a probe that fixes one at one fixes many at zero.
fn dense_spp(rows: usize, cols: usize) -> ModelView {
    let mut s = 0x2545_f491_4f6c_dd1du64;
    let mut next = |k: usize| {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s % k as u64) as usize
    };
    let mut m = Mb::new();
    let mut col_rows: Vec<Vec<usize>> = vec![];
    for g in 0..rows / 4 {
        m.bin(40.0);
        col_rows.push((4 * g..4 * g + 4).collect());
    }
    for _ in 0..cols {
        m.bin((20 + next(40)) as f64);
        let mut rs: Vec<usize> = vec![];
        while rs.len() < 4 {
            let i = next(rows);
            if !rs.contains(&i) {
                rs.push(i);
            }
        }
        col_rows.push(rs);
    }
    for i in 0..rows {
        let e: Vec<_> = (0..col_rows.len())
            .filter(|&j| col_rows[j].contains(&i))
            .map(|j| (j, 1.0))
            .collect();
        m.row(&e, 1.0, 1.0);
    }
    m.view()
}

/// The restricted sub-MIP over every column, with `mip_cover_ls_sub_probing_off` as `off`: its
/// point, objective and note.
fn dense_sub(v: &ModelView, off: bool) -> (Vec<f64>, f64, String) {
    let cv = cover_of(v);
    let mut r = Run::new(&cv, Work::new(1e12, None), 1);
    r.sub_probing_off = off;
    match submip::restricted(&mut r, &vec![true; cv.n], 100000, 1.0) {
        submip::Sub::Done(Some(x)) => {
            feasible(v, &x).unwrap();
            let o = objective(v, &x);
            (x, o, r.notes.pop().unwrap())
        }
        other => panic!("{other:?}"),
    }
}

/// The probing clock of the restricted sub-MIP's options over every column of `v`, with
/// `mip_cover_ls_sub_probing_off` as `off`. Zero exactly when presolve never entered probing:
/// the clock is started only there, so whether it is zero does not depend on how fast the
/// host is.
fn dense_probing_clock(v: &ModelView, off: bool) -> f64 {
    use crate::lp_data::highs_run::Highs;
    use crate::prelude::HighsVarType;
    let cv = cover_of(v);
    let mut r = Run::new(&cv, Work::new(1e12, None), 1);
    r.sub_probing_off = off;
    let mut lp = submip::model_lp(&cv);
    lp.integrality_ = vec![HighsVarType::kInteger; cv.n];
    let mut h = Highs::with_options(submip::sub_options(&r, INF, 100000, 1.0));
    h.pass_model(lp);
    h.run();
    h.mip_stats_.as_ref().unwrap().probing_presolve_s
}

#[test]
fn sub_probing_off_skips_probing_and_keeps_the_optimum() {
    let v = dense_spp(24, 300);
    let (_, with, note_with) = dense_sub(&v, false);
    let (x, without, note_without) = dense_sub(&v, true);
    // both solve the sub-MIP to optimality: the same objective
    assert!((with - without).abs() < 1e-6, "{with} {without}");
    assert!(note_with.starts_with("sub kOptimal"), "{note_with}");
    assert!(note_without.starts_with("sub kOptimal"), "{note_without}");
    // the lever's sub-MIP never enters probing; the default one does (the clock is compared
    // with zero, not read at the note's three decimals, which a fast host can round to zero)
    assert!(note_without.ends_with("probing 0.000 s"), "{note_without}");
    assert_eq!(dense_probing_clock(&v, true), 0.0);
    assert!(dense_probing_clock(&v, false) > 0.0);
    // deterministic: the same point again
    assert_eq!(dense_sub(&v, true).0, x);
}

#[test]
fn sub_probing_off_changes_only_the_probing_bit() {
    use crate::prelude::{HighsOptions, kPresolveRuleProbing};
    let v = scp12();
    let cv = cover_of(&v);
    let mut r = Run::new(&cv, Work::new(1e9, None), 1);
    let default = HighsOptions::default().presolve_rule_off;
    let off = submip::sub_options(&r, 10.0, 100, 0.5);
    assert_eq!(off.presolve_rule_off, default);
    r.sub_probing_off = true;
    let on = submip::sub_options(&r, 10.0, 100, 0.5);
    assert_eq!(on.presolve_rule_off, default | (1 << kPresolveRuleProbing));
    assert_eq!(
        (on.time_limit, on.mip_max_nodes, on.objective_bound),
        (off.time_limit, off.mip_max_nodes, off.objective_bound)
    );
}

/// A deterministic random set covering model (`rows` rows, `cols` columns, 3 to 5 columns per
/// row, integer costs 1 to 20).
fn random_scp(rows: usize, cols: usize) -> ModelView {
    let mut s = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = |k: usize| {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s % k as u64) as usize
    };
    let mut m = Mb::new();
    for _ in 0..cols {
        m.bin((1 + next(20)) as f64);
    }
    for _ in 0..rows {
        let mut cs: Vec<usize> = (0..3 + next(3)).map(|_| next(cols)).collect();
        cs.sort_unstable();
        cs.dedup();
        let e: Vec<_> = cs.iter().map(|&j| (j, 1.0)).collect();
        m.row(&e, 1.0, INF);
    }
    m.view()
}

fn stall_on() -> Cfg {
    Cfg {
        stall: true,
        ..all_on()
    }
}

#[test]
fn stall_stops_the_weighting_search_before_the_budget() {
    let v = random_scp(60, 240);
    let wls = Cfg {
        wls: true,
        work: 1e8,
        ..on()
    };
    let (best_off, _, _, stop_off) = heuristic(&v, &wls);
    assert_eq!(stop_off, "budget", "without the lever wls spends it all");
    let stall = Cfg { stall: true, ..wls };
    let (best_on, _, _, stop_on) = heuristic(&v, &stall);
    assert_eq!(stop_on, "wls stall");
    assert!(best_on.is_finite() && best_on <= best_off * 1.25 + 1e-9);
}

#[test]
fn stall_run_is_deterministic_and_checked() {
    let v = random_scp(60, 240);
    let a = heuristic(&v, &stall_on());
    let b = heuristic(&v, &stall_on());
    assert_eq!(a, b);
    assert!(a.0.is_finite());
}

#[test]
fn kernel_runs_with_all_methods_on_under_stall() {
    let v = random_scp(60, 240);
    // the shared budget lets wls spend everything: the kernel never runs
    let cfg = Cfg {
        work: 2e7,
        ..all_on()
    };
    assert_eq!(heuristic(&v, &cfg).3, "budget");
    // with the lever each method has its share and the kernel is the last to stop
    let cfg = Cfg {
        work: 2e7,
        ..stall_on()
    };
    let stop = heuristic(&v, &cfg).3;
    assert!(stop.starts_with("kernel"), "{stop}");
}

#[test]
fn shares_cap_a_method_at_an_equal_part_of_what_is_left() {
    let v = random_scp(60, 240);
    let cv = detect::detect(&v, false).unwrap();
    let mut r = Run::new(&cv, Work::new(3e6, None), 1);
    let mut sink = |_: &[f64], _: f64| true;
    methods(&mut r, &stall_on(), &mut sink);
    assert!(r.work.used <= r.work.budget);
    // the budget is restored after the shares
    assert_eq!(r.work.budget, 3_000_000);
    // each method ran under the cap `used + left / methods still to run`; lagr and wls stay
    // within a step of it (one move or one pricing may cross the cap before the stop test;
    // the kernel's sub-MIP is held by nodes and time, not by the work)
    let names: Vec<_> = r.shares.iter().map(|s| s.0).collect();
    assert_eq!(names, ["lagr", "wls", "kernel"]);
    let mut todo = 3;
    for &(name, before, cap, after) in &r.shares {
        assert_eq!(cap, before + (3_000_000 - before) / todo, "{name}");
        assert!(after >= before, "{name}");
        if name != "kernel" {
            assert!(after <= cap + 3_000_000 / 100, "{name}: {after} over {cap}");
        }
        todo -= 1;
    }
    // wls alone with the whole budget spends it all (no stall without the lever); under the
    // lever it is held to its share
    let wls = r.shares[1];
    assert!(wls.3 < 3_000_000, "{wls:?}");
}

#[test]
fn negative_cost_columns_no_partition_row_holds_are_fixed_at_one() {
    // column 3 is in a cover row only, column 4 in no row; both pay to be chosen
    let mut m = Mb::new();
    let a = m.bin(3.0);
    let b = m.bin(2.0);
    let c = m.bin(4.0);
    let d = m.bin(-5.0);
    let _e = m.bin(-1.0);
    m.row(&[(a, 1.0), (b, 1.0), (d, 1.0)], 1.0, INF);
    m.row(&[(b, 1.0), (c, 1.0)], 1.0, INF);
    let v = m.view();
    assert_eq!(
        detect::detect_with(&v, false, false).err(),
        Some("a free column has a negative cost")
    );
    let cv = detect::detect_with(&v, false, true).unwrap();
    assert_eq!(cv.fixed[3], Some(true));
    assert_eq!(cv.fixed[4], Some(true));
    assert_eq!(cv.free_cols, 3);
    assert!(State::new(&cv).x[3] && State::new(&cv).x[4]);
    // every submitted point (the sink checks every row) holds both, whatever the method
    for cfg in [on(), stall_on()] {
        let cfg = Cfg {
            negcost: true,
            ..cfg
        };
        let cv = detect::detect_with(&v, false, true).unwrap();
        let mut r = Run::new(&cv, Work::new(cfg.work, None), 1);
        let mut sink = |x: &[f64], obj: f64| {
            feasible(&v, x).unwrap();
            assert_eq!((x[3], x[4]), (1.0, 1.0));
            assert!((objective(&v, x) - obj).abs() < 1e-9);
            true
        };
        methods(&mut r, &cfg, &mut sink);
        // a: b alone covers rows 0 and 1 for 2, plus the forced -6
        assert_eq!(r.best_obj(), 2.0 - 6.0);
    }
    // a sub-MIP point that drops a forced column gets it back
    let st = State::from_point(&cv, &[0.0, 1.0, 0.0, 0.0, 0.0]);
    assert!(st.x[3] && st.x[4] && st.feasible());
}

#[test]
fn a_negative_cost_column_in_a_partition_or_packing_row_still_declines() {
    let mut m = Mb::new();
    let a = m.bin(3.0);
    let b = m.bin(-2.0);
    m.row(&[(a, 1.0), (b, 1.0)], 1.0, 1.0);
    let v = m.view();
    assert_eq!(
        gate::check_with(&v, false, true),
        Some("a free column with a negative cost lies in a partition or packing row")
    );
    assert_eq!(
        gate::check_with(&v, false, false),
        Some("a free column has a negative cost")
    );
    let mut m = Mb::new();
    let a = m.bin(3.0);
    let b = m.bin(-2.0);
    let c = m.bin(1.0);
    m.row(&[(a, 1.0), (c, 1.0)], 1.0, INF);
    m.row(&[(b, 1.0), (c, 1.0)], -INF, 1.0);
    assert_eq!(
        gate::check_with(&m.view(), false, true),
        Some("a free column with a negative cost lies in a partition or packing row")
    );
}
