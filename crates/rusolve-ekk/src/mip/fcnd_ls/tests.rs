//! Detection, flow-LP and slope-scaling tests on small fixed-charge models built as
//! `ModelView`s: a single-commodity fixed-charge network flow and a two-commodity network design
//! against enumeration of the designs, a facility location with multi-sourcing, a lot sizing
//! with setups, and models the detection must decline. Every point the heuristic submits is
//! checked against every row and bound of the model.

use super::detect::{self, NONE};
use super::flow::{FlowLp, Solve};
use super::{Cfg, REL_UNITS, Run, hard_budget, methods, skips_netdesign_heur, slope, work_cap};
use crate::mip::prod_ls::test_util::{Mb, gap};
use crate::mip::prod_ls::view::ModelView;

pub(super) const INF: f64 = f64::INFINITY;

/// Bounds, integrality and rows of `view` hold at `x` (absolute tolerance 1e-6).
pub(super) fn feasible(v: &ModelView, x: &[f64]) -> Result<(), String> {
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

pub(super) fn objective(v: &ModelView, x: &[f64]) -> f64 {
    (0..v.n).map(|j| v.cost[j] * x[j]).sum()
}

/// Runs the heuristic (slope scaling only) and checks every point it submits; returns the
/// best objective, the number of points submitted and the run's stop reason.
fn heuristic(v: &ModelView) -> (f64, usize, &'static str) {
    let fc = detect::detect(v).expect("admitted");
    let lp = FlowLp::new(v, &fc, 1e6);
    let mut r = Run::new(&fc, lp, 1);
    let mut points = 0;
    let mut best = INF;
    let mut sink = |x: &[f64], obj: f64| {
        feasible(v, x).unwrap();
        let o = objective(v, x);
        assert!((o - obj).abs() < 1e-6 * o.abs().max(1.0), "{o} {obj}");
        assert!(
            obj < best,
            "a submitted point must improve: {obj} after {best}"
        );
        best = obj;
        points += 1;
        true
    };
    let cfg = Cfg {
        on: true,
        work: 1e6,
        ..Cfg::default()
    };
    methods(&mut r, &cfg, &mut sink);
    assert!(r.slope_iters > 0);
    assert_eq!(r.best_obj(), best);
    (best, points, r.stop)
}

/// The optimum by enumeration of every design pattern: the flow LP with the closed designs at
/// zero and the true costs, plus the fixed costs of the open ones.
pub(super) fn optimum(v: &ModelView) -> f64 {
    let fc = detect::detect(v).expect("admitted");
    let nd = fc.designs.len();
    assert!(nd <= 16);
    let mut lp = FlowLp::new(v, &fc, 1e9);
    lp.restore_costs(&fc);
    let mut best = INF;
    for mask in 0u32..(1 << nd) {
        let mut fixed = 0.0;
        for (d, des) in fc.designs.iter().enumerate() {
            let open = mask >> d & 1 == 1;
            lp.set_level(des.col, if open { 1.0 } else { 0.0 });
            if open {
                fixed += des.cost;
            }
        }
        if lp.solve() == Solve::Optimal {
            best = best.min(lp.objective() + fixed);
        }
    }
    best
}

/// Arcs `(tail, head, unit cost, capacity, fixed cost)`.
pub(super) type Arc = (usize, usize, f64, f64, f64);

/// Multicommodity network design, arc form: `y_a` first (cost `f_a`), then `x_ka` (cost `c_a`)
/// per commodity; flow conservation `out - in = supply` per (commodity, node), capacity rows
/// `sum_k x_ka - u_a y_a <= 0`, and with `strong` the rows `x_ka - min(d_k, u_a) y_a <= 0`.
pub(super) fn mcnd(
    nodes: usize,
    arcs: &[Arc],
    coms: &[(usize, usize, f64)],
    strong: bool,
) -> ModelView {
    let mut b = Mb::new();
    let y: Vec<usize> = arcs.iter().map(|a| b.bin(a.4)).collect();
    let x: Vec<Vec<usize>> = coms
        .iter()
        .map(|_| arcs.iter().map(|a| b.col(a.2, 0.0, INF, false)).collect())
        .collect();
    for (k, &(o, d, q)) in coms.iter().enumerate() {
        for v in 0..nodes {
            let rhs = if v == o {
                q
            } else if v == d {
                -q
            } else {
                0.0
            };
            let mut e = vec![];
            for (a, arc) in arcs.iter().enumerate() {
                if arc.0 == v {
                    e.push((x[k][a], 1.0));
                }
                if arc.1 == v {
                    e.push((x[k][a], -1.0));
                }
            }
            if !e.is_empty() {
                b.row(&e, rhs, rhs);
            }
        }
    }
    for (a, arc) in arcs.iter().enumerate() {
        let mut e: Vec<_> = (0..coms.len()).map(|k| (x[k][a], 1.0)).collect();
        e.push((y[a], -arc.3));
        b.row(&e, -INF, 0.0);
        if strong {
            for (k, c) in coms.iter().enumerate() {
                b.row(&[(x[k][a], 1.0), (y[a], -c.2.min(arc.3))], -INF, 0.0);
            }
        }
    }
    b.view()
}

/// A 6-node single-commodity fixed-charge network flow: 20 units from node 0 to node 5, ten
/// arcs whose fixed costs make the cheapest-per-unit path not the cheapest overall.
pub(super) fn fcnf6() -> ModelView {
    let arcs: [Arc; 10] = [
        (0, 1, 1.0, 15.0, 40.0),
        (0, 2, 2.0, 25.0, 30.0),
        (1, 3, 1.0, 15.0, 35.0),
        (2, 3, 1.0, 20.0, 25.0),
        (2, 4, 3.0, 25.0, 10.0),
        (1, 4, 2.0, 10.0, 20.0),
        (3, 5, 1.0, 25.0, 30.0),
        (4, 5, 2.0, 25.0, 15.0),
        (1, 2, 1.0, 10.0, 5.0),
        (3, 4, 1.0, 10.0, 5.0),
    ];
    mcnd(6, &arcs, &[(0, 5, 20.0)], false)
}

#[test]
fn fcnf_is_admitted_and_slope_scaling_finds_the_optimum() {
    let v = fcnf6();
    let fc = detect::detect(&v).unwrap();
    assert_eq!(fc.designs.len(), 10);
    assert_eq!(fc.links.len(), 10);
    assert_eq!(fc.flows, 10);
    for d in &fc.designs {
        assert_eq!(d.links.len(), 1);
        assert_eq!(d.load.len(), 1);
        assert!(d.fixed.is_none());
    }
    let opt = optimum(&v);
    let (best, points, stop) = heuristic(&v);
    assert!(points >= 1);
    assert!(best >= opt - 1e-6, "{best} below the optimum {opt}");
    assert!(
        (best - opt).abs() < 1e-6,
        "slope scaling {best}, optimum {opt}, stop {stop}"
    );
}

/// Four nodes, six arcs, two commodities.
pub(super) fn mcnd4(strong: bool) -> ModelView {
    let arcs: [Arc; 6] = [
        (0, 1, 2.0, 12.0, 30.0),
        (0, 2, 3.0, 15.0, 20.0),
        (1, 2, 1.0, 8.0, 10.0),
        (1, 3, 2.0, 10.0, 35.0),
        (2, 3, 1.0, 14.0, 25.0),
        (2, 1, 1.0, 8.0, 10.0),
    ];
    mcnd(4, &arcs, &[(0, 3, 10.0), (1, 3, 6.0)], strong)
}

#[test]
fn mcnd_weak_and_strong_are_admitted_and_near_optimal() {
    for strong in [false, true] {
        let v = mcnd4(strong);
        let fc = detect::detect(&v).unwrap();
        assert_eq!(fc.designs.len(), 6);
        assert_eq!(fc.links.len(), if strong { 18 } else { 6 });
        for d in &fc.designs {
            // the load is the capacity row (two commodities), not a strong row
            assert_eq!(d.load.len(), 2);
            assert!(d.cap >= 8.0);
        }
        let opt = optimum(&v);
        let (best, _, stop) = heuristic(&v);
        assert!(best >= opt - 1e-6);
        assert!(
            best <= 1.10 * opt,
            "strong {strong}: slope scaling {best}, optimum {opt}, stop {stop}"
        );
    }
}

/// Capacitated facility location with multi-sourcing: `y_i` (cost `f_i`), `x_ij` in `[0, 1]`
/// (cost `c_ij`), `sum_i x_ij = 1`, `sum_j d_j x_ij - s_i y_i <= 0`, `x_ij - y_i <= 0`.
pub(super) fn cfl(f: &[f64], s: &[f64], d: &[f64], c: &[Vec<f64>]) -> ModelView {
    let (m, n) = (f.len(), d.len());
    let mut b = Mb::new();
    let y: Vec<usize> = f.iter().map(|&fi| b.bin(fi)).collect();
    let x: Vec<Vec<usize>> = (0..m)
        .map(|i| (0..n).map(|j| b.col(c[i][j], 0.0, 1.0, false)).collect())
        .collect();
    for j in 0..n {
        let e: Vec<_> = (0..m).map(|i| (x[i][j], 1.0)).collect();
        b.row(&e, 1.0, 1.0);
    }
    for i in 0..m {
        let mut e: Vec<_> = (0..n).map(|j| (x[i][j], d[j])).collect();
        e.push((y[i], -s[i]));
        b.row(&e, -INF, 0.0);
        for j in 0..n {
            b.row(&[(x[i][j], 1.0), (y[i], -1.0)], -INF, 0.0);
        }
    }
    b.view()
}

#[test]
fn facility_location_with_multi_sourcing() {
    let f = [100.0, 80.0, 120.0, 90.0];
    let s = [30.0, 25.0, 40.0, 20.0];
    let d = [8.0, 12.0, 6.0, 10.0, 9.0];
    let c: Vec<Vec<f64>> = (0..4)
        .map(|i| {
            (0..5)
                .map(|j| 10.0 + ((3 * i + 7 * j) % 11) as f64 * 4.0)
                .collect()
        })
        .collect();
    let v = cfl(&f, &s, &d, &c);
    let fc = detect::detect(&v).unwrap();
    assert_eq!(fc.designs.len(), 4);
    assert_eq!(fc.links.len(), 4 + 20);
    for (i, des) in fc.designs.iter().enumerate() {
        assert_eq!(des.links.len(), 6);
        assert_eq!(des.load.len(), 5);
        assert_eq!(des.cap, s[i]);
    }
    let opt = optimum(&v);
    let (best, _, stop) = heuristic(&v);
    assert!(best >= opt - 1e-6);
    assert!(best <= 1.10 * opt, "{best} vs {opt}, stop {stop}");
}

/// Lot sizing of `items` over `t` periods: `y_it` setup (cost `sc`), `x_it` production, `s_it`
/// stock (cost `h`); `s_i,t-1 + x_it - s_it = d_it`, `x_it - M_it y_it <= 0` with `M_it` the
/// demand left, and a capacity row per period over production only. With `setup_time`, the
/// capacity row also holds `st * y_it` (setup times).
pub(super) fn lotsizing(items: usize, t: usize, setup_time: bool) -> ModelView {
    let dem = |i: usize, p: usize| 5.0 + ((i * 7 + p * 3) % 6) as f64 * 3.0;
    let mut b = Mb::new();
    let mut y = vec![vec![0; t]; items];
    let mut x = vec![vec![0; t]; items];
    let mut s = vec![vec![0; t]; items];
    for i in 0..items {
        for p in 0..t {
            y[i][p] = b.bin(60.0 + 15.0 * i as f64);
            x[i][p] = b.col(0.0, 0.0, INF, false);
            s[i][p] = b.col(1.0 + i as f64, 0.0, INF, false);
        }
    }
    for i in 0..items {
        for p in 0..t {
            let mut e = vec![(x[i][p], 1.0), (s[i][p], -1.0)];
            if p > 0 {
                e.push((s[i][p - 1], 1.0));
            }
            b.row(&e, dem(i, p), dem(i, p));
            let big: f64 = (p..t).map(|q| dem(i, q)).sum();
            b.row(&[(x[i][p], 1.0), (y[i][p], -big)], -INF, 0.0);
        }
    }
    for p in 0..t {
        let mut e: Vec<_> = (0..items).map(|i| (x[i][p], 1.0)).collect();
        if setup_time {
            e.extend((0..items).map(|i| (y[i][p], 2.0)));
        }
        b.row(&e, -INF, 45.0);
    }
    b.view()
}

#[test]
fn lot_sizing_with_setups() {
    let v = lotsizing(2, 6, false);
    let fc = detect::detect(&v).unwrap();
    assert_eq!(fc.designs.len(), 12);
    assert_eq!(fc.other_rows, 12 + 6);
    let opt = optimum(&v);
    let (best, _, stop) = heuristic(&v);
    assert!(best >= opt - 1e-6);
    assert!(best <= 1.25 * opt, "{best} vs {opt}, stop {stop}");
    // setup times put the setups into the shared capacity row
    assert_eq!(
        detect::detect(&lotsizing(2, 6, true)).unwrap_err(),
        "a row holds two integer columns"
    );
}

#[test]
fn declines_other_kinds_of_model() {
    // generalised assignment: assignment rows over binaries
    let g = gap(
        &[vec![3.0, 4.0], vec![2.0, 5.0], vec![4.0, 1.0]],
        &[vec![2.0, 3.0], vec![3.0, 2.0], vec![2.0, 2.0]],
        &[5.0, 5.0],
    );
    assert_eq!(
        detect::detect(&g).unwrap_err(),
        "a row holds two integer columns"
    );
    // routing: arc binaries in degree rows, MTZ rows with continuous positions
    let n = 4;
    let mut b = Mb::new();
    let mut a = vec![vec![NONE; n]; n];
    for (i, row) in a.iter_mut().enumerate() {
        for (j, c) in row.iter_mut().enumerate() {
            if i != j {
                *c = b.bin((i + 2 * j) as f64);
            }
        }
    }
    let u: Vec<usize> = (0..n).map(|_| b.col(0.0, 1.0, 3.0, false)).collect();
    for i in 0..n {
        let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (a[i][j], 1.0)).collect();
        b.row(&out, 1.0, 1.0);
        let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (a[j][i], 1.0)).collect();
        b.row(&inn, 1.0, 1.0);
    }
    for i in 1..n {
        for j in 1..n {
            if i != j {
                b.row(&[(u[i], 1.0), (u[j], -1.0), (a[i][j], 4.0)], -INF, 3.0);
            }
        }
    }
    assert_eq!(
        detect::detect(&b.view()).unwrap_err(),
        "a row holds two integer columns"
    );
    // network design with a budget row over the designs
    let v = mcnd4(false);
    let mut b = Mb::new();
    for j in 0..v.n {
        b.col(v.cost[j], v.col_lower[j], v.col_upper[j], v.integer[j]);
    }
    for r in 0..v.m {
        let e: Vec<_> = (v.ars[r]..v.ars[r + 1])
            .map(|k| (v.ari[k], v.arv[k]))
            .collect();
        b.row(&e, v.rlo[r], v.rup[r]);
    }
    let ys: Vec<_> = (0..6).map(|a| (a, 1.0)).collect();
    b.row(&ys, -INF, 4.0);
    assert_eq!(
        detect::detect(&b.view()).unwrap_err(),
        "a row holds two integer columns"
    );
    // a pure LP, a general integer, a design in an equality row, a positive design coefficient
    let mut b = Mb::new();
    let x = b.col(1.0, 0.0, 10.0, false);
    b.row(&[(x, 1.0)], 1.0, INF);
    assert_eq!(detect::detect(&b.view()).unwrap_err(), "no integer columns");
    let k = b.col(1.0, 0.0, 3.0, true);
    b.row(&[(x, 1.0), (k, -5.0)], -INF, 0.0);
    assert_eq!(
        detect::detect(&b.view()).unwrap_err(),
        "an integer column is not binary"
    );
    let mut b = Mb::new();
    let x = b.col(1.0, 0.0, 10.0, false);
    let y = b.bin(3.0);
    b.row(&[(x, 1.0), (y, -5.0)], 0.0, 0.0);
    assert_eq!(
        detect::detect(&b.view()).unwrap_err(),
        "a design column is in an equality or two-sided row"
    );
    let mut b = Mb::new();
    let x = b.col(1.0, 0.0, 10.0, false);
    let y = b.bin(3.0);
    b.row(&[(x, 1.0), (y, 5.0)], -INF, 0.0);
    assert_eq!(
        detect::detect(&b.view()).unwrap_err(),
        "a linking row has a non-negative design coefficient"
    );
}

#[test]
fn mirror_form_and_fixed_designs() {
    // `u y - x >= 0` is the `<=` linking row negated; a design the domain fixes stays fixed
    let mut b = Mb::new();
    let y0 = b.bin(10.0);
    let y1 = b.bin(4.0);
    let x0 = b.col(1.0, 0.0, INF, false);
    let x1 = b.col(3.0, 0.0, INF, false);
    b.row(&[(x0, 1.0), (x1, 1.0)], 5.0, 5.0);
    b.row(&[(y0, 8.0), (x0, -1.0)], 0.0, INF);
    b.row(&[(x1, 1.0), (y1, -8.0)], -INF, 0.0);
    let mut v = b.view();
    let fc = detect::detect(&v).unwrap();
    assert_eq!(fc.links[0].ent, vec![(x0, 1.0)]);
    assert_eq!(fc.links[0].u, 8.0);
    // close y0 in the domain: all flow must take x1
    v.dom_upper[y0] = 0.0;
    let fc = detect::detect(&v).unwrap();
    assert_eq!(fc.designs[0].fixed, Some(false));
    let (best, _, _) = heuristic(&v);
    assert!((best - (4.0 + 15.0)).abs() < 1e-6, "{best}");
}

#[test]
fn presolved_linking_rows() {
    // `x0 + x1 = 5` with `x0 - 8 y0 <= 0`, after presolve substitutes `x0 = 5 - x1`:
    // `-x1 - 8 y0 <= -5`, a negative flow coefficient and a nonzero right-hand side
    let mut b = Mb::new();
    let y0 = b.bin(10.0);
    let y1 = b.bin(4.0);
    let x1 = b.col(2.0, 0.0, 5.0, false);
    b.row(&[(x1, -1.0), (y0, -8.0)], -INF, -5.0);
    b.row(&[(x1, 1.0), (y1, -8.0)], -INF, 0.0);
    let v = b.view();
    let fc = detect::detect(&v).unwrap();
    assert_eq!((fc.links[0].u, fc.links[0].b), (8.0, -5.0));
    assert_eq!(fc.designs[0].cap, 8.0);
    // the flow through y0 is `x0 = 5 - x1`
    assert_eq!(fc.load(0, &[0.0, 0.0, 1.0]), 4.0);
    assert!(fc.needs_open(0, &[0.0, 0.0, 1.0]));
    assert!(!fc.needs_open(0, &[0.0, 0.0, 5.0]));
    let opt = optimum(&v);
    let (best, _, _) = heuristic(&v);
    assert!((best - opt).abs() < 1e-6, "{best} vs {opt}");
}

/// Runs slope scaling on `v` with the work budget `budget`; returns the best objective, the
/// pattern count, the LPs, the simplex iterations and the stop reason.
fn run_with_budget(v: &ModelView, budget: f64) -> (f64, i64, i64, i64, &'static str) {
    let fc = detect::detect(v).expect("admitted");
    let lp = FlowLp::new(v, &fc, budget);
    let mut r = Run::new(&fc, lp, 1);
    let cfg = Cfg {
        on: true,
        work: budget,
        ..Cfg::default()
    };
    methods(&mut r, &cfg, &mut |_, _| true);
    (r.best_obj(), r.patterns, r.slope_iters, r.lp.iters, r.stop)
}

#[test]
fn work_cap_scales_with_the_limit_and_the_size() {
    // no finite limit, no cap
    assert_eq!(work_cap(f64::INFINITY, 1_000_000), f64::INFINITY);
    // above the floor: proportional to the time limit and inversely to the nonzeros
    let c = work_cap(60.0, 800_000);
    assert!((work_cap(120.0, 800_000) - 2.0 * c).abs() < 1e-6 * c);
    assert!((work_cap(60.0, 400_000) - 2.0 * c).abs() < 1e-6 * c);
    // the four largest models of the bench at 60 s: about 15 000 iterations
    assert!((14_000.0..20_000.0).contains(&c), "{c}");
    // a small model at 60 s keeps far more than the 10 000 iterations the bench's small
    // network design models use in all
    assert!(work_cap(60.0, 12_400) > 1e5);
    // an empty matrix does not divide by zero
    assert!(work_cap(1.0, 0).is_finite());
}

/// Regression: the cap read the time left at the call (`limit - t0`, wall clock), so the same
/// model and options could get a different budget from one run to the next. It reads the time
/// limit alone: no clock reading reaches it, and the budget is a function of the limit and the
/// size.
#[test]
fn work_cap_reads_the_limit_not_the_clock() {
    for &(limit, nnz) in &[(60.0, 815_479), (10.0, 400_100), (300.0, 137_028)] {
        let a = work_cap(limit, nnz);
        let b = work_cap(limit, nnz);
        assert_eq!(a.to_bits(), b.to_bits());
    }
    // a limit already passed still gets the floor; the clock share stops the run, not the cap
    assert_eq!(work_cap(-1.0, 10), work_cap(0.0, 10));
    assert!(work_cap(0.0, 10) > 0.0);
}

/// Regression: at short limits `WORK_SHARE` of the limit cut the whole runs the clock share let
/// finish on the models the heuristic improves most. The floor keeps the cap off a model whose
/// whole run is cheap, at any limit, and still caps the largest models at 60 s.
#[test]
fn work_cap_floor_keeps_cheap_whole_runs() {
    // capa_8000: 7 368 iterations on 400 100 nonzeros; capc_5000: 14 023 iterations, the
    // dearest whole run among the improved models but the largest network design ones
    for limit in [1.0, 10.0, 30.0, 60.0] {
        assert!(work_cap(limit, 400_100) >= 14_023.0, "{limit}");
        // canad c48: 28 854 iterations on 174 891 nonzeros
        assert!(work_cap(limit, 174_891) >= 28_854.0, "{limit}");
    }
    // canad c62 and r18.9 at 60 s: capped below their whole runs (96 000 and 71 600 iterations)
    assert!(work_cap(60.0, 815_479) < 20_000.0);
    assert!(work_cap(60.0, 189_315) < 71_600.0);
}

#[test]
fn a_cap_below_the_first_lp_stops_on_work() {
    let v = mcnd4(false);
    let (_, _, _, iters, stop) = run_with_budget(&v, 1.0);
    assert_eq!(stop, "work");
    assert!(iters <= 1, "{iters}");
}

#[test]
fn the_cap_decides_by_work_and_the_run_repeats() {
    // a budget that ends the run part-way: the stop is "work" and the result is the same twice
    let v = mcnd4(false);
    let (_, _, lps, full, stop) = run_with_budget(&v, 1e6);
    assert_ne!(stop, "work");
    assert!(full >= 2 && lps >= 1);
    let budget = (full / 2).max(1) as f64;
    let a = run_with_budget(&v, budget);
    let b = run_with_budget(&v, budget);
    assert_eq!(a.4, "work");
    assert_eq!(a, b, "same budget, same run");
    assert!(a.3 <= budget as i64);
    // and the full run repeats too
    assert_eq!(run_with_budget(&v, 1e6), run_with_budget(&v, 1e6));
}

/// Regression: when the budget ran out in the completion LP after the loop had stopped on its
/// own (a fixed point, a stall), the report still gave the loop's stop and hid the cut. The
/// stop now says the completion was cut.
#[test]
fn a_cut_completion_is_reported() {
    let models = [
        mcnd4(false),
        mcnd4(true),
        fcnf6(),
        cfl(
            &[30.0, 25.0, 40.0],
            &[20.0, 15.0, 25.0],
            &[8.0, 7.0, 9.0, 6.0],
            &[
                vec![2.0, 4.0, 5.0, 7.0],
                vec![5.0, 2.0, 3.0, 4.0],
                vec![6.0, 5.0, 2.0, 2.0],
            ],
        ),
    ];
    let mut cut = 0;
    for v in &models {
        let full = run_with_budget(v, 1e6);
        assert!(!full.4.starts_with("completion"), "{}", full.4);
        // the smallest budget with the whole loop: the completion gets nothing or part of it
        for b in 1..full.3 {
            let r = run_with_budget(v, b as f64);
            if r.2 == full.2 && r.3 < full.3 {
                assert_eq!(r.4, "completion cut by work", "budget {b}");
                cut += 1;
            }
        }
    }
    assert!(cut > 0, "no model had a completion the budget could cut");
}

/// Slope scaling on `v` with a budget of `units` first-LP works; returns the best objective,
/// the pattern count, the LPs, the iterations, the iterations of the first LP and the stop.
fn run_relative(v: &ModelView, units: f64) -> (f64, i64, i64, i64, i64, &'static str) {
    let fc = detect::detect(v).expect("admitted");
    let lp = FlowLp::new(v, &fc, 1e6);
    let mut r = Run::new(&fc, lp, 1);
    r.lp.set_relative(units);
    slope::run(&mut r, &mut |_, _| true);
    let first = r.lp.first_iters();
    (
        r.best_obj(),
        r.patterns,
        r.slope_iters,
        r.lp.iters,
        first,
        r.stop,
    )
}

/// The rule: the loop stops once its LPs have spent `units` times the first LP's iterations
/// (the nonzeros cancel), after the LP that crossed it; the completion of the best pattern is
/// not cut by that stop.
#[test]
fn relative_budget_stops_after_its_units_of_the_first_lp() {
    // the model with the most LPs of the small ones
    let models = [mcnd4(false), mcnd4(true), fcnf6()];
    let v = models
        .iter()
        .max_by_key(|v| run_relative(v, 1e9).2)
        .unwrap();
    let v = &v;
    let full = run_relative(v, 1e9);
    assert!(
        full.2 >= 2,
        "the model needs a run of several LPs: {full:?}"
    );
    // zero units, and one: the first LP is the unit, so one LP spends the whole budget
    let one = run_relative(v, 0.0);
    assert_eq!(one.5, "relative work");
    assert_eq!(one.2, 1, "{one:?}");
    let exact = run_relative(v, 1.0);
    assert_eq!((exact.2, exact.5), (1, "relative work"), "{exact:?}");
    // the same best as the unit run's: the completion ran
    assert!(exact.0 <= one.0 + 1e-9);
    // the budget in between: the loop stops at the first LP whose start is at or past
    // units * first-LP iterations, so the iterations used by the loop reach it
    let first = one.4.max(1);
    for units in [1.0, 2.0, 3.5] {
        let r = run_relative(v, units);
        if r.5 == "relative work" {
            assert!(r.2 >= 1 && r.2 <= full.2, "{r:?}");
            // the loop itself (all but the completion) has spent the units
            assert!(r.3 as f64 >= units * first as f64 - 1e-9, "{units}: {r:?}");
        }
        assert!(!r.5.starts_with("completion"), "{units}: {r:?}");
    }
    // a bigger budget never gives a worse best pattern
    let (a, b) = (run_relative(v, 1.0), run_relative(v, 1e9));
    assert!(b.0 <= a.0 + 1e-9, "{a:?} {b:?}");
}

/// Determinism: the budget counts iterations, so the same model, units and seed give the same
/// run, and it does not read the clock.
#[test]
fn relative_budget_repeats() {
    for v in [mcnd4(false), mcnd4(true), fcnf6()] {
        for units in [0.0, 1.0, 2.0, REL_UNITS] {
            assert_eq!(run_relative(&v, units), run_relative(&v, units));
        }
    }
}

/// With `mip_fcnd_ls_relbudget` on and a run shorter than `REL_UNITS` first LPs (every model
/// here), the run is the one of the default budget: same best, same LPs, same iterations.
#[test]
fn relative_budget_leaves_a_short_run_alone() {
    for v in [mcnd4(false), mcnd4(true), fcnf6()] {
        let go = |relbudget: bool| {
            let fc = detect::detect(&v).expect("admitted");
            let lp = FlowLp::new(&v, &fc, 1e6);
            let mut r = Run::new(&fc, lp, 1);
            let cfg = Cfg {
                on: true,
                work: 1e6,
                relbudget,
                ..Cfg::default()
            };
            methods(&mut r, &cfg, &mut |_, _| true);
            (r.best_obj(), r.patterns, r.slope_iters, r.lp.iters, r.stop)
        };
        assert_eq!(go(false), go(true));
    }
}

/// The relative budget stays inside the absolute one: a hard budget below the first LP still
/// stops on work.
#[test]
fn relative_budget_respects_the_absolute_cap() {
    let v = mcnd4(false);
    let fc = detect::detect(&v).expect("admitted");
    let lp = FlowLp::new(&v, &fc, 1.0);
    let mut r = Run::new(&fc, lp, 1);
    r.lp.set_relative(REL_UNITS);
    slope::run(&mut r, &mut |_, _| true);
    assert_eq!(r.stop, "work");
    assert!(r.lp.iters <= 1);
}

/// `mip_fcnd_ls_skip_nh` stands `mip_netdesign_heur` aside only when the heuristic ran and
/// admitted the model.
#[test]
fn skip_nh_only_after_an_admitted_run() {
    use crate::mip::HighsMipSolver;
    use crate::prelude::*;
    let lp = HighsLp::default();
    let mut options = HighsOptions::default();
    options.output_flag = false;
    let mut callback = HighsCallback::default();
    let solution = HighsSolution::default();
    let mut ms = HighsMipSolver::new(&mut callback, &options, &lp, &solution, false, 0);
    // defaults: off
    assert!(!skips_netdesign_heur(&ms));
    ms.options_mip_.mip_fcnd_ls = true;
    ms.options_mip_.mip_fcnd_ls_skip_nh = true;
    // the heuristic has not run
    assert!(!skips_netdesign_heur(&ms));
    // it ran and declined
    ms.stats_.fcndls_calls = 1;
    ms.stats_.fcndls_declined = "no design columns";
    assert!(!skips_netdesign_heur(&ms));
    // it ran and admitted, but no flow LP finished (budget or clock): no point, nh keeps it
    ms.stats_.fcndls_declined = "";
    ms.stats_.fcndls_designs = 5;
    assert!(!skips_netdesign_heur(&ms));
    // it ran, admitted and offered a point
    ms.stats_.fcndls_patterns = 1;
    assert!(skips_netdesign_heur(&ms));
    // each switch alone turns it off
    ms.options_mip_.mip_fcnd_ls_skip_nh = false;
    assert!(!skips_netdesign_heur(&ms));
    ms.options_mip_.mip_fcnd_ls_skip_nh = true;
    ms.options_mip_.mip_fcnd_ls = false;
    assert!(!skips_netdesign_heur(&ms));
}

/// `mip_fcnd_ls_relbudget` keeps `work_cap` as the hard cap: without it the large models ran
/// into the clock share, and the wall clock decided their result.
#[test]
fn relative_budget_keeps_the_work_cap() {
    let o = crate::lp_data::highs_options::HighsOptions::default();
    let off = Cfg::from_options(&o);
    let on = Cfg {
        relbudget: true,
        ..off
    };
    // a large model (canad c62 size) at 60 s, a small one, and no limit
    for (limit, nnz) in [(60.0, 800_000), (60.0, 2_000), (f64::INFINITY, 800_000)] {
        let (a, b) = (hard_budget(&off, limit, nnz), hard_budget(&on, limit, nnz));
        assert_eq!(a.to_bits(), b.to_bits(), "{limit} {nnz}");
        assert!(a <= work_cap(limit, nnz) && a <= off.work, "{a}");
    }
    let large = hard_budget(&on, 60.0, 800_000);
    assert!(large.is_finite() && large < off.work, "{large}");
}

/// The relative stop ends the loop, not the completion of the best pattern: after a stop on
/// "relative work" the completion LP still runs, within the absolute budget.
#[test]
fn relative_stop_leaves_the_completion() {
    let models = [mcnd4(false), mcnd4(true), fcnf6()];
    let v = models
        .iter()
        .max_by_key(|v| run_relative(v, 1e9).2)
        .unwrap();
    let fc = detect::detect(v).expect("admitted");
    let lp = FlowLp::new(v, &fc, 1e6);
    let mut r = Run::new(&fc, lp, 1);
    r.lp.set_relative(1.0);
    slope::run(&mut r, &mut |_, _| true);
    assert_eq!(r.stop, "relative work");
    assert_eq!(r.slope_iters, 1);
    // one loop LP and the completion
    assert_eq!(r.lp.solves, 2, "the completion did not run");
}

/// Slope scaling (then the completion) with `mip_fcnd_ls_cold` set as `cold`, every submitted
/// point checked; returns the best objective, the patterns, the LPs, the iterations and the stop.
fn run_cold(v: &ModelView, cold: bool) -> (f64, i64, i64, i64, &'static str) {
    let fc = detect::detect(v).expect("admitted");
    let lp = FlowLp::new(v, &fc, 1e6);
    let mut r = Run::new(&fc, lp, 1);
    let cfg = Cfg {
        on: true,
        work: 1e6,
        cold,
        ..Cfg::default()
    };
    let mut best = INF;
    methods(&mut r, &cfg, &mut |x: &[f64], obj: f64| {
        feasible(v, x).unwrap();
        assert!(obj < best);
        best = obj;
        true
    });
    assert_eq!(r.best_obj(), best);
    (best, r.patterns, r.slope_iters, r.lp.iters, r.stop)
}

/// `mip_fcnd_ls_cold`: a solve after a cost change starts from scratch. Re-solving the first
/// LP's costs costs exactly the first solve's iterations (the cold start repeats it), where the
/// warm re-solve of an unchanged LP costs none; a changed LP has the same optimal value either
/// way.
#[test]
fn cold_solves_start_from_scratch() {
    let v = mcnd4(false);
    let fc = detect::detect(&v).unwrap();
    let cols: Vec<usize> = (0..fc.n).filter(|&j| fc.design_of[j] == NONE).collect();
    let costs: Vec<f64> = cols.iter().map(|&j| 1.0 + (j % 3) as f64).collect();
    let mut objs = Vec::new();
    for cold in [false, true] {
        let mut lp = FlowLp::new(&v, &fc, 1e6);
        lp.set_cold(cold);
        assert_eq!(lp.solve(), Solve::Optimal);
        let first = lp.iters;
        assert!(first > 0);
        assert_eq!(lp.solve(), Solve::Optimal);
        let again = lp.iters - first;
        if cold {
            assert_eq!(again, first, "a cold re-solve repeats the first solve");
        } else {
            assert_eq!(again, 0, "a warm re-solve of the same LP is free");
        }
        lp.set_costs(&cols, &costs);
        assert_eq!(lp.solve(), Solve::Optimal);
        objs.push(lp.objective());
    }
    assert!(
        (objs[0] - objs[1]).abs() < 1e-7 * objs[0].abs().max(1.0),
        "{objs:?}"
    );
}

/// With cold solves the heuristic still submits only feasible, improving points, finds the
/// optimum of the single-commodity flow, stays near it on the network design, and repeats
/// itself (the cold start is deterministic: no clock, no random draw).
#[test]
fn cold_runs_are_feasible_near_optimal_and_repeat() {
    let v = fcnf6();
    let opt = optimum(&v);
    let (best, ..) = run_cold(&v, true);
    assert!((best - opt).abs() < 1e-6, "cold {best}, optimum {opt}");
    for v in [mcnd4(false), mcnd4(true), fcnf6()] {
        let opt = optimum(&v);
        let a = run_cold(&v, true);
        assert!(
            a.0 >= opt - 1e-6 && a.0 <= 1.10 * opt,
            "{a:?} optimum {opt}"
        );
        assert!(a.2 >= 1 && a.3 > 0);
        assert_eq!(a, run_cold(&v, true), "same model, same cold run");
    }
}

/// The lever off leaves the run as it was: `Cfg::default()` has `cold` off, and a run with it
/// off is the run of `heuristic` (the warm re-solves).
#[test]
fn cold_off_is_the_warm_run() {
    assert!(!Cfg::default().cold);
    for v in [mcnd4(false), mcnd4(true), fcnf6()] {
        let a = run_cold(&v, false);
        let (best, ..) = heuristic(&v);
        assert_eq!(a.0, best);
        assert_eq!(a, run_with_budget(&v, 1e6));
    }
}

/// `mip_fcnd_ls_cold` reaches the run: `Cfg::from_options` reads it (on by default), and
/// `methods` hands it to the flow LP, whose re-solve of an unchanged LP then repeats the first
/// solve's iterations instead of costing none.
#[test]
fn cold_option_reaches_the_flow_lp() {
    let mut o = crate::lp_data::highs_options::HighsOptions::default();
    assert!(Cfg::from_options(&o).cold);
    o.mip_fcnd_ls_cold = false;
    assert!(!Cfg::from_options(&o).cold);
    o.mip_fcnd_ls_cold = true;
    let cfg = Cfg::from_options(&o);
    assert!(cfg.cold);
    let v = mcnd4(false);
    let fc = detect::detect(&v).unwrap();
    for (cold, cfg) in [(false, Cfg { cold: false, ..cfg }), (true, cfg)] {
        let mut r = Run::new(&fc, FlowLp::new(&v, &fc, 1e6), 1);
        methods(&mut r, &cfg, &mut |_: &[f64], _: f64| true);
        let before = r.lp.iters;
        assert_eq!(r.lp.solve(), Solve::Optimal);
        let again = r.lp.iters - before;
        assert_eq!(
            again > 0,
            cold,
            "cold {cold}: re-solve took {again} iterations"
        );
    }
}
