//! Tests of `formulations.rs`: lifted Miller-Tucker-Zemlin rows, single-commodity flow (both
//! flow directions) and the three-index vehicle form on small `ModelView`s: detection, search,
//! a point every row accepts (flows and per-vehicle loads completed by the test, as the LP
//! completion does at submission), near-misses the readings must decline, and models of other
//! kinds, declined without being read.

use super::detect::{self, NONE, Routing};
use super::formulations;
use super::point;
use super::sisr::{Search, Sol};
use crate::mip::prod_ls::test_util::{Mb, gap};
use crate::mip::prod_ls::view::ModelView;

struct Lcg(u64);

impl Lcg {
    fn next(&mut self, m: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) % m
    }
}

/// Rounded Euclidean distances between `n` random integer points in `[0, side)^2`.
fn dist(n: usize, side: u64, seed: u64) -> Vec<Vec<f64>> {
    let mut g = Lcg(seed);
    let p: Vec<(f64, f64)> = (0..n)
        .map(|_| (g.next(side) as f64, g.next(side) as f64))
        .collect();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let (dx, dy) = (p[i].0 - p[j].0, p[i].1 - p[j].1);
                    (dx * dx + dy * dy).sqrt().round()
                })
                .collect()
        })
        .collect()
}

fn demands(n: usize, seed: u64) -> Vec<f64> {
    let mut g = Lcg(seed);
    (0..n)
        .map(|i| if i == 0 { 0.0 } else { 1.0 + g.next(4) as f64 })
        .collect()
}

fn base(v: &ModelView) -> Vec<f64> {
    (0..v.n)
        .map(|j| 0.0f64.clamp(v.dom_lower[j], v.dom_upper[j].max(v.dom_lower[j])))
        .collect()
}

/// Asserts that `x` satisfies every bound, integrality and row of `v`; returns its objective.
fn check_point(v: &ModelView, x: &[f64]) -> f64 {
    assert_eq!(x.len(), v.n);
    for j in 0..v.n {
        assert!(
            x[j] >= v.col_lower[j] - 1e-9 && x[j] <= v.col_upper[j] + 1e-9,
            "column {j} = {} outside [{}, {}]",
            x[j],
            v.col_lower[j],
            v.col_upper[j]
        );
        if v.integer[j] {
            assert!((x[j] - x[j].round()).abs() < 1e-9, "column {j} = {}", x[j]);
        }
    }
    for r in 0..v.m {
        let act: f64 = (v.ars[r]..v.ars[r + 1])
            .map(|k| v.arv[k] * x[v.ari[k]])
            .sum();
        assert!(
            act >= v.rlo[r] - 1e-6 && act <= v.rup[r] + 1e-6,
            "row {r}: {act} outside [{}, {}]",
            v.rlo[r],
            v.rup[r]
        );
    }
    (0..v.n).map(|j| v.cost[j] * x[j]).sum()
}

fn search(g: &Routing, seed: u32, budget: u64) -> (Sol, f64) {
    let mut s = Search::new(g, seed, budget);
    let start = s.construct();
    let best = s.run(start, &mut |_| {});
    assert!(s.complete(&best), "{best:?}");
    let d = s.distance(&best);
    (best, d)
}

fn assert_partition(g: &Routing, sol: &Sol) {
    let mut seen = vec![0; g.nn];
    for r in &sol.routes {
        for &c in r {
            seen[c] += 1;
        }
    }
    assert_eq!(seen[0], 0);
    assert!(seen[1..].iter().all(|&k| k == 1), "{sol:?}");
}

fn brute_tsp(c: &[Vec<f64>]) -> f64 {
    fn go(c: &[Vec<f64>], path: &mut Vec<usize>, used: &mut [bool], len: f64, best: &mut f64) {
        let n = c.len();
        let last = *path.last().unwrap();
        if path.len() == n {
            *best = best.min(len + c[last][0]);
            return;
        }
        for v in 1..n {
            if !used[v] && len + c[last][v] < *best {
                used[v] = true;
                path.push(v);
                go(c, path, used, len + c[last][v], best);
                path.pop();
                used[v] = false;
            }
        }
    }
    let mut best = f64::INFINITY;
    let mut used = vec![false; c.len()];
    go(c, &mut vec![0], &mut used, 0.0, &mut best);
    best
}

/// Appends a row to a view.
fn push_row(v: &mut ModelView, e: &[(usize, f64)], lo: f64, up: f64) {
    for &(j, a) in e {
        v.ari.push(j);
        v.arv.push(a);
    }
    v.ars.push(v.ari.len());
    v.rlo.push(lo);
    v.rup.push(up);
    v.m += 1;
}

/// Removes the entries of row `r` over the columns `drop` accepts.
fn drop_entries(v: &mut ModelView, r: usize, drop: impl Fn(usize) -> bool) {
    let (s, e) = (v.ars[r], v.ars[r + 1]);
    let keep: Vec<usize> = (s..e).filter(|&k| !drop(v.ari[k])).collect();
    let gone = (e - s) - keep.len();
    let (ari, arv): (Vec<usize>, Vec<f64>) = keep.iter().map(|&k| (v.ari[k], v.arv[k])).unzip();
    v.ari.splice(s..e, ari);
    v.arv.splice(s..e, arv);
    for x in &mut v.ars[r + 1..] {
        *x -= gone;
    }
}

/// Arc columns `x[i][j]` with costs `c`; out-rows and in-rows `= 1` for customers and
/// `<= k` for the depot.
fn arcs(b: &mut Mb, c: &[Vec<f64>], k: f64) -> Vec<Vec<usize>> {
    let n = c.len();
    let x: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { NONE } else { b.bin(c[i][j]) })
                .collect()
        })
        .collect();
    for i in 0..n {
        let (lo, up) = if i == 0 {
            (f64::NEG_INFINITY, k)
        } else {
            (1.0, 1.0)
        };
        let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[i][j], 1.0)).collect();
        b.row(&out, lo, up);
        let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[j][i], 1.0)).collect();
        b.row(&inn, lo, up);
    }
    x
}

// ---------------------------------------------------------------- lifted MTZ

/// CVRP with lifted load rows `u_i - u_j + Q x_ij + (Q - q_i - q_j + extra) x_ji <= Q - q_j`.
fn cvrp_lifted(customers: usize, k: usize, extra: f64) -> (ModelView, Vec<f64>, f64) {
    let n = customers + 1;
    let c = dist(n, 50, 17);
    let demand = demands(n, 5);
    let cap = 10.0;
    let mut b = Mb::new();
    let x = arcs(&mut b, &c, k as f64);
    let u: Vec<usize> = (0..n)
        .map(|i| {
            if i == 0 {
                NONE
            } else {
                b.col(0.0, demand[i], cap, false)
            }
        })
        .collect();
    for i in 1..n {
        for j in 1..n {
            if i != j {
                b.row(
                    &[
                        (u[i], 1.0),
                        (u[j], -1.0),
                        (x[i][j], cap),
                        (x[j][i], cap - demand[i] - demand[j] + extra),
                    ],
                    f64::NEG_INFINITY,
                    cap - demand[j],
                );
            }
        }
    }
    (b.view(), demand, cap)
}

#[test]
fn lifted_cvrp_is_detected_and_its_point_satisfies_the_lifted_rows() {
    let (v, demand, cap) = cvrp_lifted(10, 5, 0.0);
    assert!(detect::detect_two_index(&v).is_err(), "plain rules decline");
    let g = detect::detect(&v).expect("lifted CVRP");
    assert_eq!((g.nn, g.kmin, g.kmax), (11, 1, 5));
    let (best, d) = search(&g, 3, 3_000_000);
    assert_partition(&g, &best);
    for r in &best.routes {
        let load: f64 = r.iter().map(|&c| demand[c]).sum();
        assert!(load <= cap + 1e-9, "{r:?} carries {load}");
    }
    let x = point(&g, &base(&v), &best).unwrap();
    assert!((check_point(&v, &x) - d).abs() < 1e-9);
}

#[test]
fn lifted_tsp_reaches_the_optimum() {
    let c = dist(8, 100, 3);
    let n = 8usize;
    let mut b = Mb::new();
    let x = arcs(&mut b, &c, 1.0);
    // the depot rows of a tour are `= 1`
    let mut v = {
        let u: Vec<usize> = (0..n)
            .map(|i| {
                if i == 0 {
                    NONE
                } else {
                    b.col(0.0, 1.0, (n - 1) as f64, false)
                }
            })
            .collect();
        let nf = n as f64;
        for i in 1..n {
            for j in 1..n {
                if i != j {
                    b.row(
                        &[
                            (u[i], 1.0),
                            (u[j], -1.0),
                            (x[i][j], nf - 1.0),
                            (x[j][i], nf - 3.0),
                        ],
                        f64::NEG_INFINITY,
                        nf - 2.0,
                    );
                }
            }
        }
        b.view()
    };
    v.rlo[0] = 1.0;
    v.rlo[1] = 1.0;
    let g = detect::detect(&v).expect("lifted TSP");
    assert_eq!((g.kmin, g.kmax), (1, 1));
    let (best, d) = search(&g, 1, 2_000_000);
    assert!((d - brute_tsp(&c)).abs() < 1e-9, "{d} vs {}", brute_tsp(&c));
    let xp = point(&g, &base(&v), &best).unwrap();
    assert!((check_point(&v, &xp) - d).abs() < 1e-9);
}

#[test]
fn a_lifting_term_the_opposite_arc_does_not_imply_is_declined() {
    // one unit too much: the earliest values would break the row for the opposite arc
    let (v, _, _) = cvrp_lifted(8, 4, 1.0);
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("a lifting term is not implied by the opposite arc")
    );
}

#[test]
fn a_row_with_two_equal_arc_weights_is_declined() {
    let (mut v, _, _) = cvrp_lifted(6, 3, 0.0);
    // x_ij and x_ji weigh the same in the first lifted row
    let r = (0..v.m).find(|&r| v.ars[r + 1] - v.ars[r] == 4).unwrap();
    let (s, _) = (v.ars[r], v.ars[r + 1]);
    v.arv[s + 3] = v.arv[s + 2];
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("an arc lies in a row that is neither degree, resource nor arcs-only")
    );
}

#[test]
fn a_lifting_term_the_resource_bounds_break_is_declined() {
    // Raising the lower bound of `u_1` makes its earliest value after a customer `j` with a
    // small demand exceed `u_j + q_1`, which the lifting term of `x_j1` forbids: the term
    // holds for the opposite arc's relation but not for the bound.
    let (mut v, demand, cap) = cvrp_lifted(8, 4, 0.0);
    let u1 = (0..v.n)
        .find(|&j| !v.integer[j] && v.col_lower[j] == demand[1])
        .unwrap();
    let lo = cap - 1.0;
    assert!(demand[1..].iter().any(|&q| q + demand[1] < lo));
    v.col_lower[u1] = lo;
    v.dom_lower[u1] = lo;
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("a lifting term is not implied by the opposite arc")
    );
}

// ---------------------------------------------------------------- single-commodity flow

struct Flow {
    view: ModelView,
    x: Vec<Vec<usize>>,
    f: Vec<Vec<usize>>,
    demand: Vec<f64>,
    cap: f64,
    decreasing: bool,
}

/// CVRP with a flow per arc. `decreasing`: `f_ij` is the load still to deliver, conservation
/// `in - out = q_j`, flows into the depot absent, `f_ij <= (Q - q_i) x_ij` (`Q x_ij` unless
/// `sharp`). Otherwise `f_ij` is the load delivered so far, `out - in = q_j`, flows out of the
/// depot absent, `f_ij <= (Q - q_j) x_ij`. `lower` adds `f_ij >= q_j x_ij` (decreasing only).
fn cvrp_flow(customers: usize, k: usize, decreasing: bool, sharp: bool, lower: bool) -> Flow {
    let n = customers + 1;
    let c = dist(n, 50, 17);
    let demand = demands(n, 5);
    let cap = 10.0;
    let mut b = Mb::new();
    let x = arcs(&mut b, &c, k as f64);
    let has = |i: usize, j: usize| i != j && if decreasing { j != 0 } else { i != 0 };
    let mut f = vec![vec![NONE; n]; n];
    for i in 0..n {
        for j in 0..n {
            if has(i, j) {
                f[i][j] = b.col(0.0, 0.0, cap, false);
            }
        }
    }
    for j in 1..n {
        let (inn, out): (Vec<_>, Vec<_>) = (
            (0..n)
                .filter(|&i| has(i, j))
                .map(|i| (f[i][j], 1.0))
                .collect(),
            (0..n)
                .filter(|&k| has(j, k))
                .map(|k| (f[j][k], -1.0))
                .collect(),
        );
        let mut e = inn;
        e.extend(out);
        if !decreasing {
            e.iter_mut().for_each(|t| t.1 = -t.1);
        }
        b.row(&e, demand[j], demand[j]);
    }
    for i in 0..n {
        for j in 0..n {
            if !has(i, j) {
                continue;
            }
            let bound = match (decreasing, sharp) {
                (true, true) => cap - demand[i],
                (true, false) => cap,
                (false, _) => cap - demand[j],
            };
            b.row(&[(f[i][j], 1.0), (x[i][j], -bound)], f64::NEG_INFINITY, 0.0);
            if lower && decreasing && j > 0 {
                b.row(
                    &[(f[i][j], -1.0), (x[i][j], demand[j])],
                    f64::NEG_INFINITY,
                    0.0,
                );
            }
        }
    }
    Flow {
        view: b.view(),
        x,
        f,
        demand,
        cap,
        decreasing,
    }
}

/// Sets the flow columns of a point from its arcs, as the LP completion would.
fn complete_flows(m: &Flow, x: &mut [f64]) {
    let n = m.demand.len();
    let used = |i: usize, j: usize| x[m.x[i][j]] > 0.5;
    let succ: Vec<usize> = (0..n)
        .map(|i| (0..n).find(|&j| j != i && used(i, j)).unwrap_or(NONE))
        .collect();
    let mut flows = Vec::new();
    for i in 0..n {
        for j in 0..n {
            if i != j && used(i, j) && m.f[i][j] != NONE {
                // decreasing: demand from j to the end of its route; else from the start to i
                let (mut s, mut cur) = (0.0, if m.decreasing { j } else { i });
                if m.decreasing {
                    while cur != 0 {
                        s += m.demand[cur];
                        cur = succ[cur];
                    }
                } else {
                    // walk back from i through the arcs into it
                    while cur != 0 {
                        s += m.demand[cur];
                        cur = (0..n).find(|&p| p != cur && used(p, cur)).unwrap();
                    }
                }
                flows.push((m.f[i][j], s));
            }
        }
    }
    for (c, s) in flows {
        x[c] = s;
    }
}

fn flow_case(m: &Flow) {
    assert!(
        detect::detect_two_index(&m.view).is_err(),
        "plain rules decline"
    );
    let g = detect::detect(&m.view).expect("single-commodity flow CVRP");
    assert_eq!(g.nn, m.demand.len());
    assert!(g.rvar.iter().all(|&c| c == NONE), "load is virtual");
    let (best, d) = search(&g, 3, 3_000_000);
    assert_partition(&g, &best);
    for r in &best.routes {
        let load: f64 = r.iter().map(|&c| m.demand[c]).sum();
        assert!(load <= m.cap + 1e-9, "{r:?} carries {load}");
    }
    let mut x = point(&g, &base(&m.view), &best).unwrap();
    complete_flows(m, &mut x);
    assert!((check_point(&m.view, &x) - d).abs() < 1e-9);
}

#[test]
fn flow_cvrp_with_decreasing_flows() {
    flow_case(&cvrp_flow(10, 5, true, false, false));
}

#[test]
fn flow_cvrp_with_sharp_bounds_and_lower_links() {
    flow_case(&cvrp_flow(10, 5, true, true, true));
}

#[test]
fn flow_cvrp_with_increasing_flows() {
    flow_case(&cvrp_flow(10, 5, false, false, false));
}

#[test]
fn a_flow_bound_that_is_not_the_capacity_is_declined() {
    let m = cvrp_flow(8, 4, true, true, false);
    let mut v = m.view;
    // the link of an arc between customers now has a coefficient from nowhere
    let r = (0..v.m)
        .find(|&r| {
            v.ars[r + 1] - v.ars[r] == 2
                && v.arv[v.ars[r] + 1] < -1.0
                && v.arv[v.ars[r] + 1] > -10.0
        })
        .expect("a sharp link");
    let k = v.ars[r] + 1;
    v.arv[k] -= 0.5;
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("a flow bound is neither Q nor Q - q_i")
    );
}

#[test]
fn a_flow_without_its_bound_row_is_declined() {
    let m = cvrp_flow(8, 4, true, false, false);
    let mut v = m.view;
    // make the first link row an unrelated row
    let r = (0..v.m)
        .find(|&r| v.ars[r + 1] - v.ars[r] == 2 && v.rup[r] == 0.0)
        .unwrap();
    v.rup[r] = 3.0;
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("a flow column has no upper link")
    );
}

#[test]
fn a_flow_lower_bound_above_the_demand_is_declined() {
    let m = cvrp_flow(8, 4, true, true, true);
    let mut v = m.view;
    // `f_12 >= (q_2 + 1) x_12`: a route that ends at customer 2 carries only `q_2` on it
    let (f, x) = (m.f[1][2], m.x[1][2]);
    let r = (0..v.m)
        .find(|&r| v.ars[r + 1] - v.ars[r] == 2 && v.ari[v.ars[r]] == f && v.arv[v.ars[r]] < 0.0)
        .unwrap();
    assert_eq!(v.ari[v.ars[r] + 1], x);
    v.arv[v.ars[r] + 1] += 1.0;
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("a flow lower bound exceeds the demand it carries")
    );
}

#[test]
fn a_flow_bound_out_of_the_depot_below_the_capacity_is_declined() {
    let m = cvrp_flow(8, 4, true, false, false);
    let mut v = m.view;
    // `f_01 <= (Q - 1) x_01`: every route that starts at customer 1 carries at most `Q - 1`
    let f = m.f[0][1];
    let r = (0..v.m)
        .find(|&r| v.ars[r + 1] - v.ars[r] == 2 && v.ari[v.ars[r]] == f && v.arv[v.ars[r]] > 0.0)
        .unwrap();
    v.arv[v.ars[r] + 1] += 1.0;
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("a flow bound out of the depot is below Q")
    );
}

// ---------------------------------------------------------------- three-index vehicle form

#[derive(Clone, Copy)]
struct Opt3 {
    /// Visit rows over the arcs entering a customer instead of leaving it.
    in_visit: bool,
    /// Depot conservation rows and `<= 1` out-rows per vehicle.
    depot: bool,
    /// Per-vehicle load rows over resource columns.
    mtz: bool,
    /// Demands weigh the arcs entering a customer.
    head_cap: bool,
}

struct Three {
    view: ModelView,
    /// `x[k][i][j]`.
    x: Vec<Vec<Vec<usize>>>,
    u: Vec<Vec<usize>>,
    demand: Vec<f64>,
    cap: f64,
}

fn three(customers: usize, kveh: usize, o: Opt3) -> Three {
    let n = customers + 1;
    let c = dist(n, 50, 29);
    let demand = demands(n, 8);
    let cap = 10.0;
    let mut b = Mb::new();
    let x: Vec<Vec<Vec<usize>>> = (0..kveh)
        .map(|_| {
            (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| if i == j { NONE } else { b.bin(c[i][j]) })
                        .collect()
                })
                .collect()
        })
        .collect();
    for i in 1..n {
        let e: Vec<(usize, f64)> = (0..kveh)
            .flat_map(|k| (0..n).filter(move |&j| j != i).map(move |j| (k, j)))
            .map(|(k, j)| (if o.in_visit { x[k][j][i] } else { x[k][i][j] }, 1.0))
            .collect();
        b.row(&e, 1.0, 1.0);
    }
    for k in 0..kveh {
        for j in (if o.depot { 0 } else { 1 })..n {
            let mut e: Vec<(usize, f64)> = (0..n)
                .filter(|&i| i != j)
                .map(|i| (x[k][i][j], 1.0))
                .collect();
            e.extend((0..n).filter(|&i| i != j).map(|i| (x[k][j][i], -1.0)));
            b.row(&e, 0.0, 0.0);
        }
        if o.depot {
            let e: Vec<(usize, f64)> = (1..n).map(|j| (x[k][0][j], 1.0)).collect();
            b.row(&e, f64::NEG_INFINITY, 1.0);
        }
        let mut e = Vec::new();
        for i in 1..n {
            for j in 0..n {
                if i != j {
                    let (tail, head) = (i, j);
                    let _ = head;
                    if !o.head_cap {
                        e.push((x[k][tail][j], demand[tail]));
                    }
                }
            }
        }
        if o.head_cap {
            for j in 1..n {
                for i in 0..n {
                    if i != j {
                        e.push((x[k][i][j], demand[j]));
                    }
                }
            }
        }
        b.row(&e, f64::NEG_INFINITY, cap);
    }
    let mut u = vec![vec![NONE; n]; kveh];
    if o.mtz {
        for (k, uk) in u.iter_mut().enumerate() {
            for (i, ui) in uk.iter_mut().enumerate().skip(1) {
                *ui = b.col(0.0, demand[i], cap, false);
                let _ = k;
            }
            for i in 1..n {
                for j in 1..n {
                    if i != j {
                        b.row(
                            &[(uk[i], 1.0), (uk[j], -1.0), (x[k][i][j], cap)],
                            f64::NEG_INFINITY,
                            cap - demand[j],
                        );
                    }
                }
            }
        }
    }
    Three {
        view: b.view(),
        x,
        u,
        demand,
        cap,
    }
}

/// Sets the per-vehicle load columns from the arcs (earliest values).
fn complete_loads(m: &Three, x: &mut [f64]) {
    let n = m.demand.len();
    for (k, uk) in m.u.iter().enumerate() {
        for i in 1..n {
            if uk[i] != NONE {
                x[uk[i]] = m.demand[i];
            }
        }
        for _ in 0..n {
            for i in 1..n {
                for j in 1..n {
                    if i != j && x[m.x[k][i][j]] > 0.5 && uk[i] != NONE {
                        x[uk[j]] = x[uk[j]].max(x[uk[i]] + m.demand[j]);
                    }
                }
            }
        }
    }
}

fn three_case(o: Opt3) {
    let m = three(8, 4, o);
    assert!(
        detect::detect_two_index(&m.view).is_err(),
        "plain rules decline"
    );
    let g = detect::detect(&m.view).expect("three-index CVRP");
    assert_eq!(g.nn, 9);
    assert_eq!(g.vcol.iter().filter(|v| !v.is_empty()).count(), 9 * 8);
    assert!(g.kmax <= 4);
    let (best, d) = search(&g, 5, 3_000_000);
    assert_partition(&g, &best);
    for r in &best.routes {
        let load: f64 = r.iter().map(|&c| m.demand[c]).sum();
        assert!(load <= m.cap + 1e-9, "{r:?} carries {load}");
    }
    let mut x = point(&g, &base(&m.view), &best).unwrap();
    complete_loads(&m, &mut x);
    // each used vehicle carries exactly one route: the reading is of the model's own columns
    assert!((check_point(&m.view, &x) - d).abs() < 1e-9);
}

#[test]
fn three_index_with_tail_demands_and_no_depot_rows() {
    three_case(Opt3 {
        in_visit: false,
        depot: false,
        mtz: false,
        head_cap: false,
    });
}

#[test]
fn three_index_with_depot_rows_and_entering_visit_rows() {
    three_case(Opt3 {
        in_visit: true,
        depot: true,
        mtz: false,
        head_cap: false,
    });
}

#[test]
fn three_index_with_head_demands_and_per_vehicle_load_rows() {
    three_case(Opt3 {
        in_visit: false,
        depot: true,
        mtz: true,
        head_cap: true,
    });
}

const PLAIN3: Opt3 = Opt3 {
    in_visit: false,
    depot: true,
    mtz: false,
    head_cap: false,
};

#[test]
fn three_index_vehicles_with_different_capacities_are_declined() {
    let mut m = three(7, 3, PLAIN3);
    let last = (0..m.view.m)
        .rev()
        .find(|&r| m.view.rup[r] == m.cap && m.view.rlo[r] < -1e300)
        .unwrap();
    m.view.rup[last] = m.cap + 2.0;
    assert_eq!(
        formulations::detect_other(&m.view).err(),
        Some("vehicles differ in capacity")
    );
}

#[test]
fn three_index_vehicles_with_different_costs_are_declined() {
    let mut m = three(7, 3, PLAIN3);
    let c = m.x[1][2][3];
    m.view.cost[c] += 1.0;
    assert_eq!(
        formulations::detect_other(&m.view).err(),
        Some("arc costs differ between vehicles")
    );
}

#[test]
fn three_index_with_an_unrecognised_row_is_declined() {
    let mut m = three(7, 3, PLAIN3);
    let (a, b) = (m.x[0][1][2], m.x[0][2][3]);
    push_row(&mut m.view, &[(a, 3.0), (b, 5.0)], f64::NEG_INFINITY, 6.0);
    assert_eq!(
        formulations::detect_other(&m.view).err(),
        Some("two knapsack rows for one vehicle")
    );
}

/// The depot row (`sum_j x_0jk <= 1`) of vehicle `k`.
fn depot_row(m: &Three, k: usize) -> usize {
    let c = m.x[k][0][1];
    (0..m.view.m)
        .find(|&r| {
            let (s, e) = (m.view.ars[r], m.view.ars[r + 1]);
            m.view.rup[r] == 1.0
                && m.view.rlo[r] < -1e300
                && (s..e).all(|t| m.view.arv[t] == 1.0)
                && m.view.ari[s..e].contains(&c)
        })
        .unwrap()
}

#[test]
fn three_index_routes_go_on_the_vehicles_the_depot_rows_force_out() {
    // vehicle 2 of 3 must leave the depot; a solution with fewer than three routes must put
    // one of them on it, not on the first free vehicles
    let mut m = three(7, 3, PLAIN3);
    let r = depot_row(&m, 2);
    m.view.rlo[r] = 1.0;
    let g = detect::detect(&m.view).expect("three-index CVRP");
    assert_eq!((g.kmin, g.kmax), (1, 3));
    let (best, d) = search(&g, 5, 3_000_000);
    let used = best.routes.iter().filter(|r| !r.is_empty()).count();
    assert!(used < 3, "the case needs a free vehicle: {best:?}");
    let x = point(&g, &base(&m.view), &best).unwrap();
    let out2: f64 = (1..m.demand.len()).map(|j| x[m.x[2][0][j]]).sum();
    assert_eq!(out2, 1.0);
    assert!((check_point(&m.view, &x) - d).abs() < 1e-9);
}

#[test]
fn three_index_vehicle_forced_out_twice_is_declined() {
    let mut m = three(7, 3, PLAIN3);
    let r = depot_row(&m, 1);
    m.view.rlo[r] = 2.0;
    m.view.rup[r] = 2.0;
    assert_eq!(
        formulations::detect_other(&m.view).err(),
        Some("a vehicle must leave the depot more than once")
    );
}

#[test]
fn three_index_customer_rows_no_visit_row_owns_are_declined() {
    // the visit row of customer 1 leaves out vehicle 2: its conservation row for vehicle 2
    // must not be read as a second depot
    let mut m = three(7, 3, PLAIN3);
    let vehicle2: Vec<usize> = m.x[2][1].iter().copied().filter(|&c| c != NONE).collect();
    drop_entries(&mut m.view, 0, |c| vehicle2.contains(&c));
    assert_eq!(
        formulations::detect_other(&m.view).err(),
        Some("a vehicle has two conservation rows no visit row owns")
    );
}

#[test]
fn a_single_vehicle_copy_is_not_the_three_index_form() {
    let m = three(7, 1, PLAIN3);
    assert_eq!(
        formulations::detect_other(&m.view).err(),
        Some("fewer than two vehicles")
    );
}

// ---------------------------------------------------------------- other kinds of model

#[test]
fn models_of_other_kinds_are_declined_by_the_scan() {
    let cost: Vec<Vec<f64>> = (0..8)
        .map(|i| (0..3).map(|a| (1 + (i * 3 + a) % 5) as f64).collect())
        .collect();
    let weight: Vec<Vec<f64>> = (0..8)
        .map(|i| (0..3).map(|a| (2 + (i + a) % 4) as f64).collect())
        .collect();
    let v = gap(&cost, &weight, &[10.0, 10.0, 10.0]);
    assert_eq!(
        formulations::detect_other(&v).err(),
        Some("no other routing formulation")
    );
    // a plain two-index model is not another formulation
    let m = cvrp_flow(6, 3, true, false, false);
    let mut plain = Mb::new();
    arcs(&mut plain, &dist(6, 50, 2), 3.0);
    assert_eq!(
        formulations::detect_other(&plain.view()).err(),
        Some("no other routing formulation")
    );
    drop(m);
}
