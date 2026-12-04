//! Detection, search and point tests on small routing models built as `ModelView`s: a TSP with
//! Miller-Tucker-Zemlin rows, capacitated VRPs with load rows (fleet `= K`, `<= K`, two-cycle
//! rows, a fleet column), a VRP with time windows, and models the detection must decline.

use super::detect::{self, NONE, Routing};
use super::point;
use super::sisr::{Search, Sol};
use crate::lp_data::highs_options::HighsOptions;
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

/// Arc columns `x[i][j]` (`NONE` on the diagonal) with costs `c`, and the degree rows: one
/// out-row and one in-row per node, `= 1` for customers and `[dlo, dup]` for the depot.
fn arcs(b: &mut Mb, c: &[Vec<f64>], dlo: f64, dup: f64) -> Vec<Vec<usize>> {
    let n = c.len();
    let x: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { NONE } else { b.bin(c[i][j]) })
                .collect()
        })
        .collect();
    for i in 0..n {
        let (lo, up) = if i == 0 { (dlo, dup) } else { (1.0, 1.0) };
        let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[i][j], 1.0)).collect();
        b.row(&out, lo, up);
        let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[j][i], 1.0)).collect();
        b.row(&inn, lo, up);
    }
    x
}

/// TSP over `c` with MTZ rows `u_i - u_j + n x_ij <= n - 1`, `1 <= u_i <= n - 1`.
fn tsp_mtz(c: &[Vec<f64>]) -> ModelView {
    let n = c.len();
    let mut b = Mb::new();
    let x = arcs(&mut b, c, 1.0, 1.0);
    let u: Vec<usize> = (0..n)
        .map(|i| {
            if i == 0 {
                NONE
            } else {
                b.col(0.0, 1.0, (n - 1) as f64, false)
            }
        })
        .collect();
    for i in 1..n {
        for j in 1..n {
            if i != j {
                let nf = n as f64;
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

/// The shortest tour by enumeration.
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

#[derive(Clone, Copy, PartialEq)]
enum Fleet {
    /// Depot rows `= K`.
    Exact,
    /// Depot rows `<= K`.
    AtMost,
    /// A fleet column `k` in `[1, K]` with a cost per route: `sum_j x_0j - k = 0`, same for the
    /// in-row.
    Column(f64),
}

struct Cvrp {
    view: ModelView,
    demand: Vec<f64>,
    cap: f64,
}

/// CVRP with MTZ load rows `u_i - u_j + Q x_ij <= Q - q_j`, `q_i <= u_i <= Q`. `two_cycle`
/// adds `x_ij + x_ji <= 1` over customer pairs, and over depot pairs too with `depot_pairs`.
fn cvrp(customers: usize, k: usize, fleet: Fleet, two_cycle: bool, depot_pairs: bool) -> Cvrp {
    let n = customers + 1;
    let c = dist(n, 50, 17);
    let mut g = Lcg(5);
    let demand: Vec<f64> = (0..n)
        .map(|i| if i == 0 { 0.0 } else { 1.0 + g.next(4) as f64 })
        .collect();
    let cap = 10.0;
    let mut b = Mb::new();
    let kf = k as f64;
    let x = match fleet {
        Fleet::Exact => arcs(&mut b, &c, kf, kf),
        Fleet::AtMost => arcs(&mut b, &c, f64::NEG_INFINITY, kf),
        Fleet::Column(_) => {
            // degree rows of the customers; the depot rows carry the fleet column below
            let x: Vec<Vec<usize>> = (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| if i == j { NONE } else { b.bin(c[i][j]) })
                        .collect()
                })
                .collect();
            for i in 1..n {
                let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[i][j], 1.0)).collect();
                b.row(&out, 1.0, 1.0);
                let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[j][i], 1.0)).collect();
                b.row(&inn, 1.0, 1.0);
            }
            x
        }
    };
    if let Fleet::Column(per_route) = fleet {
        let kc = b.col(per_route, 1.0, kf, true);
        let mut out: Vec<_> = (1..n).map(|j| (x[0][j], 1.0)).collect();
        out.push((kc, -1.0));
        b.row(&out, 0.0, 0.0);
        let mut inn: Vec<_> = (1..n).map(|i| (x[i][0], 1.0)).collect();
        inn.push((kc, -1.0));
        b.row(&inn, 0.0, 0.0);
    }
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
                    &[(u[i], 1.0), (u[j], -1.0), (x[i][j], cap)],
                    f64::NEG_INFINITY,
                    cap - demand[j],
                );
            }
        }
    }
    if two_cycle {
        let first = if depot_pairs { 0 } else { 1 };
        for i in first..n {
            for j in (i + 1)..n {
                b.row(&[(x[i][j], 1.0), (x[j][i], 1.0)], f64::NEG_INFINITY, 1.0);
            }
        }
    }
    Cvrp {
        view: b.view(),
        demand,
        cap,
    }
}

/// The point's base as `route_ls` builds it: every column at its bound nearest zero.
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

/// Runs the search from the savings start; asserts the best is complete. Returns it, its
/// distance and the number of times it reported a new best complete solution.
fn search(g: &Routing, seed: u32, budget: u64) -> (Sol, f64, usize) {
    let mut s = Search::new(g, seed, budget);
    let start = s.construct();
    let mut found = 0;
    let best = s.run(start, &mut |_| found += 1);
    assert!(s.complete(&best), "{best:?}");
    let d = s.distance(&best);
    (best, d, found)
}

/// Every customer exactly once.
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

#[test]
fn tsp_with_mtz_is_detected_and_solved_to_optimality() {
    let c = dist(8, 100, 3);
    let v = tsp_mtz(&c);
    let g = detect::detect(&v).expect("TSP with MTZ rows");
    assert_eq!((g.nn, g.kmin, g.kmax), (8, 1, 1));
    assert!(g.symmetric);
    assert_eq!(g.rvar.len(), 7);
    let (best, d, found) = search(&g, 1, 2_000_000);
    assert!(found >= 1);
    assert_eq!(best.routes.len(), 1);
    assert_partition(&g, &best);
    assert!((d - brute_tsp(&c)).abs() < 1e-9, "{d} vs {}", brute_tsp(&c));
    let x = point(&g, &base(&v), &best).unwrap();
    assert!((check_point(&v, &x) - d).abs() < 1e-9);
}

#[test]
fn asymmetric_tsp_keeps_the_arc_directions() {
    let mut c = dist(8, 100, 9);
    for (i, row) in c.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            if i != j {
                *x += ((3 * i + 7 * j) % 11) as f64;
            }
        }
    }
    let v = tsp_mtz(&c);
    let g = detect::detect(&v).expect("asymmetric TSP");
    assert!(!g.symmetric);
    for i in 0..8 {
        for j in 0..8 {
            if i != j {
                assert_eq!(g.c(i, j), c[i][j]);
            }
        }
    }
    let (best, d, _) = search(&g, 2, 2_000_000);
    assert!((d - brute_tsp(&c)).abs() < 1e-9, "{d} vs {}", brute_tsp(&c));
    let x = point(&g, &base(&v), &best).unwrap();
    assert!((check_point(&v, &x) - d).abs() < 1e-9);
}

/// Detects, searches, checks capacity on every route and the point on every row.
fn cvrp_case(m: &Cvrp, kmin: usize, kmax: usize) -> (Routing, Sol) {
    let g = detect::detect(&m.view).expect("CVRP with load rows");
    assert_eq!(g.nn, m.demand.len());
    assert_eq!((g.kmin, g.kmax), (kmin, kmax));
    let (best, d, _) = search(&g, 3, 3_000_000);
    assert_partition(&g, &best);
    let k = best.routes.len();
    assert!(k >= kmin && k <= kmax, "{k} routes");
    for r in &best.routes {
        let load: f64 = r.iter().map(|&c| m.demand[c]).sum();
        assert!(load <= m.cap + 1e-9, "{r:?} carries {load}");
    }
    let x = point(&g, &base(&m.view), &best).unwrap();
    let obj = check_point(&m.view, &x);
    let off = g.fleet.map_or(0.0, |f| f.1);
    assert!(
        (obj - (d - g.route_cost * off)).abs() < 1e-6,
        "{obj} vs {d}"
    );
    (g, best)
}

#[test]
fn cvrp_with_an_exact_fleet() {
    cvrp_case(&cvrp(10, 4, Fleet::Exact, false, false), 4, 4);
}

#[test]
fn cvrp_with_a_fleet_limit() {
    cvrp_case(&cvrp(10, 5, Fleet::AtMost, false, false), 1, 5);
}

#[test]
fn cvrp_with_two_cycle_rows() {
    let m = cvrp(10, 5, Fleet::AtMost, true, false);
    let (g, _) = cvrp_case(&m, 1, 5);
    assert!(!g.arc_rows.is_empty());
    assert!(g.lone.iter().all(|&l| l));
}

#[test]
fn two_cycle_rows_through_the_depot_forbid_lone_customers() {
    let m = cvrp(10, 5, Fleet::AtMost, true, true);
    let (g, best) = cvrp_case(&m, 1, 5);
    assert!(g.lone[1..].iter().all(|&l| !l));
    assert!(best.routes.iter().all(|r| r.len() >= 2), "{best:?}");
}

#[test]
fn cvrp_with_a_fleet_column() {
    let m = cvrp(10, 5, Fleet::Column(25.0), false, false);
    let (g, best) = cvrp_case(&m, 1, 5);
    let (col, off) = g.fleet.expect("fleet column");
    assert_eq!(off, 0.0);
    assert_eq!(g.route_cost, 25.0);
    let x = point(&g, &base(&m.view), &best).unwrap();
    assert_eq!(x[col], best.routes.len() as f64);
}

#[test]
fn vrptw_routes_respect_windows_and_capacity() {
    let customers = 10;
    let n = customers + 1;
    let c = dist(n, 20, 23);
    let mut r = Lcg(41);
    let demand: Vec<f64> = (0..n)
        .map(|i| if i == 0 { 0.0 } else { 1.0 + r.next(3) as f64 })
        .collect();
    let open: Vec<f64> = (0..n)
        .map(|i| if i == 0 { 0.0 } else { r.next(40) as f64 })
        .collect();
    let close: Vec<f64> = (0..n)
        .map(|i| if i == 0 { 0.0 } else { open[i] + 40.0 })
        .collect();
    let service = 2.0;
    let (cap, big) = (8.0, 200.0);
    let mut b = Mb::new();
    let x = arcs(&mut b, &c, f64::NEG_INFINITY, 6.0);
    // departure times; the depot's is fixed at zero and only starts routes
    let t: Vec<usize> = (0..n)
        .map(|i| b.col(0.0, open[i], close[i], false))
        .collect();
    let u: Vec<usize> = (0..n)
        .map(|i| {
            if i == 0 {
                NONE
            } else {
                b.col(0.0, demand[i], cap, false)
            }
        })
        .collect();
    for i in 0..n {
        for j in 1..n {
            if i == j {
                continue;
            }
            let s = if i == 0 { 0.0 } else { service };
            b.row(
                &[(t[i], 1.0), (t[j], -1.0), (x[i][j], big)],
                f64::NEG_INFINITY,
                big - (s + c[i][j]),
            );
            if i > 0 {
                b.row(
                    &[(u[i], 1.0), (u[j], -1.0), (x[i][j], cap)],
                    f64::NEG_INFINITY,
                    cap - demand[j],
                );
            }
        }
    }
    let v = b.view();
    let g = detect::detect(&v).expect("VRPTW");
    assert_eq!((g.nn, g.kmin, g.kmax), (n, 1, 6));
    let (best, d, _) = search(&g, 4, 3_000_000);
    assert_partition(&g, &best);
    for route in &best.routes {
        let (mut time, mut load, mut prev) = (0.0f64, 0.0, 0);
        for &cst in route {
            let s = if prev == 0 { 0.0 } else { service };
            time = (time + s + c[prev][cst]).max(open[cst]);
            assert!(
                time <= close[cst] + 1e-9,
                "{route:?} reaches {cst} at {time}"
            );
            load += demand[cst];
            prev = cst;
        }
        assert!(load <= cap + 1e-9, "{route:?} carries {load}");
    }
    let xp = point(&g, &base(&v), &best).unwrap();
    assert!((check_point(&v, &xp) - d).abs() < 1e-6);
}

#[test]
fn the_search_is_deterministic() {
    let m = cvrp(10, 5, Fleet::AtMost, false, false);
    let g = detect::detect(&m.view).unwrap();
    let run = || {
        let mut s = Search::new(&g, 9, 500_000);
        let start = s.construct();
        let best = s.run(start, &mut |_| {});
        (best.routes, s.work, s.iters)
    };
    assert_eq!(run(), run());
}

#[test]
fn patience_scales_with_the_node_count() {
    use super::{PATIENCE_PER_NODE, patience};
    assert_eq!(patience(10), 10 * PATIENCE_PER_NODE);
    assert_eq!(patience(100), 10 * patience(10));
}

#[test]
fn the_search_stops_on_stagnation_and_stays_deterministic() {
    let m = cvrp(10, 5, Fleet::AtMost, false, false);
    let g = detect::detect(&m.view).unwrap();
    let run = |patience: u64| {
        let mut s = Search::new(&g, 9, 50_000_000);
        s.patience = patience;
        let start = s.construct();
        let best = s.run(start, &mut |_| {});
        (best.routes, s.work, s.iters, s.improved)
    };
    let p = super::patience(g.nn);
    let a = run(p);
    assert_eq!(a, run(p), "same seed and counters, same result");
    let full = run(0);
    assert!(
        a.1 < full.1 && a.2 < full.2,
        "stagnation cuts the run short"
    );
    // a run that stagnated ran at least one full window
    assert!(a.2 >= p);
}

/// The stagnation window must outlast the long runs without a new best that the annealing has
/// while it is still hot: with the first call's budget, a run with the window ends on the same
/// best as a run without it. A window of 500 iterations per node lost the best on both models.
#[test]
fn the_stagnation_stop_keeps_a_late_best() {
    let work = super::Cfg::from_options(&HighsOptions::default()).work;
    for (customers, inter) in [(35, true), (45, false)] {
        let m = cvrp(customers, customers, Fleet::AtMost, false, false);
        let g = detect::detect(&m.view).unwrap();
        let budget = work.min(super::WORK_PER_NODE_SQ * (g.nn * g.nn) as f64) as u64;
        let run = |patience: u64| {
            let mut s = Search::new(&g, 7, budget);
            s.patience = patience;
            s.inter = inter;
            let start = s.construct();
            let best = s.run(start, &mut |_| {});
            (s.distance(&best), s.iters)
        };
        let full = run(0);
        let cut = run(super::patience(g.nn));
        assert_eq!(
            cut.0, full.0,
            "{customers} customers, inter {inter}: {cut:?} vs {full:?}"
        );
    }
}

#[test]
fn an_assignment_model_is_declined() {
    let c = dist(6, 50, 2);
    let mut b = Mb::new();
    arcs(&mut b, &c, 1.0, 1.0);
    assert_eq!(
        detect::detect(&b.view()).err(),
        Some("no subtour elimination: an assignment model")
    );
}

#[test]
fn a_generalised_assignment_model_is_declined() {
    let cost: Vec<Vec<f64>> = (0..8)
        .map(|i| (0..3).map(|a| (1 + (i * 3 + a) % 5) as f64).collect())
        .collect();
    let weight: Vec<Vec<f64>> = (0..8)
        .map(|i| (0..3).map(|a| (2 + (i + a) % 4) as f64).collect())
        .collect();
    let v = gap(&cost, &weight, &[10.0, 10.0, 10.0]);
    assert_eq!(detect::detect(&v).err(), Some("fewer than four arcs"));
}

#[test]
fn an_arc_in_a_knapsack_row_is_declined() {
    let m = cvrp(6, 3, Fleet::AtMost, false, false);
    let mut v = m.view;
    // append `3 x_01 + 5 x_12 <= 6` (columns of x_01 and x_12 in arcs() order)
    let n = 7;
    let col = |i: usize, j: usize| i * (n - 1) + if j > i { j - 1 } else { j };
    let ok = detect::detect(&v).unwrap();
    assert_eq!(ok.col[1], col(0, 1));
    assert_eq!(ok.col[n + 2], col(1, 2));
    v.ari.extend([col(0, 1), col(1, 2)]);
    v.arv.extend([3.0, 5.0]);
    v.ars.push(v.ari.len());
    v.rlo.push(f64::NEG_INFINITY);
    v.rup.push(6.0);
    v.m += 1;
    assert_eq!(
        detect::detect(&v).err(),
        Some("an arc lies in a row that is neither degree, resource nor arcs-only")
    );
}

// Arc-conditional bounds: the return-to-depot row of a time-window model and its relatives.

/// How the time-window model writes the row that ends a route.
#[derive(Clone, Copy, PartialEq)]
enum Ret {
    /// `t_i + (s + c_i0) x_i0 <= H`.
    Le,
    /// `-t_i - (s + c_i0) x_i0 >= -H`.
    Ge,
    /// `t_i + (s + c_i0) x_i0 = H`: not a bound.
    Eq,
    /// No return row at all.
    None,
}

struct Tw {
    view: ModelView,
    c: Vec<Vec<f64>>,
    t: Vec<usize>,
}

const SERVICE: f64 = 1.0;

/// Customers `1..n` with per-arc time rows `t_j - t_i - M x_ij >= s + c_ij - M` (no depot
/// time, as in the pool's Solomon models), the return row `ret`, the horizon `h`, and:
/// `window_rows` writes the window `0 <= t_i <= h` as one-column rows over a free column,
/// `balance` merges the depot rows into `sum x_0j - sum x_j0 = 0` as presolve does.
fn tw(n: usize, h: f64, ret: Ret, window_rows: bool, balance: bool) -> Tw {
    let c = dist(n, 30, 11);
    let mut b = Mb::new();
    let x: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { NONE } else { b.bin(c[i][j]) })
                .collect()
        })
        .collect();
    for i in 0..n {
        let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[i][j], 1.0)).collect();
        let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[j][i], 1.0)).collect();
        if i == 0 && balance {
            let mut row = out.clone();
            row.extend(inn.iter().map(|&(j, _)| (j, -1.0)));
            b.row(&row, 0.0, 0.0);
        } else if i == 0 {
            b.row(&out, f64::NEG_INFINITY, 6.0);
            b.row(&inn, f64::NEG_INFINITY, 6.0);
        } else {
            b.row(&out, 1.0, 1.0);
            b.row(&inn, 1.0, 1.0);
        }
    }
    let t: Vec<usize> = (0..n)
        .map(|i| {
            if i == 0 {
                NONE
            } else if window_rows {
                b.col(0.0, f64::NEG_INFINITY, f64::INFINITY, false)
            } else {
                b.col(0.0, 0.0, h, false)
            }
        })
        .collect();
    let big = h + 100.0;
    for i in 1..n {
        if window_rows {
            b.row(&[(t[i], 1.0)], 0.0, f64::INFINITY);
            b.row(&[(t[i], 1.0)], f64::NEG_INFINITY, h);
        }
        for j in 1..n {
            if i != j {
                b.row(
                    &[(t[j], 1.0), (t[i], -1.0), (x[i][j], -big)],
                    SERVICE + c[i][j] - big,
                    f64::INFINITY,
                );
            }
        }
        let a = SERVICE + c[i][0];
        match ret {
            Ret::Le => b.row(&[(t[i], 1.0), (x[i][0], a)], f64::NEG_INFINITY, h),
            Ret::Ge => b.row(&[(t[i], -1.0), (x[i][0], -a)], -h, f64::INFINITY),
            Ret::Eq => b.row(&[(t[i], 1.0), (x[i][0], a)], h, h),
            Ret::None => {}
        }
    }
    Tw {
        view: b.view(),
        c,
        t,
    }
}

/// Time at which the route `1..n` in order has served its last customer, and the return time.
fn tour_end(c: &[Vec<f64>]) -> f64 {
    let n = c.len();
    // the model has no row for the depot arcs: the first customer is served at its lower bound
    let mut time = 0.0;
    for i in 1..n - 1 {
        time += SERVICE + c[i][i + 1];
    }
    time + SERVICE + c[n - 1][0]
}

#[test]
fn a_return_row_becomes_an_arc_bound() {
    let n = 7;
    let h = tour_end(&dist(n, 30, 11)) + 5.0;
    for ret in [Ret::Le, Ret::Ge] {
        let m = tw(n, h, ret, false, false);
        let g = detect::detect(&m.view).unwrap_or_else(|e| panic!("declined: {e}"));
        assert_eq!(g.nn, n);
        // one bound per customer, on the arc back to the depot: t_i <= H - (s + c_i0)
        assert_eq!(g.bnd.len(), n - 1);
        for i in 1..n {
            let bs = g.arc_bnd(i, 0);
            assert_eq!(bs.len(), 1);
            assert!((bs[0].up - (h - SERVICE - m.c[i][0])).abs() < 1e-9);
            assert_eq!(bs[0].lo, f64::NEG_INFINITY);
            assert!(g.arc_bnd(0, i).is_empty());
        }
        // the search keeps every route within the bound, and the point satisfies every row
        let (best, d, _) = search(&g, 3, 2_000_000);
        assert_partition(&g, &best);
        for route in &best.routes {
            let mut time = 0.0;
            for w in route.windows(2) {
                time += SERVICE + m.c[w[0]][w[1]];
            }
            let last = *route.last().unwrap();
            assert!(time + SERVICE + m.c[last][0] <= h + 1e-9, "{route:?}");
        }
        let xp = point(&g, &base(&m.view), &best).unwrap();
        assert!((check_point(&m.view, &xp) - d).abs() < 1e-6);
    }
}

#[test]
fn a_route_that_breaks_the_arc_bound_is_rejected() {
    let n = 7;
    let tour: Vec<usize> = (1..n).collect();
    let end = tour_end(&dist(n, 30, 11));
    // the windows are [0, H] and the time rows alone accept the tour; only the return row,
    // one short of the tour's end, tells it apart
    for (h, expect) in [(end, true), (end - 1.0, false)] {
        for ret in [Ret::Le, Ret::Ge] {
            let m = tw(n, h, ret, false, false);
            let g = detect::detect(&m.view).unwrap();
            let mut s = Search::new(&g, 1, 1_000);
            assert_eq!(s.ok(&tour), expect, "H = {h}");
            // a shorter route is fine either way
            assert!(s.ok(&tour[..2]) || !expect);
        }
    }
}

#[test]
fn windows_written_as_rows_are_read_as_bounds() {
    let n = 7;
    let h = tour_end(&dist(n, 30, 11)) + 5.0;
    let m = tw(n, h, Ret::Le, true, false);
    let g = detect::detect(&m.view).unwrap_or_else(|e| panic!("declined: {e}"));
    assert!(g.rup.iter().all(|&u| u == h));
    assert!(g.rlo.iter().all(|&l| l == 0.0));
    let (best, d, _) = search(&g, 2, 1_000_000);
    let xp = point(&g, &base(&m.view), &best).unwrap();
    assert!((check_point(&m.view, &xp) - d).abs() < 1e-6);
}

#[test]
fn a_return_row_the_unused_arc_does_not_imply_is_declined() {
    let n = 7;
    let h = tour_end(&dist(n, 30, 11)) + 5.0;
    // window columns reach past H: with the arc unused, t_i <= H does not follow
    let mut m = tw(n, h, Ret::Le, false, false);
    for &t in &m.t[1..] {
        m.view.dom_upper[t] = h + 1.0;
    }
    assert_eq!(
        detect::detect(&m.view).err(),
        Some("an arc's bound row on a column is not implied when the arc is unused")
    );
    // an upper window row restores it
    let mut b = tw(n, h, Ret::Le, true, false).view;
    let drop_row = (0..b.m)
        .find(|&r| b.ars[r + 1] - b.ars[r] == 1 && b.rup[r] == h)
        .unwrap();
    b.rup[drop_row] = h + 1.0;
    assert_eq!(
        detect::detect(&b).err(),
        Some("an arc's bound row on a column is not implied when the arc is unused")
    );
    // an equality is not a bound
    let m = tw(n, h, Ret::Eq, false, false);
    assert_eq!(
        detect::detect(&m.view).err(),
        Some("an arc lies in a row that is neither degree, resource nor arcs-only")
    );
}

#[test]
fn integer_time_columns_are_read_like_continuous_ones() {
    // presolve marks time columns integer when all the data is integral
    let n = 7;
    let h = tour_end(&dist(n, 30, 11)) + 5.0;
    let mut m = tw(n, h, Ret::Le, false, false);
    for &t in &m.t[1..] {
        m.view.integer[t] = true;
    }
    let g = detect::detect(&m.view).unwrap_or_else(|e| panic!("declined: {e}"));
    assert_eq!(g.bnd.len(), n - 1);
}

/// Column of `t_j` in `tw` models: after the `n * (n - 1)` arc columns; the arc `x_0j` is
/// column `j - 1`.
fn tcol(j: usize, n: usize) -> usize {
    n * (n - 1) + (j - 1)
}

/// Appends `t_j >= r0 x_0j` for every customer: a route that starts at `j` begins no earlier.
fn start_no_earlier(v: &mut ModelView, n: usize, r0: f64) {
    for j in 1..n {
        v.ari.extend([tcol(j, n), j - 1]);
        v.arv.extend([1.0, -r0]);
        v.ars.push(v.ari.len());
        v.rlo.push(0.0);
        v.rup.push(f64::INFINITY);
        v.m += 1;
    }
}

#[test]
fn a_lower_bound_row_raises_the_resource_when_the_arc_is_used() {
    let n = 6;
    let r0 = 40.0;
    let mut m = tw(n, 200.0, Ret::None, false, false);
    start_no_earlier(&mut m.view, n, r0);
    let g = detect::detect(&m.view).unwrap_or_else(|e| panic!("declined: {e}"));
    assert_eq!(g.bnd.len(), n - 1);
    let mut s = Search::new(&g, 1, 1_000);
    assert!(s.ok(&[1, 2]));
    let mut out = vec![0.0; g.rvar.len()];
    super::sisr::schedule(&g, &[1, 2], &mut out);
    let at = |c: usize| out[g.rvar.iter().position(|&x| x == c).unwrap()];
    assert_eq!(at(m.t[1]), r0);
    assert_eq!(at(m.t[2]), r0 + SERVICE + m.c[1][2]);
    // raised past the column's upper bound: the route is rejected
    let mut late = tw(n, 30.0, Ret::None, false, false);
    start_no_earlier(&mut late.view, n, r0);
    let g = detect::detect(&late.view).unwrap_or_else(|e| panic!("declined: {e}"));
    assert!(!Search::new(&g, 1, 1_000).ok(&[1]));
}

#[test]
fn merged_depot_rows_are_split_and_the_time_windows_read() {
    let n = 7;
    let h = tour_end(&dist(n, 30, 11)) + 5.0;
    let m = tw(n, h, Ret::Le, false, true);
    let g = detect::detect(&m.view).unwrap_or_else(|e| panic!("declined: {e}"));
    assert_eq!((g.nn, g.kmin), (n, 1));
    assert!(g.kmax >= 3);
    let (best, d, _) = search(&g, 5, 1_000_000);
    assert_partition(&g, &best);
    let xp = point(&g, &base(&m.view), &best).unwrap();
    assert!((check_point(&m.view, &xp) - d).abs() < 1e-6);
}

#[test]
fn the_gate_passes_merged_depot_rows_with_two_customers() {
    // two customers, merged depot rows and a two-cycle row: as written the model has four
    // degree rows and only two arcs in two of them, split six of each, so the gate must count
    // the split
    let n = 3;
    let c = dist(n, 30, 11);
    let mut b = Mb::new();
    let x: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { NONE } else { b.bin(c[i][j]) })
                .collect()
        })
        .collect();
    for i in 0..n {
        let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[i][j], 1.0)).collect();
        let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[j][i], 1.0)).collect();
        if i == 0 {
            let mut row = out.clone();
            row.extend(inn.iter().map(|&(j, _)| (j, -1.0)));
            b.row(&row, 0.0, 0.0);
        } else {
            b.row(&out, 1.0, 1.0);
            b.row(&inn, 1.0, 1.0);
        }
    }
    b.row(&[(x[1][2], 1.0), (x[2][1], 1.0)], f64::NEG_INFINITY, 1.0);
    let v = b.view();
    assert_eq!(
        detect::detect_two_index(&v).err(),
        Some("fewer than four arcs")
    );
    assert_eq!(super::gate::check(&v), None);
    // `detect` admits it through `depot_balance` (and `check_sound` agrees)
    let g = detect::detect(&v).unwrap_or_else(|e| panic!("declined: {e}"));
    assert_eq!(g.nn, n);
}

// Review fixes of the arc-conditional bounds and the merged depot rows.

/// Column of `x_ij` in `tw` and `tsp_mtz` models (row-major, no diagonal).
fn xcol(i: usize, j: usize, n: usize) -> usize {
    i * (n - 1) + if j < i { j } else { j - 1 }
}

/// Appends the row `lo <= sum a x <= up`.
fn add_row(v: &mut ModelView, row: &[(usize, f64)], lo: f64, up: f64) {
    for &(j, a) in row {
        v.ari.push(j);
        v.arv.push(a);
    }
    v.ars.push(v.ari.len());
    v.rlo.push(lo);
    v.rup.push(up);
    v.m += 1;
}

#[test]
fn an_integer_column_takes_the_integer_side_of_an_arc_bound() {
    let n = 6;
    let mut m = tw(n, 200.0, Ret::None, false, false);
    start_no_earlier(&mut m.view, n, 40.5);
    for &t in &m.t[1..] {
        m.view.integer[t] = true;
    }
    let g = detect::detect(&m.view).unwrap_or_else(|e| panic!("declined: {e}"));
    assert!(g.bnd.iter().all(|b| b.lo == 41.0));
    let mut out = vec![0.0; g.rvar.len()];
    super::sisr::schedule(&g, &[1], &mut out);
    let at = |c: usize| out[g.rvar.iter().position(|&x| x == c).unwrap()];
    assert_eq!(at(m.t[1]), 41.0);
}

#[test]
fn an_unused_arc_must_imply_its_bound_row_within_the_feasibility_tolerance() {
    // ten times the tolerance of a row past the return row's right-hand side
    let n = 7;
    let h = tour_end(&dist(n, 30, 11)) + 5.0;
    let mut m = tw(n, h, Ret::Le, false, false);
    for &t in &m.t[1..] {
        m.view.dom_upper[t] = h + 10.0 * m.view.feastol;
    }
    assert_eq!(
        detect::detect(&m.view).err(),
        Some("an arc's bound row on a column is not implied when the arc is unused")
    );
}

#[test]
fn an_arc_bound_on_a_column_of_neither_end_is_declined() {
    let n = 6;
    let h = 200.0;
    let mut m = tw(n, h, Ret::None, false, false);
    // `t_3 + 10 x_01 <= h`: arc 0-1 bounds the column of customer 3
    add_row(
        &mut m.view,
        &[(m.t[3], 1.0), (xcol(0, 1, n), 10.0)],
        f64::NEG_INFINITY,
        h,
    );
    assert_eq!(
        detect::detect(&m.view).err(),
        Some("an arc's bound row is on a column of no customer at its ends")
    );
}

#[test]
fn an_upper_arc_bound_is_checked_after_later_arcs_raise_the_column() {
    let n = 6;
    let h = 200.0;
    let mut m = tw(n, h, Ret::None, false, false);
    // `t_1 + 151 x_01 <= h`: a route starting at 1 serves it by 49; `t_1 >= 50 x_12`: leaving
    // 1 for 2 serves it at 50 or later. The route 1, 2 breaks the first row.
    add_row(
        &mut m.view,
        &[(m.t[1], 1.0), (xcol(0, 1, n), 151.0)],
        f64::NEG_INFINITY,
        h,
    );
    add_row(
        &mut m.view,
        &[(m.t[1], 1.0), (xcol(1, 2, n), -50.0)],
        0.0,
        f64::INFINITY,
    );
    let g = detect::detect(&m.view).unwrap_or_else(|e| panic!("declined: {e}"));
    assert_eq!(g.bnd.len(), 2);
    let mut s = Search::new(&g, 1, 1_000);
    assert!(!s.ok(&[1, 2]));
    assert!(s.ok(&[1, 3]));
    assert!(s.ok(&[2, 1]));
}

#[test]
fn a_balance_row_that_is_not_the_depots_is_declined() {
    // `x_12 + x_13 - x_21 - x_31 = 0` beside the degree rows: split, its halves would be
    // arcs-only rows the search never violates, while the row itself it would
    let n = 6;
    let mut v = tsp_mtz(&dist(n, 30, 5));
    assert!(detect::detect(&v).is_ok());
    add_row(
        &mut v,
        &[
            (xcol(1, 2, n), 1.0),
            (xcol(1, 3, n), 1.0),
            (xcol(2, 1, n), -1.0),
            (xcol(3, 1, n), -1.0),
        ],
        0.0,
        0.0,
    );
    assert!(detect::detect(&v).is_err());
    assert_eq!(
        super::formulations::detect_other(&v).err(),
        Some("the balance row is not the depot's out-row and in-row")
    );
}
