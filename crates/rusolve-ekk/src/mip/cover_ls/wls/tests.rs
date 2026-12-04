//! Weighting local search on small models built as `ModelView`s: it never submits a point that
//! breaks a row or a bound, finds the enumerated optimum of a small set covering model, repairs
//! partition rows the greedy leaves short, respects packing rows, and is deterministic.

use super::{Search, restart_after, run, stall_after, stall_now};
use crate::mip::cover_ls::detect::{self, Cover};
use crate::mip::cover_ls::{Cfg, Run, State, Work, methods};
use crate::mip::prod_ls::test_util::Mb;
use crate::mip::prod_ls::view::ModelView;

const INF: f64 = f64::INFINITY;

fn feasible(v: &ModelView, x: &[f64]) -> Result<(), String> {
    let tol = 1e-6;
    for j in 0..v.n {
        if x[j] < v.col_lower[j] - tol
            || x[j] > v.col_upper[j] + tol
            || (x[j] - x[j].round()).abs() > tol
        {
            return Err(format!("column {j} = {}", x[j]));
        }
    }
    for r in 0..v.m {
        let act: f64 = (v.ars[r]..v.ars[r + 1])
            .map(|k| v.arv[k] * x[v.ari[k]])
            .sum();
        if act < v.rlo[r] - tol || act > v.rup[r] + tol {
            return Err(format!("row {r}: {act}"));
        }
    }
    Ok(())
}

fn objective(v: &ModelView, x: &[f64]) -> f64 {
    (0..v.n).map(|j| v.cost[j] * x[j]).sum()
}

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

fn cfg(work: f64) -> Cfg {
    Cfg {
        on: true,
        work,
        wls: true,
        ..Cfg::default()
    }
}

/// The full method chain with the weighting search on; every point is checked. Returns the
/// best objective, the points and the work used.
fn solve(v: &ModelView, work: f64, seed: u32) -> (f64, usize, u64) {
    let cv = detect::detect(v, false).expect("admitted");
    let mut r = Run::new(&cv, Work::new(work, None), seed);
    let mut best = INF;
    let mut points = 0;
    let mut sink = |x: &[f64], obj: f64| {
        feasible(v, x).unwrap();
        assert!((objective(v, x) - obj).abs() < 1e-9 * obj.abs().max(1.0));
        assert!(obj < best);
        best = obj;
        points += 1;
        true
    };
    methods(&mut r, &cfg(work), &mut sink);
    (best, points, r.work.used)
}

/// `wls::run` alone from the empty point (no greedy, no incumbent).
fn wls_only(v: &ModelView, work: f64, seed: u32) -> f64 {
    let cv = detect::detect(v, false).expect("admitted");
    let mut r = Run::new(&cv, Work::new(work, None), seed);
    let mut best = INF;
    let mut sink = |x: &[f64], obj: f64| {
        feasible(v, x).unwrap();
        assert!(obj < best);
        best = obj;
        true
    };
    run(&mut r, &mut sink);
    best
}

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

/// A tiny deterministic generator.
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

/// A random set covering model: every row has at least two columns.
fn random_scp(rows: usize, cols: usize, seed: u64) -> ModelView {
    let mut g = Lcg(seed);
    let mut cr: Vec<Vec<usize>> = (0..cols)
        .map(|_| {
            let k = 2 + g.next(4) as usize;
            let mut r = Vec::new();
            while r.len() < k {
                let i = g.next(rows as u64) as usize;
                if !r.contains(&i) {
                    r.push(i);
                }
            }
            r
        })
        .collect();
    for i in 0..rows {
        while cr.iter().filter(|c| c.contains(&i)).count() < 2 {
            let j = g.next(cols as u64) as usize;
            if !cr[j].contains(&i) {
                cr[j].push(i);
            }
        }
    }
    let cost: Vec<f64> = cr
        .iter()
        .map(|c| (3 * c.len() as u64 + g.next(10)) as f64)
        .collect();
    let mut m = Mb::new();
    for &c in &cost {
        m.bin(c);
    }
    for i in 0..rows {
        let e: Vec<_> = (0..cols)
            .filter(|&j| cr[j].contains(&i))
            .map(|j| (j, 1.0))
            .collect();
        m.row(&e, 1.0, INF);
    }
    m.view()
}

/// A set partitioning model with a planted partition (cheap columns) hidden among random
/// columns that cover two to four rows.
fn planted_spp(rows: usize, extra: usize, seed: u64) -> (ModelView, f64) {
    let mut g = Lcg(seed);
    let mut cols: Vec<Vec<usize>> = Vec::new();
    let mut i = 0;
    while i < rows {
        let k = (2 + g.next(3) as usize).min(rows - i);
        cols.push((i..i + k).collect());
        i += k;
    }
    let planted = cols.len();
    for _ in 0..extra {
        let k = 2 + g.next(3) as usize;
        let mut r = Vec::new();
        while r.len() < k {
            let i = g.next(rows as u64) as usize;
            if !r.contains(&i) {
                r.push(i);
            }
        }
        cols.push(r);
    }
    let cost: Vec<f64> = cols
        .iter()
        .enumerate()
        .map(|(j, c)| (4 * c.len()) as f64 + if j < planted { 0.0 } else { g.next(3) as f64 })
        .collect();
    let opt_bound: f64 = cost[..planted].iter().sum();
    let mut m = Mb::new();
    for &c in &cost {
        m.bin(c);
    }
    for i in 0..rows {
        let e: Vec<_> = (0..cols.len())
            .filter(|&j| cols[j].contains(&i))
            .map(|j| (j, 1.0))
            .collect();
        m.row(&e, 1.0, 1.0);
    }
    (m.view(), opt_bound)
}

#[test]
fn scp_reaches_the_enumerated_optimum() {
    let v = scp12();
    let opt = optimum(&v);
    for seed in 1..=3 {
        let (best, points, _) = solve(&v, 2e6, seed);
        assert!(points >= 1);
        assert!((best - opt).abs() < 1e-9, "seed {seed}: {best} vs {opt}");
    }
}

#[test]
fn small_spp_reaches_the_enumerated_optimum() {
    // 10 columns over 6 partition rows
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
    let v = m.view();
    let opt = optimum(&v);
    assert!(opt.is_finite());
    let (best, _, _) = solve(&v, 2e6, 1);
    assert!((best - opt).abs() < 1e-9, "{best} vs {opt}");
    assert!((wls_only(&v, 2e6, 1) - opt).abs() < 1e-9);
}

#[test]
fn repairs_partition_rows_from_the_empty_point() {
    let (v, planted) = planted_spp(24, 40, 5);
    let best = wls_only(&v, 5e6, 3);
    assert!(best.is_finite(), "no partition found");
    // every column costs at least 4 per row it covers and the planted columns exactly 4, so
    // the planted partition is optimal: nothing found can be cheaper
    assert!(best >= planted - 1e-9, "{best} below the optimum {planted}");
}

#[test]
fn multicover_and_gub_rows_hold() {
    // columns 0..8; multicover rows and packing rows over the same columns
    let mut m = Mb::new();
    for c in [3.0, 4.0, 2.0, 5.0, 3.0, 4.0, 2.0, 6.0] {
        m.bin(c);
    }
    m.row(&[(0, 1.0), (1, 1.0), (2, 1.0), (3, 1.0)], 2.0, INF);
    m.row(&[(2, 1.0), (3, 1.0), (4, 1.0), (5, 1.0)], 1.0, INF);
    m.row(&[(4, 1.0), (5, 1.0), (6, 1.0), (7, 1.0)], 2.0, INF);
    m.row(&[(0, 1.0), (4, 1.0)], 0.0, 1.0);
    m.row(&[(2, 1.0), (6, 1.0)], 0.0, 1.0);
    let v = m.view();
    let opt = optimum(&v);
    let (best, _, _) = solve(&v, 2e6, 2);
    assert!((best - opt).abs() < 1e-9, "{best} vs {opt}");
}

#[test]
fn random_scp_never_worse_than_the_greedy() {
    let v = random_scp(60, 150, 11);
    let cv = detect::detect(&v, false).unwrap();
    let mut r = Run::new(&cv, Work::new(1e7, None), 1);
    let mut sink = |x: &[f64], _o: f64| {
        feasible(&v, x).unwrap();
        true
    };
    crate::mip::cover_ls::greedy::run(&mut r, &mut sink);
    let g = r.greedy.unwrap();
    run(&mut r, &mut sink);
    assert!(r.best_obj() <= g + 1e-9);
    assert!(r.work.used > 0);
}

#[test]
fn deterministic_and_bounded_by_work() {
    let v = random_scp(40, 90, 3);
    let a = solve(&v, 3e5, 4);
    let b = solve(&v, 3e5, 4);
    assert_eq!(a, b);
    // the run stops soon after the budget (one step is a few thousand units at most)
    assert!(a.2 < 3e5 as u64 + 50_000, "{}", a.2);
    // no work: nothing runs
    let (best, points, _) = solve(&v, 0.0, 4);
    assert_eq!((best, points), (INF, 0));
}

#[test]
fn search_lists_stay_consistent_with_the_state() {
    let v = random_scp(30, 70, 9);
    let cv: Cover = detect::detect(&v, false).unwrap();
    let mut r = Run::new(&cv, Work::new(1e9, None), 1);
    let mut st = State::new(&cv);
    let mut s = Search::new(&mut r, &st);
    for step in 0..300 {
        let j = r.rng.integer_sup(cv.n as i32) as usize;
        s.apply(&mut r, &mut st, j);
        let fresh = State::from_x(&cv, st.x.clone());
        assert_eq!(st.cov, fresh.cov, "step {step}");
        let mut viol: Vec<usize> = (0..cv.m).filter(|&i| cv.viol(i, st.cov[i]) > 0).collect();
        let mut got = s.viol.clone();
        viol.sort();
        got.sort();
        assert_eq!(viol, got);
        let mut sel: Vec<usize> = (0..cv.n).filter(|&j| st.x[j]).collect();
        let mut got = s.sel.clone();
        sel.sort();
        got.sort();
        assert_eq!(sel, got);
        // the exact pair evaluation matches flipping both
        let (a, b) = (
            r.rng.integer_sup(cv.n as i32) as usize,
            r.rng.integer_sup(cv.n as i32) as usize,
        );
        if a != b && st.x[a] && !st.x[b] {
            let (dpen, dobj) = s.pair(&mut r, &mut st, a, b);
            let before: i64 = (0..cv.m)
                .map(|i| s.w[i] * i64::from(cv.viol(i, st.cov[i])))
                .sum();
            let mut t = st.clone();
            r.flip(&mut t, a);
            r.flip(&mut t, b);
            let after: i64 = (0..cv.m)
                .map(|i| s.w[i] * i64::from(cv.viol(i, t.cov[i])))
                .sum();
            assert_eq!(dpen, after - before);
            assert!((dobj - (cv.cost[b] - cv.cost[a])).abs() < 1e-12);
            assert_eq!(st.cov, State::from_x(&cv, st.x.clone()).cov);
        }
    }
}

/// A model with every row kind, fixed columns and fractional costs. `Search::check` runs at
/// every iteration in test builds and compares the incremental counts, violation, objective and
/// lists with a full recount; the sink checks every point against every row and bound.
fn mixed(seed: u64) -> ModelView {
    let mut g = Lcg(seed);
    let n = 18;
    let mut m = Mb::new();
    for j in 0..n {
        let c = 1.0 + g.next(1000) as f64 / 137.0;
        match j {
            3 => m.col(c, 1.0, 1.0, true),  // fixed at one
            11 => m.col(c, 0.0, 0.0, true), // fixed at zero
            _ => m.bin(c),
        };
    }
    let pick = |k: usize, g: &mut Lcg| {
        let mut r = Vec::new();
        while r.len() < k {
            let j = g.next(n as u64) as usize;
            if !r.contains(&j) && j != 11 {
                r.push(j);
            }
        }
        r.into_iter().map(|j| (j, 1.0)).collect::<Vec<_>>()
    };
    for _ in 0..5 {
        let e = pick(5, &mut g);
        m.row(&e, 1.0, INF);
    }
    for _ in 0..2 {
        let e = pick(6, &mut g);
        m.row(&e, 2.0, INF);
    }
    for _ in 0..3 {
        let e = pick(4, &mut g);
        m.row(&e, 1.0, 1.0);
    }
    for _ in 0..3 {
        let e: Vec<_> = pick(3, &mut g).into_iter().filter(|e| e.0 != 3).collect();
        m.row(&e, 0.0, 1.0);
    }
    m.view()
}

#[test]
fn incremental_state_matches_a_recount_on_every_row_kind() {
    let mut runs = 0;
    for seed in 1..=12u64 {
        let v = mixed(seed);
        let Ok(cv) = detect::detect(&v, false) else {
            continue;
        };
        assert_eq!(cv.fixed[3], Some(true));
        assert_eq!(cv.fixed[11], Some(false));
        let opt = optimum(&v);
        for s in 1..=2u32 {
            // the full chain (greedy start) and the search alone (empty start)
            // (an infeasible model, `opt` infinite, must yield nothing)
            let (best, _, _) = solve(&v, 4e5, s);
            assert!(best >= opt - 1e-9, "seed {seed}/{s}: {best} vs {opt}");
            let alone = wls_only(&v, 4e5, s);
            assert!(alone >= opt - 1e-9, "seed {seed}/{s}: {alone} vs {opt}");
            runs += 1;
        }
    }
    assert!(runs >= 12, "only {runs} admitted runs");
}

#[test]
fn neighbour_lists_hold_free_columns_sharing_a_row() {
    let mut v = random_scp(30, 70, 9);
    // fix two columns by their domain
    v.col_upper[5] = 0.0;
    v.col_lower[6] = 1.0;
    let cv = detect::detect(&v, false).unwrap();
    let mut r = Run::new(&cv, Work::new(1e9, None), 1);
    let st = State::new(&cv);
    let mut s = Search::new(&mut r, &st);
    for j in 0..cv.n {
        s.neighbours(&mut r, j);
        let used = r.work.used;
        s.neighbours(&mut r, j);
        // the cached list is read, not rebuilt
        let list = s.nl[j].as_deref().unwrap();
        assert_eq!(r.work.used, used + list.len() as u64 + 1);
        assert!(list.len() <= super::NL_K);
        for &c in list {
            let c = c as usize;
            assert_ne!(c, j);
            assert!(cv.fixed[c].is_none(), "fixed column {c} in the list of {j}");
            assert!(cv.col(c).iter().any(|i| cv.col(j).contains(i)));
        }
    }
}

#[test]
fn stall_stop_leaves_room_for_a_restart() {
    // the restart counter resets at least as often as the stall counter, so a stall interval
    // shorter than the restart interval would make the restart unreachable
    for m in [1, 10, 60, 133, 134, 400, 1_000, 100_000] {
        assert!(stall_after(m) > restart_after(m), "m = {m}");
        assert!(stall_after(m) >= 2 * restart_after(m), "m = {m}");
        assert!(stall_after(m) >= 200 * m as u64, "m = {m}");
    }
}

#[test]
fn stall_stop_never_drops_a_feasible_point_not_yet_offered() {
    assert!(!stall_now(false, u64::MAX, 10, 3));
    assert!(!stall_now(true, 10, 10, 3));
    assert!(stall_now(true, 11, 10, 3));
    // the last move made the state feasible: it is offered first, the stop waits
    assert!(!stall_now(true, 11, 10, 0));
}
