//! `mip_cover_ls_kernel` (default off): kernel search. Source: Angelelli, Mansini and Speranza,
//! "Kernel search: a general heuristic for the multi-dimensional knapsack problem", Computers &
//! Operations Research 37(11) (2010) 2017-2026: a kernel of promising columns from the LP
//! relaxation, the other columns sorted into buckets, and a sequence of restricted sub-MIPs over
//! the kernel plus one bucket, each with the incumbent as its cutoff.
//!
//! The LP relaxation comes from `submip::relaxation`, the sub-MIPs from `submip::restricted`.
//!
//! Steps (the paper's scheme, applied to the covering class):
//!
//! 1. Solve the LP relaxation. The initial kernel is the LP support (the columns with a positive
//!    value), as in the paper, plus the columns of the best point found so far (the greedy's).
//! 2. The other columns are sorted by reduced cost, ascending (ties: cost, then index), and cut
//!    into buckets of equal length, as the paper sorts the non-kernel items by reduced
//!    cost.
//! 3. A restricted sub-MIP over the kernel alone, then over the kernel plus each bucket in turn,
//!    with the best objective as cutoff. After each, the kernel is updated from the incumbent
//!    (the best point after the round): the bucket's columns it uses join the kernel, as in the
//!    paper; a column that joined and that the incumbent has not used for more than `KEEP`
//!    rounds leaves it again. The LP support and the first incumbent's columns never leave.
//!
//! Deviations from the paper:
//!
//! - the first incumbent's columns join the initial kernel, and every sub-MIP starts from the
//!   incumbent, so that each restricted sub-MIP contains a feasible point. The kernel update
//!   reads the incumbent, so its columns never leave the kernel and the start always lies in
//!   the next sub-MIP's allowed set;
//! - no constraint "at least one column of the bucket is chosen": `submip::restricted` only fixes
//!   columns and gives a cutoff. A sub-MIP that does not improve returns the incumbent, which
//!   adds nothing to the kernel;
//! - the rule that drops a joined column after `KEEP` rounds unused is ours, not the paper's;
//! - the bucket length is `max(kernel size, ceil(rest / MAX_BUCKETS), MIN_BUCKET)` instead of a
//!   tuned constant: at most `MAX_BUCKETS` rounds, and a model of up to `MIN_BUCKET` columns
//!   gets one sub-MIP over everything;
//! - one pass over the buckets, each sub-MIP capped by `NODES` nodes and a `SHARE` of the
//!   seconds left, and the whole search by the work budget.
//!
//! With `Run::kernel_pay` (`mip_cover_ls_kernel_pay`, default off) the sub-MIPs run only when they
//! can pay for themselves:
//!
//! - **Bound stop.** The LP value, rounded up when every cost is integral, is a lower bound on
//!   the optimum. Once the incumbent meets it nothing is left to gain and the search stops: the
//!   stop rule of Caprara, Fischetti and Toth, "A heuristic method for the set covering
//!   problem", Operations Research 47(5) (1999) 730-743, with the LP bound in place of their
//!   Lagrangian one.
//! - **Gap gate** (ours). A sub-MIP costs seconds whatever it finds, and what it can gain is at
//!   most the gap between the incumbent and that bound. A sub-MIP runs only when there is no
//!   incumbent or the gap is above `PAY_GAP` of the incumbent: checked before the LP against the
//!   Lagrangian bound of `lagr.rs` when there is one (so a small gap costs no LP), after it
//!   against the LP bound, and again after every round. On set covering the earlier methods end
//!   a few percent above the LP bound (3 to 27 % on the OR-Library scp sets and the rail
//!   models), branching closes that gap faster than the sub-MIPs do, and the sub-MIPs cost up to
//!   their whole time share; on set partitioning they often end far above it or find no point at
//!   all (70 % on sppnw03, none on sppnw04), where the sub-MIPs pay until they reach a point
//!   close to the bound.
//!
//! Determinism: the LP, the order and the node caps are deterministic. Under a time limit a
//! sub-MIP may stop at its `SHARE` of the seconds left before its node cap, and then the result
//! depends on the clock.

use super::submip::{self, Sub};
use super::{Run, Sink, State};
use crate::prelude::*;

/// Most buckets (rounds after the first sub-MIP over the kernel alone).
const MAX_BUCKETS: usize = 10;
/// Smallest bucket length.
const MIN_BUCKET: usize = 50;
/// Node cap of one sub-MIP.
const NODES: HighsInt = 500;
/// Share of the seconds left that one sub-MIP may use.
const SHARE: f64 = 0.25;
/// Rounds a column that joined the kernel stays without the incumbent using it.
const KEEP: u32 = 2;
/// With `Run::stall` (`mip_cover_ls_stall`, ours): stop after this many rounds in a row that did
/// not improve the incumbent (the first round, over the kernel alone, counts as one).
const STALL_ROUNDS: u32 = 3;
/// A positive LP value.
const SUPPORT: f64 = 1e-9;
/// With `Run::kernel_pay` (ours): the sub-MIPs run only when the incumbent is more than this
/// share of itself above the LP bound (or there is none).
const PAY_GAP: f64 = 0.5;

/// The LP value `obj` as a lower bound on the instance's optimum: rounded up when every cost is
/// integral (then every point has an integral objective), after a small tolerance for the LP's.
fn lp_bound(cost: &[f64], obj: f64) -> f64 {
    let b = obj - 1e-6 * obj.abs().max(1.0);
    if cost.iter().all(|w| w.fract() == 0.0) {
        b.ceil()
    } else {
        b
    }
}

/// With `mip_cover_ls_kernel_pay`: whether a sub-MIP may still gain something worth its cost,
/// given the incumbent `best` (`+inf`: none) and the bound.
fn pays(best: f64, bound: f64) -> bool {
    !best.is_finite() || best - bound > PAY_GAP * best.abs().max(bound.abs())
}

/// With `mip_cover_ls_kernel_pay`: the stop reason when no sub-MIP pays any more, else `None`.
fn paid(best: f64, bound: f64) -> Option<&'static str> {
    if pays(best, bound) {
        None
    } else if best <= bound {
        Some("kernel bound")
    } else {
        Some("kernel gap")
    }
}

/// Runs the kernel search.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    let cv = r.cv;
    let n = cv.n;
    if r.kernel_pay && r.lb.is_finite() {
        r.spend(n as u64);
        if let Some(why) = paid(r.best_obj(), lp_bound(&cv.cost, r.lb)) {
            r.stop = why;
            return;
        }
    }
    let s0 = r.work.seconds_left();
    let lp = match submip::relaxation(r) {
        Some(lp) if lp.col_dual.len() == n => lp,
        _ => {
            r.stop = "kernel no LP";
            return;
        }
    };
    r.stop = "kernel";
    let s1 = r.work.seconds_left();
    r.notes.push(format!("klp {:.3} s obj {}", s0 - s1, lp.obj));
    let bound = if r.kernel_pay {
        r.spend(n as u64);
        lp_bound(&cv.cost, lp.obj)
    } else {
        f64::NEG_INFINITY
    };
    if r.kernel_pay
        && let Some(why) = paid(r.best_obj(), bound)
    {
        r.stop = why;
        return;
    }
    // permanent kernel members: the LP support and the incumbent's columns
    let mut core: Vec<bool> = (0..n).map(|j| lp.x[j] > SUPPORT).collect();
    if let Some(b) = &r.best {
        for j in 0..n {
            core[j] |= b.x[j];
        }
    }
    let mut kernel = core.clone();
    let mut joined = vec![0u32; n];
    let mut rest: Vec<usize> = (0..n)
        .filter(|&j| !core[j] && cv.fixed[j].is_none())
        .collect();
    rest.sort_by(|&a, &b| {
        lp.col_dual[a]
            .total_cmp(&lp.col_dual[b])
            .then(cv.cost[a].total_cmp(&cv.cost[b]))
            .then(a.cmp(&b))
    });
    r.spend((n + rest.len()) as u64);
    let size = kernel.iter().filter(|&&k| k).count();
    let len = size.max(rest.len().div_ceil(MAX_BUCKETS)).max(MIN_BUCKET);
    let buckets: Vec<&[usize]> = rest.chunks(len).collect();
    // round 0: the kernel alone, then one round per bucket
    let mut idle = 0u32;
    for round in 0..=buckets.len() {
        if r.exhausted() {
            return;
        }
        let bucket: &[usize] = if round == 0 { &[] } else { buckets[round - 1] };
        let mut allowed = kernel.clone();
        for &j in bucket {
            allowed[j] = true;
        }
        // the start (the incumbent) lies in the allowed set
        let inside = |b: &State| (0..n).all(|j| !b.x[j] || allowed[j] || cv.fixed[j].is_some());
        debug_assert!(r.best.as_ref().is_none_or(inside));
        r.spend(n as u64);
        let (sa, na) = (
            r.work.seconds_left(),
            allowed.iter().filter(|&&a| a).count(),
        );
        let sub = submip::restricted(r, &allowed, NODES, SHARE);
        r.notes.push(format!(
            "k{round} {na} cols {:.3} s {}",
            sa - r.work.seconds_left(),
            match &sub {
                Sub::Done(Some(x)) => format!("{}", (0..n).map(|j| cv.cost[j] * x[j]).sum::<f64>()),
                Sub::Done(None) => "none".into(),
                Sub::Failed => "failed".into(),
                Sub::Skipped => "skipped".into(),
            }
        ));
        let x = match sub {
            Sub::Done(Some(x)) => x,
            Sub::Done(None) | Sub::Failed => {
                idle += 1;
                if r.stall && idle >= STALL_ROUNDS {
                    r.stop = "kernel stall";
                    return;
                }
                continue;
            }
            Sub::Skipped => {
                r.stop = "kernel skipped";
                return;
            }
        };
        let st = State::from_point(cv, &x);
        if r.offer(&st, sink) {
            idle = 0;
        } else {
            idle += 1;
            if r.stall && idle >= STALL_ROUNDS {
                r.stop = "kernel stall";
                return;
            }
        }
        if r.kernel_pay
            && let Some(why) = paid(r.best_obj(), bound)
        {
            r.stop = why;
            return;
        }
        if let Some(inc) = &r.best {
            update(&mut kernel, &core, &mut joined, bucket, &inc.x);
        }
        r.spend(n as u64);
    }
}

/// The kernel update after a round, from the incumbent `inc`: the bucket's columns it uses join
/// the kernel; a column that joined and that it has not used for more than `KEEP` rounds leaves.
/// The `core` columns never leave.
fn update(kernel: &mut [bool], core: &[bool], joined: &mut [u32], bucket: &[usize], inc: &[bool]) {
    for &j in bucket {
        kernel[j] |= inc[j];
    }
    for j in 0..kernel.len() {
        if !kernel[j] || core[j] {
            continue;
        }
        if inc[j] {
            joined[j] = 0;
        } else {
            joined[j] += 1;
            if joined[j] > KEEP {
                kernel[j] = false;
                joined[j] = 0;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Cfg, Run, State, Work, detect, greedy, methods};
    use super::{KEEP, lp_bound, pays, update};
    use crate::mip::prod_ls::test_util::Mb;
    use crate::mip::prod_ls::view::ModelView;

    const INF: f64 = f64::INFINITY;

    fn kernel_only() -> Cfg {
        Cfg {
            on: true,
            work: 1e9,
            kernel: true,
            ..Cfg::default()
        }
    }

    fn model(cost: &[f64], rows: &[Vec<usize>], rlo: f64, rup: f64) -> ModelView {
        let mut m = Mb::new();
        for &c in cost {
            m.bin(c);
        }
        for r in rows {
            let e: Vec<_> = r.iter().map(|&j| (j, 1.0)).collect();
            m.row(&e, rlo, rup);
        }
        m.view()
    }

    fn check(v: &ModelView, x: &[f64]) {
        for j in 0..v.n {
            assert!(x[j] == 0.0 || x[j] == 1.0);
        }
        for r in 0..v.m {
            let act: f64 = (v.ars[r]..v.ars[r + 1]).map(|k| x[v.ari[k]]).sum();
            assert!(act >= v.rlo[r] - 1e-9 && act <= v.rup[r] + 1e-9, "row {r}");
        }
    }

    fn optimum(v: &ModelView) -> f64 {
        let mut best = INF;
        for mask in 0u32..(1 << v.n) {
            let x: Vec<f64> = (0..v.n).map(|j| f64::from((mask >> j) & 1)).collect();
            let ok = (0..v.m).all(|r| {
                let act: f64 = (v.ars[r]..v.ars[r + 1]).map(|k| x[v.ari[k]]).sum();
                act >= v.rlo[r] - 1e-9 && act <= v.rup[r] + 1e-9
            });
            if ok {
                best = best.min((0..v.n).map(|j| v.cost[j] * x[j]).sum());
            }
        }
        best
    }

    /// Runs the kernel methods; returns the best objective and the points offered. Checks every
    /// point against every row, its objective against a recount, and the best state against a
    /// full recount of its row counts and violation.
    fn go(v: &ModelView, cfg: &Cfg) -> (f64, Vec<f64>) {
        go_stop(v, cfg).0
    }

    fn go_stop(v: &ModelView, cfg: &Cfg) -> ((f64, Vec<f64>), &'static str) {
        let cv = detect::detect(v, false).expect("admitted");
        let mut r = Run::new(&cv, Work::new(cfg.work, None), 1);
        let mut objs = vec![];
        let mut sink = |x: &[f64], o: f64| {
            check(v, x);
            let recount: f64 = (0..v.n).map(|j| v.cost[j] * x[j]).sum();
            assert!((o - recount).abs() < 1e-9, "{o} vs {recount}");
            assert!(objs.last().is_none_or(|&p| o < p), "must improve");
            objs.push(o);
            true
        };
        methods(&mut r, cfg, &mut sink);
        if let Some(b) = &r.best {
            let full = State::from_x(&cv, b.x.clone());
            assert_eq!((&b.cov, b.viol), (&full.cov, full.viol));
            assert!((b.obj - full.obj).abs() < 1e-9);
        }
        ((r.best_obj(), objs), r.stop)
    }

    fn scp12() -> ModelView {
        let cost = [3.0, 2.0, 4.0, 1.0, 5.0, 2.0, 3.0, 6.0, 2.0, 4.0, 3.0, 7.0];
        let rows: Vec<Vec<usize>> = vec![
            vec![0, 3, 7],
            vec![0, 1, 8],
            vec![1, 4, 11],
            vec![2, 3, 9],
            vec![2, 5, 10],
            vec![4, 6, 11],
            vec![5, 7, 8],
            vec![6, 9, 10],
            vec![0, 6, 11],
            vec![1, 5, 9],
        ];
        model(&cost, &rows, 1.0, INF)
    }

    /// 120 columns over 30 rows with a deterministic generator: several buckets.
    fn scp120(rlo: f64, rup: f64) -> ModelView {
        let mut s = 12345u64;
        let mut next = |m: u64| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 33) % m
        };
        let (n, m) = (120usize, 30usize);
        let mut rows: Vec<Vec<usize>> = vec![vec![]; m];
        let mut cost = vec![];
        for j in 0..n {
            let k = 2 + next(4) as usize;
            let mut cnt = 0;
            while cnt < k {
                let i = next(m as u64) as usize;
                if !rows[i].contains(&j) {
                    rows[i].push(j);
                    cnt += 1;
                }
            }
            cost.push((3 * k) as f64 + next(10) as f64);
        }
        model(&cost, &rows, rlo, rup)
    }

    #[test]
    fn small_scp_reaches_the_enumerated_optimum() {
        let v = scp12();
        let (best, objs) = go(&v, &kernel_only());
        assert!(!objs.is_empty());
        assert!((best - optimum(&v)).abs() < 1e-6, "{best}");
    }

    #[test]
    fn many_buckets_never_break_a_row_and_never_lose_the_greedy() {
        let v = scp120(1.0, INF);
        let cv = detect::detect(&v, false).unwrap();
        let mut gr = Run::new(&cv, Work::new(1e9, None), 1);
        greedy::run(&mut gr, &mut |_: &[f64], _: f64| true);
        let (best, objs) = go(&v, &kernel_only());
        assert!(best.is_finite() && !objs.is_empty());
        assert!(best <= gr.best_obj() + 1e-9, "{best} vs {}", gr.best_obj());
    }

    #[test]
    fn multicover_rows_are_respected() {
        let v = scp120(2.0, INF);
        let (best, _) = go(&v, &kernel_only());
        assert!(best.is_finite());
    }

    #[test]
    fn deterministic() {
        let v = scp120(1.0, INF);
        let a = go(&v, &kernel_only());
        let b = go(&v, &kernel_only());
        assert_eq!(a.0.to_bits(), b.0.to_bits());
        assert_eq!(a.1, b.1);
    }

    #[test]
    fn no_work_no_points() {
        let v = scp12();
        let cfg = Cfg {
            work: 0.0,
            ..kernel_only()
        };
        let (best, objs) = go(&v, &cfg);
        assert!(best.is_infinite() && objs.is_empty());
    }

    #[test]
    fn set_partitioning_points_never_over_cover() {
        let v = scp120(1.0, 1.0);
        let cv = detect::detect(&v, false);
        // a random partition model is mostly infeasible: whatever is submitted must satisfy
        // every row (checked by the sink); nothing submitted is fine
        if cv.is_ok() {
            let (best, objs) = go(&v, &kernel_only());
            assert_eq!(best.is_finite(), !objs.is_empty());
        }
    }

    #[test]
    fn rescues_a_partition_the_greedy_misses() {
        // the greedy picks a first (ratio 1/2) and blocks b, row 2's only column; the LP
        // support {b, c} is the partition
        let mut m = Mb::new();
        let a = m.bin(1.0);
        let b = m.bin(3.0);
        let c = m.bin(3.0);
        m.row(&[(a, 1.0), (c, 1.0)], 1.0, 1.0);
        m.row(&[(a, 1.0), (b, 1.0)], 1.0, 1.0);
        m.row(&[(b, 1.0)], 1.0, 1.0);
        let v = m.view();
        let (best, objs) = go(&v, &kernel_only());
        assert_eq!(objs, vec![6.0]);
        assert_eq!(best, 6.0);
    }

    #[test]
    fn the_stop_reason_names_the_kernel() {
        let (_, stop) = go_stop(&scp12(), &kernel_only());
        assert_eq!(stop, "kernel");
    }

    fn paying() -> Cfg {
        Cfg {
            kernel_pay: true,
            ..kernel_only()
        }
    }

    #[test]
    fn the_lp_bound_rounds_up_only_for_integral_costs() {
        assert_eq!(lp_bound(&[1.0, 2.0], 3.2), 4.0);
        // the tolerance keeps an LP value a hair above an integer at that integer
        assert_eq!(lp_bound(&[1.0, 2.0], 3.0 + 1e-9), 3.0);
        let b = lp_bound(&[1.5, 2.0], 3.2);
        assert!(b < 3.2 && b > 3.19, "{b}");
    }

    #[test]
    fn the_gate_pays_only_without_an_incumbent_or_on_a_large_gap() {
        assert!(pays(f64::INFINITY, 10.0));
        assert!(pays(100.0, 40.0));
        assert!(!pays(100.0, 60.0));
        assert!(!pays(10.0, 10.0));
        assert!(!pays(0.0, 0.0));
    }

    #[test]
    fn the_gate_pays_only_above_twice_the_bound() {
        // the documented rule (option description, AGENTS.md): the gap must exceed half of the
        // incumbent, so an incumbent 50 % above the bound does not pay, and one just above twice
        // the bound does
        assert!(!pays(150.0, 100.0));
        assert!(!pays(200.0, 100.0));
        assert!(pays(201.0, 100.0));
        // sppnw04 with the wls point of seed 1 (32312) against the LP bound 16311: just under
        assert!(!pays(32312.0, lp_bound(&[1.0], 16310.666666666668)));
    }

    #[test]
    fn with_the_gate_an_incumbent_at_the_bound_stops_the_search() {
        // three disjoint rows, each with a cheap and a dear column: the greedy's cover is the
        // LP optimum, so no sub-MIP can gain anything
        let v = model(
            &[1.0, 5.0, 2.0, 6.0, 3.0, 7.0],
            &[vec![0, 1], vec![2, 3], vec![4, 5]],
            1.0,
            INF,
        );
        let ((best, objs), stop) = go_stop(&v, &paying());
        assert_eq!(best, 6.0);
        assert_eq!(objs, vec![6.0]);
        assert_eq!(stop, "kernel bound");
    }

    #[test]
    fn with_the_gate_a_small_gap_skips_the_sub_mips() {
        // the greedy's cover is within PAY_GAP of the LP bound: the gate stops before any
        // sub-MIP, so only the greedy's point is offered
        let v = scp120(1.0, INF);
        let ((best, objs), stop) = go_stop(&v, &paying());
        assert_eq!(objs.len(), 1, "{objs:?}");
        assert_eq!(stop, "kernel gap");
        assert!(best.is_finite());
    }

    #[test]
    fn with_the_gate_a_missing_incumbent_still_runs_the_sub_mips() {
        // the partition the greedy misses (see `rescues_a_partition_the_greedy_misses`)
        let mut m = Mb::new();
        let a = m.bin(1.0);
        let b = m.bin(3.0);
        let c = m.bin(3.0);
        m.row(&[(a, 1.0), (c, 1.0)], 1.0, 1.0);
        m.row(&[(a, 1.0), (b, 1.0)], 1.0, 1.0);
        m.row(&[(b, 1.0)], 1.0, 1.0);
        let v = m.view();
        let ((best, objs), stop) = go_stop(&v, &paying());
        assert_eq!(objs, vec![6.0]);
        assert_eq!(best, 6.0);
        assert_eq!(stop, "kernel bound");
    }

    #[test]
    fn with_the_gate_a_lagrangian_bound_at_the_incumbent_skips_the_lp() {
        let v = scp120(1.0, INF);
        let cv = detect::detect(&v, false).unwrap();
        let mut r = Run::new(&cv, Work::new(1e9, None), 1);
        greedy::run(&mut r, &mut |_: &[f64], _: f64| true);
        assert!(r.best_obj().is_finite());
        r.kernel_pay = true;
        r.lb = r.best_obj();
        let used = r.work.used;
        super::run(&mut r, &mut |_: &[f64], _: f64| panic!("nothing to offer"));
        assert_eq!(r.stop, "kernel bound");
        // no LP was solved: only the gate's pass over the costs was charged
        assert!(r.notes.is_empty(), "{:?}", r.notes);
        assert_eq!(r.work.used - used, cv.n as u64);
    }

    #[test]
    fn the_incumbent_never_leaves_the_kernel() {
        // columns 0 (core), 1 (joined, used by the incumbent), 2 (joined, unused), 3 (bucket)
        let core = [true, false, false, false];
        let mut kernel = [true, true, true, false];
        let mut joined = [0u32; 4];
        let inc = [true, true, false, false];
        for round in 1..=10u32 {
            update(&mut kernel, &core, &mut joined, &[3], &inc);
            assert!(kernel[0] && kernel[1], "round {round}");
            assert_eq!(kernel[2], round <= KEEP, "round {round}");
            assert!(!kernel[3]);
        }
        // a bucket column the incumbent uses joins
        let inc = [true, true, false, true];
        update(&mut kernel, &core, &mut joined, &[3], &inc);
        assert!(kernel[3] && joined[3] == 0);
    }
}
