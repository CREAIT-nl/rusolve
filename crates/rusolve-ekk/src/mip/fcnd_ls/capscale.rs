//! `mip_fcnd_ls_capscale` (default off): capacity scaling. Source: Katayama, Chen and Kubo, "A
//! capacity scaling heuristic for the multicommodity capacitated network design problem",
//! Journal of Computational and Applied Mathematics 232 (2009) 90-101. The paper adjusts the
//! arc capacities of the LP relaxation to the flow volumes found, iteratively, and finishes
//! with a restricted search over the surviving arcs (a restricted branch-and-bound in
//! Katayama, "A combined fast greedy heuristic for the capacitated multicommodity network design
//! problem", Journal of the Operational Research Society 70 (2019) 1983-1996).
//!
//! Deviations, stated plainly: only the abstract and bibliographic record of the paper were
//! available when this was written, not its text. The abstract has each arc's capacity depend
//! on the flow on it; the smoothed rule `u' = lambda u + (1 - lambda) flow`, the value
//! `LAMBDA`, the settling test, the round cap and the restricted MIP's limits are ours, not
//! taken from the paper. The paper's column and row generation (path formulation) is not used:
//! the arc LP is solved directly.
//!
//! The scaled LP. Design `d` has a level `l` in `(0, 1]`, its scaled capacity `u' = l u` in
//! every one of its linking rows. With `y' = y l` as the design column, each linking row keeps
//! its coefficient `u` and the column's bounds become `[0, l]`, while its cost becomes
//! `f / l`: the LP relaxation with the capacity of the design cut to `l u`, in which a unit of
//! flow pays `f / (l u)`. The true design value is `y = y' / l`. Each round solves that LP
//! and offers its flows as a MIP point (flows of the scaled LP respect `u' <= u`, so they are
//! feasible with the design open). Then every live design's capacity moves toward its flow:
//! `l <- lambda l + (1 - lambda) y'`. A design with `y` at 0 and no flow (at 1) in two
//! consecutive rounds is fixed closed (open at full capacity, cost zero from then on). The
//! rounds end when every live design has `y` at 0 or 1, when no level moves, or after
//! `MAX_ROUNDS`.
//!
//! The pattern of the last LP gets its cheapest flows (`Run::complete`), and then a restricted
//! MIP over the surviving designs (every design not fixed closed) runs with a small node,
//! work and time cap, always from a start (the best pooled point that fits, else the last
//! scaled point): the MIP's work cap only applies once it holds a point. Its point goes through
//! `Run::offer` and `Run::complete`. The restricted MIP's work is bounded by its own caps and is
//! not counted against `mip_fcnd_ls_work` (simplex iterations of the flow LP); its clock share
//! is half the time left to the heuristic. The LP is left with true costs, zero cost on the
//! design columns and original bounds.

use super::flow::Solve;
use super::{Run, Sink};
use crate::lp_data::highs_run::Highs;
use crate::prelude::*;

/// Weight of the old capacity in the scaling rule.
const LAMBDA: f64 = 0.5;
/// Rounds at most.
const MAX_ROUNDS: usize = 40;
/// A design value within this of 0 or 1 counts as settled.
const SETTLE: f64 = 1e-6;
/// Smallest level (keeps `f / l` finite).
const MIN_LEVEL: f64 = 1e-4;
/// Limits of the restricted MIP: nodes, work units of the MIP's deterministic counter, seconds
/// (a backstop).
const SUB_NODES: HighsInt = 300;
const SUB_WORK: u64 = 50_000_000;
const SUB_SECONDS: f64 = 30.0;

#[derive(Clone, Copy, PartialEq)]
enum State {
    Live,
    Closed,
    Open,
}

/// Runs capacity scaling, then the restricted MIP over the designs it left.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    let Some(sc) = scale(r, sink) else {
        return;
    };
    if r.lp.exhausted() {
        return;
    }
    let start = start_for(r, &sc);
    restricted_mip(r, &sc.survive, start.as_deref(), sink);
}

/// What the scaling rounds leave for the restricted MIP.
struct Scaled {
    /// Per design: not fixed closed by the rounds.
    survive: Vec<bool>,
    /// The MIP point of the last scaled LP (its open designs all survive).
    last: Option<Vec<f64>>,
}

/// The scaling rounds; `None` when no design is free. The pattern of the last LP gets its
/// cheapest flows (`Run::complete`), and the LP is left with true costs, zero cost on the
/// design columns and original bounds.
fn scale(r: &mut Run, sink: &mut Sink) -> Option<Scaled> {
    let fc = r.fc;
    let nd = fc.designs.len();
    let live: Vec<usize> = (0..nd).filter(|&d| fc.designs[d].fixed.is_none()).collect();
    if live.is_empty() {
        return None;
    }
    r.lp.restore_costs(fc);
    let mut level = vec![1.0f64; nd];
    let mut state = vec![State::Live; nd];
    let mut zero_run = vec![0u8; nd];
    let mut one_run = vec![0u8; nd];
    let cols: Vec<usize> = live.iter().map(|&d| fc.designs[d].col).collect();
    let mut last: Option<Vec<f64>> = None;
    r.stop = "round cap";
    for _ in 0..MAX_ROUNDS {
        let costs: Vec<f64> = live
            .iter()
            .map(|&d| match state[d] {
                State::Live => fc.designs[d].cost / level[d],
                _ => 0.0,
            })
            .collect();
        r.lp.set_costs(&cols, &costs);
        for &d in &live {
            let col = fc.designs[d].col;
            match state[d] {
                State::Live => r.lp.set_bounds(col, 0.0, level[d]),
                State::Closed => r.lp.set_bounds(col, 0.0, 0.0),
                State::Open => r.lp.set_bounds(col, 1.0, 1.0),
            }
        }
        let s = r.lp.solve();
        if s != Solve::Optimal {
            r.stop = super::slope::stop_reason(r, s);
            break;
        }
        let x = r.lp.x().to_vec();
        r.offer(&x, sink);
        let mut integral = true;
        let mut moved = false;
        for &d in &live {
            if state[d] != State::Live {
                continue;
            }
            let yp = x[fc.designs[d].col].clamp(0.0, level[d]);
            let y = yp / level[d];
            // a design counts as at zero only when none of its linking rows carries flow (the
            // test `Run::pattern` opens designs by), so a design closed here is closed in the
            // pattern too and never cuts a flow the last point used
            let at0 = y <= SETTLE && !fc.needs_open(d, &x);
            let at1 = y >= 1.0 - SETTLE;
            zero_run[d] = if at0 { zero_run[d] + 1 } else { 0 };
            one_run[d] = if at1 { one_run[d] + 1 } else { 0 };
            if zero_run[d] >= 2 {
                state[d] = State::Closed;
                continue;
            }
            if one_run[d] >= 2 {
                state[d] = State::Open;
                continue;
            }
            if !(at0 || at1) {
                integral = false;
            }
            let new = (LAMBDA * level[d] + (1.0 - LAMBDA) * yp).clamp(MIN_LEVEL, level[d]);
            if level[d] - new > 1e-9 {
                moved = true;
            }
            level[d] = new;
        }
        last = Some(x);
        if integral {
            r.stop = "integral";
            break;
        }
        if !moved {
            r.stop = "levels settled";
            break;
        }
    }
    // leave the LP as found: zero design costs, true flow costs, original bounds
    let zeros = vec![0.0; cols.len()];
    r.lp.set_costs(&cols, &zeros);
    r.lp.restore_costs(fc);
    r.lp.reset_bounds();
    let last = last.map(|x| r.pattern(&x));
    if let Some(p) = &last {
        r.complete(&p.open, sink);
    }
    Some(Scaled {
        survive: (0..nd).map(|d| state[d] != State::Closed).collect(),
        last: last.map(|p| p.x),
    })
}

/// The start of the restricted MIP: the best pooled point whose open designs all survive, else
/// the point of the last scaled LP. Without a start the MIP's work cap does not apply (it stops
/// a search only once it holds a point), and the clock alone would end the search.
fn start_for(r: &Run, sc: &Scaled) -> Option<Vec<f64>> {
    let fits = |open: &[bool]| open.iter().zip(&sc.survive).all(|(&o, &s)| !o || s);
    r.pool
        .iter()
        .find(|p| fits(&p.open))
        .map(|p| p.x.clone())
        .or_else(|| sc.last.clone())
}

/// The restricted MIP: the model with every design not in `survive` closed, solved from `start`
/// with small node, work and time caps; its point goes to `Run::offer` and its pattern to
/// `Run::complete`. Returns the point.
fn restricted_mip(
    r: &mut Run,
    survive: &[bool],
    start: Option<&[f64]>,
    sink: &mut Sink,
) -> Option<Vec<f64>> {
    let fc = r.fc;
    let secs = (0.5 * r.lp.seconds_left()).min(SUB_SECONDS);
    if secs < 0.05 {
        return None;
    }
    let mut sub = r.lp.lp().clone();
    sub.integrality_ = vec![HighsVarType::kContinuous; fc.n];
    for j in 0..fc.n {
        sub.col_cost_[j] = r.lp.true_cost(j);
    }
    for (d, des) in fc.designs.iter().enumerate() {
        let (lo, up, int) = match des.fixed {
            Some(v) => (f64::from(v as u8), f64::from(v as u8), false),
            None if survive[d] => (0.0, 1.0, true),
            None => (0.0, 0.0, false),
        };
        sub.col_lower_[des.col] = lo;
        sub.col_upper_[des.col] = up;
        if int {
            sub.integrality_[des.col] = HighsVarType::kInteger;
        }
    }
    // default options: every `mip_fcnd_ls*` lever is off there, so the sub-MIP never runs this
    // heuristic again
    let mut o = HighsOptions::default();
    o.output_flag = false;
    o.log_to_console = false;
    o.sync_log_options();
    o.threads = 1;
    o.time_limit = secs;
    o.mip_rel_gap = 0.01;
    o.mip_max_nodes = SUB_NODES;
    let mut h = Highs::with_options(o);
    h.mip_work_limit_ = Some(SUB_WORK);
    if h.pass_model(sub) == HighsStatus::kError {
        return None;
    }
    if let Some(s) = start {
        let sol = HighsSolution {
            col_value: s.to_vec(),
            ..HighsSolution::default()
        };
        h.set_solution(&sol);
    }
    h.run();
    if h.get_info().primal_solution_status == kSolutionStatusFeasible
        && h.get_solution().col_value.len() == fc.n
    {
        let x = h.get_solution().col_value.clone();
        r.offer(&x, sink);
        let open = r.pattern(&x).open;
        r.complete(&open, sink);
        return Some(x);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::super::detect;
    use super::super::flow::FlowLp;
    use super::*;
    use crate::mip::prod_ls::test_util::Mb;
    use crate::mip::prod_ls::view::ModelView;

    const INF: f64 = f64::INFINITY;
    /// Arcs `(tail, head, unit cost, capacity, fixed cost)`.
    type Arc = (usize, usize, f64, f64, f64);

    fn mcnd(nodes: usize, arcs: &[Arc], coms: &[(usize, usize, f64)]) -> ModelView {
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
        }
        b.view()
    }

    fn fcnf6() -> ModelView {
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
        mcnd(6, &arcs, &[(0, 5, 20.0)])
    }

    fn mcnd4() -> ModelView {
        let arcs: [Arc; 6] = [
            (0, 1, 2.0, 12.0, 30.0),
            (0, 2, 3.0, 15.0, 20.0),
            (1, 2, 1.0, 8.0, 10.0),
            (1, 3, 2.0, 10.0, 35.0),
            (2, 3, 1.0, 14.0, 25.0),
            (2, 1, 1.0, 8.0, 10.0),
        ];
        mcnd(4, &arcs, &[(0, 3, 10.0), (1, 3, 6.0)])
    }

    fn check(v: &ModelView, x: &[f64]) {
        let tol = 1e-6;
        for j in 0..v.n {
            assert!(x[j] >= v.col_lower[j] - tol && x[j] <= v.col_upper[j] + tol);
            assert!(!v.integer[j] || (x[j] - x[j].round()).abs() <= tol);
        }
        for r in 0..v.m {
            let act: f64 = (v.ars[r]..v.ars[r + 1])
                .map(|k| v.arv[k] * x[v.ari[k]])
                .sum();
            assert!(act >= v.rlo[r] - tol && act <= v.rup[r] + tol, "row {r}");
        }
    }

    /// Runs capacity scaling alone; returns the best objective and the offered objectives.
    fn scaled(v: &ModelView) -> (f64, Vec<f64>) {
        let fc = detect::detect(v).expect("admitted");
        let lp = FlowLp::new(v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        let mut seq = Vec::new();
        let mut sink = |x: &[f64], obj: f64| {
            check(v, x);
            seq.push(obj);
            true
        };
        run(&mut r, &mut sink);
        assert!(r.best_obj().is_finite(), "no point, stop {}", r.stop);
        // the sink sees only improving points: the pool's points (later starts) are checked too
        for p in &r.pool {
            check(v, &p.x);
        }
        (r.best_obj(), seq)
    }

    /// The scaling rounds alone, with every point they offer (improving or not) checked.
    fn rounds(v: &ModelView) -> (Vec<f64>, Vec<bool>, Option<Vec<f64>>, &'static str) {
        let fc = detect::detect(v).expect("admitted");
        let lp = FlowLp::new(v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        let mut seq = Vec::new();
        let mut sink = |x: &[f64], obj: f64| {
            check(v, x);
            seq.push(obj);
            true
        };
        let sc = scale(&mut r, &mut sink).expect("free designs");
        for p in &r.pool {
            check(v, &p.x);
        }
        if let Some(x) = &sc.last {
            check(v, x);
        }
        (seq, sc.survive, sc.last, r.stop)
    }

    /// The optimum by enumeration of the design patterns.
    fn optimum(v: &ModelView) -> f64 {
        let fc = detect::detect(v).unwrap();
        let mut lp = FlowLp::new(v, &fc, 1e9);
        lp.restore_costs(&fc);
        let mut best = INF;
        for mask in 0u32..(1 << fc.designs.len()) {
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

    #[test]
    fn finds_the_optimum_of_the_fixed_charge_flow_and_is_deterministic() {
        let v = fcnf6();
        let opt = optimum(&v);
        let (best, seq) = scaled(&v);
        assert!(best >= opt - 1e-6);
        assert!(
            (best - opt).abs() < 1e-6,
            "capacity scaling {best}, optimum {opt}"
        );
        assert_eq!(scaled(&v).1, seq);
    }

    #[test]
    fn two_commodity_design_is_feasible_and_near_optimal() {
        let v = mcnd4();
        let opt = optimum(&v);
        let (best, seq) = scaled(&v);
        assert!(best >= opt - 1e-6);
        assert!(best <= 1.10 * opt, "capacity scaling {best}, optimum {opt}");
        assert_eq!(scaled(&v).1, seq);
    }

    #[test]
    fn leaves_the_lp_as_it_found_it() {
        let v = fcnf6();
        let fc = detect::detect(&v).unwrap();
        let lp = FlowLp::new(&v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        run(&mut r, &mut |_: &[f64], _: f64| true);
        for des in &fc.designs {
            assert_eq!(r.lp.bounds(des.col), (1.0, 1.0));
            assert_eq!(r.lp.cost(des.col), 0.0);
        }
        for j in 0..fc.n {
            if fc.design_of[j] == detect::NONE {
                assert_eq!(r.lp.cost(j), r.lp.true_cost(j));
            }
        }
    }

    /// Regression: a design was closed on `y <= 1e-6` alone, so a design still carrying a little
    /// flow could be closed while the pattern opened it; now a closed design carries no flow, and
    /// the last point's open designs all survive.
    #[test]
    fn closed_designs_carry_no_flow_in_the_last_point() {
        for v in [fcnf6(), mcnd4()] {
            let fc = detect::detect(&v).unwrap();
            let (seq, survive, last, stop) = rounds(&v);
            assert!(!seq.is_empty(), "no point, stop {stop}");
            let x = last.expect("a last point");
            for (d, des) in fc.designs.iter().enumerate() {
                if !survive[d] {
                    assert!(!fc.needs_open(d, &x), "closed design {d} carries flow");
                    assert_eq!(x[des.col], 0.0);
                }
            }
            assert!(
                ["integral", "levels settled", "round cap"].contains(&stop),
                "stop {stop}"
            );
        }
        // a tiny demand on a wide arc: `y = 1e-7` but the arc carries flow, and the only path
        // needs it (closing it on `y` alone made the next LP infeasible); the second arc's
        // fractional design keeps the rounds going
        let v = mcnd(
            3,
            &[(0, 1, 1.0, 1e4, 10.0), (1, 2, 1.0, 10.0, 10.0)],
            &[(0, 1, 1e-3), (1, 2, 5.0)],
        );
        let (seq, survive, _, stop) = rounds(&v);
        assert!(survive[0], "the only arc was closed");
        assert_ne!(stop, "infeasible LP");
        assert!(!seq.is_empty());
    }

    /// Regression: the restricted MIP ran without a start when the best pooled point used a
    /// closed design, and its work cap applies only once it holds a point. The start now falls
    /// back to the last scaled point, which fits the surviving designs and the rows.
    #[test]
    fn the_restricted_mip_always_has_a_feasible_start() {
        let v = fcnf6();
        let fc = detect::detect(&v).unwrap();
        let lp = FlowLp::new(&v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        let sc = scale(&mut r, &mut |_: &[f64], _: f64| true).unwrap();
        // close every design the best pooled point opens that the last point does not
        let last = sc.last.clone().unwrap();
        let best = r.pool[0].clone();
        let survive: Vec<bool> = (0..fc.designs.len())
            .map(|d| last[fc.designs[d].col] > 0.5)
            .collect();
        let sc = Scaled {
            survive,
            last: Some(last.clone()),
        };
        let start = start_for(&r, &sc).expect("a start");
        check(&v, &start);
        for (d, des) in fc.designs.iter().enumerate() {
            assert!(
                sc.survive[d] || start[des.col] == 0.0,
                "start opens closed {d}"
            );
        }
        if best.open.iter().zip(&sc.survive).any(|(&o, &s)| o && !s) {
            assert_ne!(start, best.x);
        }
        // with no pooled point that fits, the last scaled point is the start
        let pool = std::mem::take(&mut r.pool);
        assert_eq!(start_for(&r, &sc), Some(last.clone()));
        r.pool = pool;
        // the restricted MIP from it keeps the closed designs closed, and is deterministic
        let mut sink = |x: &[f64], _: f64| {
            check(&v, x);
            true
        };
        let a = restricted_mip(&mut r, &sc.survive, Some(&start), &mut sink).expect("a point");
        let b = restricted_mip(&mut r, &sc.survive, Some(&start), &mut sink).expect("a point");
        assert_eq!(a, b);
        check(&v, &a);
        for (d, des) in fc.designs.iter().enumerate() {
            assert!(sc.survive[d] || a[des.col] == 0.0);
        }
    }

    /// The rounds alone, without the restricted MIP (which by itself could find the optimum of
    /// these small models and hide a broken scaling): the fixed-charge flow optimum, and the
    /// two-commodity design within 10 %, with designs closed on the way.
    #[test]
    fn the_rounds_alone_find_good_points() {
        for (v, slack) in [(fcnf6(), 1e-6), (mcnd4(), 0.10)] {
            let opt = optimum(&v);
            let (seq, survive, _, stop) = rounds(&v);
            let best = seq.iter().copied().fold(INF, f64::min);
            assert!(best >= opt - 1e-6);
            assert!(
                best <= opt * (1.0 + slack),
                "rounds {best}, optimum {opt}, stop {stop}"
            );
            assert!(survive.iter().any(|&s| !s), "no design closed");
        }
    }
}
