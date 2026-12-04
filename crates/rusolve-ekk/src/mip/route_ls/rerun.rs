//! Reruns of the routing search from new MIP incumbents (`mip_route_ls_rerun`).
//!
//! `decode` reads the routes of a MIP point by following, from each depot arc at one, the
//! arc at one out of every customer. `due` is the policy of our own that decides when an
//! incumbent the tree found is worth a rerun and with what work budget. A rerun starts SISR from
//! a complete solution instead of the savings start: ruin and recreate apply to any complete
//! solution (Christiaens and Vanden Berghe, "Slack induction by string removals for vehicle
//! routing problems", Transportation Science 54 (2020) 417-433). The start is the shorter of
//! the decoded incumbent and the best routing solution the MIP accepted in earlier runs
//! (`State`), a small elite pool in the sense of Glover, Laguna and Marti, "Fundamentals of
//! scatter search and path relinking", Control and Cybernetics 29 (2000) 653-684 (no relinking
//! path is walked). Only accepted solutions are kept: one the MIP rejected would otherwise be
//! shorter than every incumbent and replace the tree's incumbent as the start. Either start is
//! taken only when it is a valid solution of the graph detected now (`usable`): after a
//! restart the presolved model, and with it the graph, may differ from the one a kept
//! solution was found on, and the global domain may have removed arcs the incumbent uses.
//!
//! The rule of `due`, all of it a function of work counters and incumbent values:
//! - a rerun is due only when the incumbent value fell, by more than a relative `1e-9`, below
//!   `MipRunStats::routels_last_ub`, the incumbent value after the last run *including what that
//!   run submitted*; so only an improvement the tree found itself triggers one;
//! - at most `MAX_RERUNS` reruns per solve;
//! - each rerun gets `RERUN_SHARE` of the first call's budget, `min(mip_route_ls_work,
//!   WORK_PER_NODE_SQ * nodes^2)`, and the work of all runs together stays within
//!   `(1 + RERUN_TOTAL)` times that budget;
//! - a rerun the detection declines (an arc the global domain fixed to one) counts as a rerun
//!   and waits for the next new incumbent (`declined`), so the detection is not repeated at
//!   every node.

use super::WORK_PER_NODE_SQ;
use super::detect::{NONE, Routing};
use super::sisr::{Search, Sol};
use crate::mip::HighsMipSolver;
use crate::mip::mip_stats::MipRunStats;

/// Reruns per solve at most.
const MAX_RERUNS: i64 = 6;
/// Share of the first call's budget given to one rerun.
const RERUN_SHARE: f64 = 0.25;
/// Work of all reruns together, as a share of the first call's budget.
const RERUN_TOTAL: f64 = 1.0;
/// A rerun needs at least this many work units.
const MIN_WORK: f64 = 1000.0;

/// The best routing solution the MIP accepted in the runs so far, per solve (kept only with
/// `mip_route_ls_rerun` on).
#[derive(Clone, Default, Debug)]
pub struct State {
    pub(super) best: Option<Sol>,
}

/// Whether the model's arc `a` is at one in `x`.
fn on(g: &Routing, x: &[f64], a: usize) -> bool {
    let at = |c: usize| c != NONE && x.get(c).is_some_and(|&v| v > 0.5);
    at(g.col[a]) || g.vcol.get(a).is_some_and(|v| v.iter().any(|&c| at(c)))
}

/// The routes of a MIP point, or `None` when its arcs at one do not form routes from the depot
/// that cover every customer exactly once.
pub(super) fn decode(g: &Routing, x: &[f64]) -> Option<Sol> {
    let nn = g.nn;
    if x.is_empty() {
        return None;
    }
    // successor of every customer: exactly one arc at one leaves it
    let mut next = vec![NONE; nn];
    for (i, nx) in next.iter_mut().enumerate().skip(1) {
        for j in 0..nn {
            if j != i && on(g, x, i * nn + j) {
                if *nx != NONE {
                    return None;
                }
                *nx = j;
            }
        }
        if *nx == NONE {
            return None;
        }
    }
    let mut seen = vec![false; nn];
    let mut routes = Vec::new();
    for v in 1..nn {
        if !on(g, x, v) {
            continue;
        }
        let mut r = Vec::new();
        let mut c = v;
        while c != 0 {
            if seen[c] {
                return None;
            }
            seen[c] = true;
            r.push(c);
            c = next[c];
        }
        routes.push(r);
    }
    // every customer on a route: a subtour leaves its customers unseen
    if seen.iter().skip(1).any(|&s| !s) {
        return None;
    }
    Some(Sol {
        routes,
        absent: Vec::new(),
    })
}

/// The work budget of a rerun when one is due now, else `None`. Called only with
/// `mip_route_ls_rerun` on, after a first call admitted the model; `work` is
/// `mip_route_ls_work`.
pub(super) fn due(ms: &HighsMipSolver, work: f64) -> Option<f64> {
    due_at(&ms.stats_, ms.mipdata_.upper_bound, work)
}

/// `due` on the counters `s` and the incumbent value `ub`.
fn due_at(s: &MipRunStats, ub: f64, work: f64) -> Option<f64> {
    policy(
        s.routels_reruns,
        s.routels_last_ub?,
        ub,
        s.routels_nodes,
        s.routels_work,
        work,
    )
}

/// Records a rerun the detection declined: it counts against `MAX_RERUNS` and the next one
/// waits for an incumbent below `ub`, the incumbent value now.
pub(super) fn declined(s: &mut MipRunStats, ub: f64) {
    s.routels_reruns += 1;
    s.routels_last_ub = Some(ub);
}

/// The rule of `due` on plain numbers: reruns so far, the incumbent value after the last run,
/// the incumbent value now, the node count, the work of all runs so far, `mip_route_ls_work`.
fn policy(reruns: i64, last: f64, ub: f64, nodes: i64, spent: i64, work: f64) -> Option<f64> {
    // `last` may be infinite (no incumbent after the last run); `ub` never is when due
    if reruns >= MAX_RERUNS || !ub.is_finite() {
        return None;
    }
    if last.is_finite() && ub >= last - 1e-9 * (1.0 + last.abs()) {
        return None;
    }
    let nn = nodes as f64;
    let first = work.max(0.0).min(WORK_PER_NODE_SQ * nn * nn);
    let share = RERUN_SHARE * first;
    if share < MIN_WORK || spent as f64 + share > (1.0 + RERUN_TOTAL) * first {
        return None;
    }
    Some(share)
}

/// Whether `s` is a solution the search can start from on the graph detected now: its routes
/// cover every customer exactly once (a solution kept from a run on another graph may name
/// customers this one does not have), meet the route-count bounds, use only arcs the graph has
/// and pass the resource rows. Counts the propagation work of `Search::ok`.
fn usable(search: &mut Search<'_>, s: &Sol) -> bool {
    let nn = search.g().nn;
    let mut seen = vec![false; nn];
    for &c in s.routes.iter().flatten() {
        if c == 0 || c >= nn || seen[c] {
            return false;
        }
        seen[c] = true;
    }
    if seen.iter().skip(1).any(|&v| !v) || !search.complete(s) {
        return false;
    }
    s.routes
        .iter()
        .filter(|r| !r.is_empty())
        .all(|r| search.route_len(r).is_finite() && search.ok(r))
}

/// The start of a rerun: the shorter of the decoded incumbent `inc` and the saved best, each
/// only if `usable`; the savings start when neither is.
pub(super) fn start(search: &mut Search<'_>, g: &Routing, inc: &[f64], saved: Option<&Sol>) -> Sol {
    let a = decode(g, inc).filter(|s| usable(search, s));
    let b = saved.filter(|s| usable(search, s));
    match (a, b) {
        (Some(a), Some(b)) => {
            if search.distance(b) < search.distance(&a) {
                b.clone()
            } else {
                a
            }
        }
        (Some(a), None) => a,
        (None, Some(b)) => b.clone(),
        (None, None) => search.construct(),
    }
}

/// Keeps `sol`, a solution of this run the MIP accepted, when it is usable and shorter than the
/// saved one; a saved one that is not usable on this graph (found before a restart) is
/// replaced.
pub(super) fn keep(state: &mut State, search: &mut Search<'_>, sol: Sol) {
    if !usable(search, &sol) {
        return;
    }
    let better = match state.best.take() {
        Some(old) if usable(search, &old) && search.distance(&old) <= search.distance(&sol) => {
            state.best = Some(old);
            false
        }
        _ => true,
    };
    if better {
        state.best = Some(sol);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mip::prod_ls::test_util::Mb;
    use crate::mip::route_ls::detect;

    /// Five nodes, arc binaries, degree rows and MTZ rows (customers `= 1`, depot `[1, 2]`).
    fn routing() -> (Routing, Vec<Vec<usize>>) {
        let n = 5;
        let mut b = Mb::new();
        let x: Vec<Vec<usize>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        if i == j {
                            NONE
                        } else {
                            b.bin(1.0 + (i + 2 * j) as f64)
                        }
                    })
                    .collect()
            })
            .collect();
        for i in 0..n {
            let out: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[i][j], 1.0)).collect();
            let (lo, up) = if i == 0 { (1.0, 2.0) } else { (1.0, 1.0) };
            b.row(&out, lo, up);
            let inn: Vec<_> = (0..n).filter(|&j| j != i).map(|j| (x[j][i], 1.0)).collect();
            b.row(&inn, lo, up);
        }
        // Miller-Tucker-Zemlin rows, as the model needs some subtour elimination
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
                        &[(u[i], 1.0), (u[j], -1.0), (x[i][j], nf)],
                        f64::NEG_INFINITY,
                        nf - 1.0,
                    );
                }
            }
        }
        let g = detect::detect(&b.view()).expect("routing model");
        (g, x)
    }

    fn point(g: &Routing, x: &[Vec<usize>], arcs: &[(usize, usize)]) -> Vec<f64> {
        let mut p = vec![0.0; g.nn * g.nn];
        let _ = x;
        for &(i, j) in arcs {
            p[g.col[i * g.nn + j]] = 1.0;
        }
        p
    }

    #[test]
    fn policy_reruns_only_on_a_new_incumbent_within_the_budget() {
        let w = 100_000.0;
        // no improvement over the last run (equal, worse, no incumbent): none
        assert_eq!(policy(0, 50.0, 50.0, 30, 100_000, w), None);
        assert_eq!(policy(0, 50.0, 60.0, 30, 100_000, w), None);
        assert_eq!(policy(0, 50.0, f64::INFINITY, 30, 100_000, w), None);
        // improvement: a quarter of the first budget
        assert_eq!(policy(0, 50.0, 49.0, 30, 100_000, w), Some(25_000.0));
        assert_eq!(
            policy(0, f64::INFINITY, 49.0, 30, 100_000, w),
            Some(25_000.0)
        );
        // the first budget is capped per squared node count: one node caps it at 2e5, below
        // a work option of 1e6
        assert_eq!(
            policy(0, 50.0, 49.0, 1, 0, 1e6),
            Some(0.25 * WORK_PER_NODE_SQ)
        );
        assert_eq!(policy(0, 50.0, 49.0, 30, 0, 1e6), Some(0.25 * 1e6));
        // no incumbent now (an infinite value, with or without one after the last run): none
        assert_eq!(policy(0, f64::INFINITY, f64::INFINITY, 30, 0, w), None);
        // the total work of all runs stays within twice the first budget
        assert_eq!(policy(3, 50.0, 49.0, 30, 175_000, w), Some(25_000.0));
        assert_eq!(policy(4, 50.0, 49.0, 30, 190_000, w), None);
        // at most MAX_RERUNS, and not below MIN_WORK
        assert_eq!(policy(MAX_RERUNS, 50.0, 49.0, 30, 0, w), None);
        assert_eq!(policy(0, 50.0, 49.0, 30, 0, 3000.0), None);
    }

    #[test]
    fn decodes_routes() {
        let (g, x) = routing();
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]);
        let s = decode(&g, &p).expect("two routes");
        assert_eq!(s.routes, vec![vec![1, 2], vec![3, 4]]);
        assert!(s.absent.is_empty());
    }

    #[test]
    fn declines_a_point_that_is_not_routes() {
        let (g, x) = routing();
        // customer 4 has no arc out
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 0), (0, 3), (3, 4)]);
        assert!(decode(&g, &p).is_none());
        // customer 2 has two arcs out
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 0)]);
        assert!(decode(&g, &p).is_none());
        // customer 3 is on no route
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 0), (3, 4), (4, 3)]);
        assert!(decode(&g, &p).is_none());
        assert!(decode(&g, &[]).is_none());
    }

    #[test]
    fn declines_a_subtour_beside_a_route() {
        let (g, x) = routing();
        // 1-2-0 is a route, 3 and 4 form a cycle off the depot; every customer has one arc out
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 0), (3, 4), (4, 3)]);
        assert!(decode(&g, &p).is_none());
        // a cycle the depot leads into: 0-1-2-1
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 1), (3, 4), (4, 0)]);
        assert!(decode(&g, &p).is_none());
    }

    #[test]
    fn a_declined_rerun_waits_for_the_next_incumbent_and_counts() {
        let w = 100_000.0;
        let mut s = MipRunStats {
            routels_last_ub: Some(50.0),
            routels_nodes: 30,
            routels_work: 50_000,
            ..Default::default()
        };
        assert_eq!(due_at(&s, 49.0, w), Some(25_000.0));
        // the detection declined that rerun: not due again at the same incumbent
        declined(&mut s, 49.0);
        assert_eq!(due_at(&s, 49.0, w), None);
        assert_eq!(due_at(&s, 48.0, w), Some(25_000.0));
        // declines count against MAX_RERUNS, so the detection runs a bounded number of times
        for k in 0..MAX_RERUNS {
            declined(&mut s, 47.0 - k as f64);
        }
        assert_eq!(due_at(&s, 0.0, w), None);
    }

    /// Every route of `s` names customers of the graph at most once, uses arcs it has and
    /// passes the resource rows (the savings start may leave a customer absent).
    fn sound(search: &mut Search<'_>, s: &Sol) -> bool {
        let nn = search.g().nn;
        let mut seen = vec![false; nn];
        for &c in s.routes.iter().flatten().chain(&s.absent) {
            if c == 0 || c >= nn || seen[c] {
                return false;
            }
            seen[c] = true;
        }
        s.routes
            .iter()
            .all(|r| search.route_len(r).is_finite() && search.ok(r))
    }

    #[test]
    fn a_kept_solution_from_another_graph_is_not_a_start() {
        let (g, x) = routing();
        let mut search = Search::new(&g, 1, 10_000);
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]);
        // found before a restart on a graph with seven nodes: customers 5 and 6 do not exist
        let stale = Sol {
            routes: vec![vec![1, 2, 3, 4, 5, 6]],
            absent: Vec::new(),
        };
        let s = start(&mut search, &g, &p, Some(&stale));
        assert_eq!(s.routes, vec![vec![1, 2], vec![3, 4]]);
        let s = start(&mut search, &g, &[], Some(&stale));
        assert!(sound(&mut search, &s), "{s:?}");
        // and keep replaces it instead of comparing against it
        let two = decode(&g, &p).unwrap();
        let mut state = State { best: Some(stale) };
        keep(&mut state, &mut search, two.clone());
        assert_eq!(state.best.map(|b| b.routes), Some(two.routes));
    }

    #[test]
    fn a_start_uses_only_arcs_and_resources_the_graph_has_now() {
        // one route over all four customers is shorter (35) than two routes (36)
        let one = Sol {
            routes: vec![vec![1, 2, 3, 4]],
            absent: Vec::new(),
        };
        let (mut g, x) = routing();
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]);
        {
            let mut search = Search::new(&g, 1, 10_000);
            assert_eq!(start(&mut search, &g, &p, Some(&one)).routes, one.routes);
        }
        // the global domain removed the arc 0-1: the kept route is no start, even without an
        // incumbent
        g.cost[1] = f64::INFINITY;
        {
            let mut search = Search::new(&g, 1, 10_000);
            assert!(start(&mut search, &g, &p, Some(&one)).routes != one.routes);
            let s = start(&mut search, &g, &[], Some(&one));
            assert!(sound(&mut search, &s), "{s:?}");
        }
        // positions at most 2: an incumbent with a route of three customers is no start
        let (mut g, x) = routing();
        g.rup.iter_mut().for_each(|u| *u = 2.0);
        let p = point(&g, &x, &[(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (4, 0)]);
        assert!(decode(&g, &p).is_some());
        let mut search = Search::new(&g, 1, 10_000);
        let s = start(&mut search, &g, &p, None);
        assert!(sound(&mut search, &s), "{s:?}");
    }

    #[test]
    fn keep_keeps_the_shorter_usable_solution() {
        let (g, _) = routing();
        let mut search = Search::new(&g, 1, 10_000);
        let two = Sol {
            routes: vec![vec![1, 2], vec![3, 4]],
            absent: Vec::new(),
        };
        let one = Sol {
            routes: vec![vec![1, 2, 3, 4]],
            absent: Vec::new(),
        };
        let mut state = State::default();
        keep(&mut state, &mut search, two.clone());
        keep(&mut state, &mut search, one.clone());
        keep(&mut state, &mut search, two);
        assert_eq!(state.best.as_ref().map(|b| &b.routes), Some(&one.routes));
        // an incomplete solution is never kept
        let mut state = State::default();
        let part = Sol {
            routes: vec![vec![1, 2]],
            absent: vec![3, 4],
        };
        keep(&mut state, &mut search, part);
        assert!(state.best.is_none());
    }
}
