//! Inter-route local search on the best solutions of the routing search
//! (`mip_route_ls_inter`).
//!
//! Moves between two routes, each tried only on a customer and one of its granular neighbours:
//! relocate of one or two consecutive customers (either orientation, before or after the
//! neighbour), swap of two customers, 2-opt* (the tails of two routes exchanged, no reversal, so
//! asymmetric costs stay exact) and SWAP* (Vidal, "Hybrid genetic search for the capacitated
//! vehicle routing problem: an open-source implementation and the SWAP* neighborhood",
//! Computers & Operations Research 140 (2022) 105643): two customers of two routes exchange
//! routes, each going to its best position in the other route and not necessarily into the
//! place the other left, found from the three cheapest insertion positions of every customer in
//! every route. The relocate, swap and 2-opt* moves are the classical ones (Savelsbergh,
//! "The vehicle routing problem with time windows: minimizing route duration", ORSA Journal on
//! Computing 4 (1992) 146-154; Potvin and Rousseau, "An exchange heuristic for routeing problems
//! with time windows", Journal of the Operational Research Society 46 (1995) 1433-1446).
//!
//! Neighbourhoods are granular (Toth and Vigo, "The granular tabu search and its application to
//! the vehicle-routing problem", INFORMS Journal on Computing 15 (2003) 333-346): a move is tried
//! only when it makes a customer adjacent to one of its `GRAN` nearest neighbours
//! (`Search::neighbours`). SWAP* takes its route pairs from the same lists instead of the polar
//! sectors of the paper (the model has no coordinates): a pair of routes is tried when some
//! customer of one has a granular neighbour in the other.
//!
//! Every move is first priced from the arcs it changes (exact for asymmetric costs), and a
//! priced improvement is then verified on the whole changed routes: finite arcs, the resource
//! rows through `Search::ok`, no route emptied below `kmin`. No move creates a route, and the
//! search stops at a local optimum, when the work budget is spent or the caller's clock says
//! stop (checked between passes), or when the solution has an absent customer. First
//! improvement, customers in index order, so short of the clock the result depends only on the
//! solution and the work counted into `Search::work`.

use super::sisr::{Search, Sol};

/// Granular neighbours per customer (Vidal's default of 20 for the hybrid genetic search).
const GRAN: usize = 20;
/// Smallest relative gain a move needs.
const EPS: f64 = 1e-9;

/// The node at index `i` of route `r`, the depot (0) outside it.
#[inline]
fn nd(r: &[usize], i: isize) -> usize {
    if i < 0 || i as usize >= r.len() {
        0
    } else {
        r[i as usize]
    }
}

/// Arc cost; an arc from the depot to the depot is an empty route and costs nothing.
#[inline]
fn arc(search: &Search<'_>, a: usize, b: usize) -> f64 {
    if a == 0 && b == 0 {
        0.0
    } else {
        search.g().c(a, b)
    }
}

/// Improves `sol` in place and returns whether it changed. Called by `Search::run` on the
/// start and on every new best solution, after the intra-route polish.
pub(super) fn improve(search: &mut Search<'_>, sol: &mut Sol) -> bool {
    if !sol.absent.is_empty() {
        return false;
    }
    let mut any = false;
    while !search.spent() && !stopped(search) && pass(search, sol) {
        any = true;
    }
    if any {
        sol.routes.retain(|r| !r.is_empty());
    }
    any
}

/// Whether the caller's clock says stop.
fn stopped(search: &mut Search<'_>) -> bool {
    search.stop.as_mut().is_some_and(|stop| stop())
}

/// Route and index of every customer.
fn locate(search: &mut Search<'_>, sol: &Sol, pos: &mut Vec<(usize, usize)>) {
    pos.clear();
    pos.resize(search.g().nn, (usize::MAX, 0));
    for (t, r) in sol.routes.iter().enumerate() {
        for (i, &c) in r.iter().enumerate() {
            pos[c] = (t, i);
        }
    }
    search.work += pos.len() as u64;
}

/// One sweep over the customers and their granular neighbours, then SWAP* on the route pairs
/// the neighbour lists link. Returns whether any move was applied.
fn pass(search: &mut Search<'_>, sol: &mut Sol) -> bool {
    let nn = search.g().nn;
    let mut pos = Vec::new();
    locate(search, sol, &mut pos);
    let mut any = false;
    for u in 1..nn {
        if search.spent() {
            return any;
        }
        let lim = search.neighbours(u).len().min(GRAN);
        for t in 0..lim {
            let v = search.neighbours(u)[t];
            let ((a, i), (b, j)) = (pos[u], pos[v]);
            if a == b || a == usize::MAX || b == usize::MAX {
                continue;
            }
            if relocate(search, sol, a, i, b, j)
                || swap(search, sol, a, i, b, j)
                || two_opt_star(search, sol, a, i, b, j)
            {
                any = true;
                locate(search, sol, &mut pos);
                break;
            }
        }
    }
    // route pairs linked by a granular neighbour
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for u in 1..nn {
        let lim = search.neighbours(u).len().min(GRAN);
        for t in 0..lim {
            let (a, b) = (pos[u].0, pos[search.neighbours(u)[t]].0);
            if a != b && a != usize::MAX && b != usize::MAX {
                pairs.push((a.min(b), a.max(b)));
            }
        }
    }
    pairs.sort_unstable();
    pairs.dedup();
    for (a, b) in pairs {
        if search.spent() {
            break;
        }
        if swap_star(search, sol, a, b) {
            any = true;
        }
    }
    any
}

/// Verifies and applies new routes `na` for route `a` and `nb` for route `b`: arcs finite, the
/// distance plus per-route cost lower by a margin, no route emptied below `kmin`, both routes
/// feasible.
fn commit(
    search: &mut Search<'_>,
    sol: &mut Sol,
    (a, na): (usize, Vec<usize>),
    (b, nb): (usize, Vec<usize>),
) -> bool {
    let g = search.g();
    let old = search.route_len(&sol.routes[a]) + search.route_len(&sol.routes[b]);
    let new = search.route_len(&na) + search.route_len(&nb);
    search.work += (na.len() + nb.len()) as u64;
    if !new.is_finite() {
        return false;
    }
    let nz = |r: &[usize]| usize::from(!r.is_empty());
    let k_old = nz(&sol.routes[a]) + nz(&sol.routes[b]);
    let k_new = nz(&na) + nz(&nb);
    // only a move that empties a route can take the count below `kmin`; one that keeps the
    // count is allowed even on a solution already short of routes
    if k_new < k_old && sol.routes.iter().filter(|r| !r.is_empty()).count() + k_new - k_old < g.kmin
    {
        return false;
    }
    let gain = old - new + g.route_cost * (k_old as f64 - k_new as f64);
    if gain <= EPS * (1.0 + old.abs()) {
        return false;
    }
    if (!na.is_empty() && !search.ok(&na)) || (!nb.is_empty() && !search.ok(&nb)) {
        return false;
    }
    sol.routes[a] = na;
    sol.routes[b] = nb;
    true
}

/// Relocates `u = A[i]` (alone, with its successor or with its predecessor) next to its
/// neighbour `v = B[j]`, before or after it, in either orientation.
fn relocate(
    search: &mut Search<'_>,
    sol: &mut Sol,
    a: usize,
    i: usize,
    b: usize,
    j: usize,
) -> bool {
    let g = search.g();
    let ii = i as isize;
    for (s0, len) in [(ii, 1usize), (ii, 2), (ii - 1, 2)] {
        let ra = &sol.routes[a];
        if s0 < 0 || s0 as usize + len > ra.len() {
            continue;
        }
        let s0 = s0 as usize;
        let (p, nx) = (nd(ra, s0 as isize - 1), nd(ra, (s0 + len) as isize));
        let (f, l) = (ra[s0], ra[s0 + len - 1]);
        let emptied = len == ra.len();
        if emptied && sol.routes.iter().filter(|r| !r.is_empty()).count() <= g.kmin {
            continue;
        }
        let int_f = if len == 2 { g.c(f, l) } else { 0.0 };
        let int_r = if len == 2 { g.c(l, f) } else { 0.0 };
        let mut rem = -g.c(p, f) - g.c(l, nx);
        if !emptied {
            rem += g.c(p, nx);
        } else {
            rem -= g.route_cost;
        }
        for k in [j, j + 1] {
            let rb = &sol.routes[b];
            let (vp, vn) = (nd(rb, k as isize - 1), nd(rb, k as isize));
            for rev in [false, true] {
                if rev && len == 1 {
                    continue;
                }
                search.work += 1;
                let (first, last, int) = if rev { (l, f, int_r) } else { (f, l, int_f) };
                let add = g.c(vp, first) + g.c(last, vn) + int - g.c(vp, vn);
                let delta = rem - int_f + add;
                if delta < -EPS * (1.0 + g.c(vp, vn).abs()) {
                    let (ra, rb) = (&sol.routes[a], &sol.routes[b]);
                    let seg = &ra[s0..s0 + len];
                    let mut na = ra[..s0].to_vec();
                    na.extend_from_slice(&ra[s0 + len..]);
                    let mut nb = rb[..k].to_vec();
                    if rev {
                        nb.extend(seg.iter().rev());
                    } else {
                        nb.extend_from_slice(seg);
                    }
                    nb.extend_from_slice(&rb[k..]);
                    if commit(search, sol, (a, na), (b, nb)) {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// Swaps `u = A[i]` and `v = B[j]` in place.
fn swap(search: &mut Search<'_>, sol: &mut Sol, a: usize, i: usize, b: usize, j: usize) -> bool {
    let g = search.g();
    let (ra, rb) = (&sol.routes[a], &sol.routes[b]);
    let (u, v) = (ra[i], rb[j]);
    let (ii, jj) = (i as isize, j as isize);
    let (up, un) = (nd(ra, ii - 1), nd(ra, ii + 1));
    let (vp, vn) = (nd(rb, jj - 1), nd(rb, jj + 1));
    search.work += 1;
    let delta = g.c(up, v) + g.c(v, un) - g.c(up, u) - g.c(u, un) + g.c(vp, u) + g.c(u, vn)
        - g.c(vp, v)
        - g.c(v, vn);
    if delta < -EPS * (1.0 + g.c(up, u).abs()) {
        let (mut na, mut nb) = (ra.clone(), rb.clone());
        na[i] = v;
        nb[j] = u;
        return commit(search, sol, (a, na), (b, nb));
    }
    false
}

/// Exchanges the tails of `A` and `B` so that `u = A[i]` and `v = B[j]` become adjacent: either
/// `A[..=i] + B[j..]` and `B[..j] + A[i+1..]` (arc `u -> v`) or `B[..=j] + A[i..]` and
/// `A[..i] + B[j+1..]` (arc `v -> u`).
fn two_opt_star(
    search: &mut Search<'_>,
    sol: &mut Sol,
    a: usize,
    i: usize,
    b: usize,
    j: usize,
) -> bool {
    let g = search.g();
    for (iu, jv) in [(i + 1, j), (i, j + 1)] {
        let (ra, rb) = (&sol.routes[a], &sol.routes[b]);
        let (la, lb) = (ra.len(), rb.len());
        if (iu == 0 && jv == 0) || (iu == la && jv == lb) {
            continue;
        }
        let emptied = (iu == 0 && jv == lb) || (jv == 0 && iu == la);
        let (ap, an) = (nd(ra, iu as isize - 1), nd(ra, iu as isize));
        let (bp, bn) = (nd(rb, jv as isize - 1), nd(rb, jv as isize));
        search.work += 1;
        let mut delta = arc(search, ap, bn) + arc(search, bp, an) - g.c(ap, an) - g.c(bp, bn);
        if emptied {
            delta -= g.route_cost;
        }
        if delta < -EPS * (1.0 + g.c(ap, an).abs()) {
            let mut na = ra[..iu].to_vec();
            na.extend_from_slice(&rb[jv..]);
            let mut nb = rb[..jv].to_vec();
            nb.extend_from_slice(&ra[iu..]);
            if commit(search, sol, (a, na), (b, nb)) {
                return true;
            }
        }
    }
    false
}

/// The three cheapest insertion positions of a customer in a route: `(cost, k)` with the
/// customer inserted before index `k`.
type Top3 = [(f64, usize); 3];

fn top3(search: &mut Search<'_>, r: &[usize], c: usize) -> Top3 {
    let g = search.g();
    let mut t: Top3 = [(f64::INFINITY, usize::MAX); 3];
    for k in 0..=r.len() {
        let (p, n) = (nd(r, k as isize - 1), nd(r, k as isize));
        let cost = g.c(p, c) + g.c(c, n) - g.c(p, n);
        if cost < t[2].0 {
            t[2] = (cost, k);
            if t[2].0 < t[1].0 {
                t.swap(1, 2);
            }
            if t[1].0 < t[0].0 {
                t.swap(0, 1);
            }
        }
    }
    search.work += r.len() as u64 + 1;
    t
}

/// SWAP* between routes `a` and `b` (Vidal 2022): the best exchange of one customer of each,
/// each inserted at its best position in the other route, applied if it improves and verifies.
fn swap_star(search: &mut Search<'_>, sol: &mut Sol, a: usize, b: usize) -> bool {
    let g = search.g();
    let (ra, rb) = (sol.routes[a].clone(), sol.routes[b].clone());
    if ra.is_empty() || rb.is_empty() {
        return false;
    }
    let ta: Vec<Top3> = ra.iter().map(|&u| top3(search, &rb, u)).collect();
    let tb: Vec<Top3> = rb.iter().map(|&v| top3(search, &ra, v)).collect();
    let removal = |r: &[usize], i: usize| {
        let (p, n) = (nd(r, i as isize - 1), nd(r, i as isize + 1));
        g.c(p, n) - g.c(p, r[i]) - g.c(r[i], n)
    };
    // change of route `r` when `r[skip]` leaves and `c` enters at its cheapest place:
    // (change, k), with `c` inserted before index k of the original route. The vacated gap
    // (k = skip) is priced directly, which stays exact when the arc that would close the gap
    // does not exist or `r[skip]` is alone; any other place is the removal `rem` plus one of the
    // three cheapest positions not next to `skip` (Vidal 2022).
    let best_in = |r: &[usize], top: &Top3, rem: f64, skip: usize, c: usize| {
        let (p, n) = (nd(r, skip as isize - 1), nd(r, skip as isize + 1));
        let mut best = (
            g.c(p, c) + g.c(c, n) - g.c(p, r[skip]) - g.c(r[skip], n),
            skip,
        );
        for &(cost, k) in top {
            if k != usize::MAX && k != skip && k != skip + 1 && rem + cost < best.0 {
                best = (rem + cost, k);
            }
        }
        best
    };
    let rem_a: Vec<f64> = (0..ra.len()).map(|i| removal(&ra, i)).collect();
    let rem_b: Vec<f64> = (0..rb.len()).map(|j| removal(&rb, j)).collect();
    search.work += (ra.len() * rb.len()) as u64;
    let mut best: Option<(f64, usize, usize, usize, usize)> = None;
    for i in 0..ra.len() {
        for j in 0..rb.len() {
            let (ub, kb) = best_in(&rb, &ta[i], rem_b[j], j, ra[i]);
            let (va, ka) = best_in(&ra, &tb[j], rem_a[i], i, rb[j]);
            let delta = ub + va;
            if delta < -EPS * (1.0 + ub.abs())
                && best.is_none_or(|x| delta < x.0)
                && delta.is_finite()
            {
                best = Some((delta, i, j, ka, kb));
            }
        }
    }
    let Some((_, i, j, ka, kb)) = best else {
        return false;
    };
    // `ra` without u and v inserted before original index k (k = i is the vacated gap)
    let build = |r: &[usize], out: usize, put: usize, k: usize| {
        let mut n = Vec::with_capacity(r.len());
        for idx in 0..=r.len() {
            if idx == k {
                n.push(put);
            }
            if idx < r.len() && idx != out {
                n.push(r[idx]);
            }
        }
        n
    };
    let na = build(&ra, i, rb[j], ka);
    let nb = build(&rb, j, ra[i], kb);
    commit(search, sol, (a, na), (b, nb))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mip::route_ls::detect::Routing;

    /// A routing structure over `pts` (index 0 the depot) with Euclidean costs, an optional
    /// asymmetric skew, and, with `cap`, a load rule `w_j >= w_i + q_j`, `q_j <= w_j <= cap`.
    fn routing(pts: &[(f64, f64)], q: &[f64], cap: Option<f64>, skew: f64) -> Routing {
        let nn = pts.len();
        let mut cost = vec![f64::INFINITY; nn * nn];
        for i in 0..nn {
            for j in 0..nn {
                if i != j {
                    let (dx, dy) = (pts[i].0 - pts[j].0, pts[i].1 - pts[j].1);
                    let d = (dx * dx + dy * dy).sqrt();
                    cost[i * nn + j] = d * (1.0 + skew * ((i * 7 + j * 3) % 5) as f64 / 5.0);
                }
            }
        }
        let mut res = Vec::new();
        let mut rstart = vec![0; nn * nn + 1];
        for a in 0..nn * nn {
            let (i, j) = (a / nn, a % nn);
            if cap.is_some() && i != j && j != 0 && i != 0 {
                res.push(super::super::detect::Res {
                    p: i - 1,
                    q: j - 1,
                    d: q[j],
                });
            }
            rstart[a + 1] = res.len();
        }
        let nr = if cap.is_some() { nn - 1 } else { 0 };
        Routing {
            nn,
            cost,
            col: vec![usize::MAX; nn * nn],
            vcol: Vec::new(),
            rstart,
            bstart: Vec::new(),
            bnd: Vec::new(),
            res,
            rvar: vec![usize::MAX; nr],
            rlo: (1..=nr).map(|i| q[i]).collect(),
            rup: vec![cap.unwrap_or(0.0); nr],
            kmin: 1,
            kmax: nn,
            fleet: None,
            route_cost: 0.0,
            symmetric: skew == 0.0,
            arc_rows: Vec::new(),
            lone: vec![true; nn],
        }
    }

    fn lcg(s: &mut u64, m: u64) -> u64 {
        *s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*s >> 33) % m
    }

    #[test]
    fn improve_never_worsens_and_keeps_a_feasible_partition() {
        for (seed, skew) in [(1u64, 0.0), (2, 0.0), (3, 0.4), (4, 0.4)] {
            let mut s = seed;
            let n = 41;
            let pts: Vec<(f64, f64)> = (0..n)
                .map(|_| (lcg(&mut s, 100) as f64, lcg(&mut s, 100) as f64))
                .collect();
            let q: Vec<f64> = (0..n)
                .map(|i| {
                    if i == 0 {
                        0.0
                    } else {
                        1.0 + lcg(&mut s, 5) as f64
                    }
                })
                .collect();
            let cap = 30.0;
            let g = routing(&pts, &q, Some(cap), skew);
            let mut search = Search::new(&g, 7, u64::MAX);
            // a deliberately poor start: customers dealt round-robin into routes, cut on capacity
            let mut sol = Sol::default();
            let mut load = [0.0; 8];
            sol.routes = vec![Vec::new(); 8];
            for c in 1..n {
                let t = if load[c % 8] + q[c] <= cap {
                    c % 8
                } else {
                    (0..8).find(|&t| load[t] + q[c] <= cap).expect("fits")
                };
                load[t] += q[c];
                sol.routes[t].push(c);
            }
            let before = search.distance(&sol);
            let changed = improve(&mut search, &mut sol);
            let after = search.distance(&sol);
            assert!(after <= before + 1e-9, "{before} -> {after}");
            assert_eq!(changed, after < before - 1e-12, "{before} -> {after}");
            assert!(changed, "a round-robin start must improve");
            let mut seen = vec![0; n];
            for r in &sol.routes {
                assert!(!r.is_empty());
                assert!(r.iter().map(|&c| q[c]).sum::<f64>() <= cap + 1e-9);
                assert!(search.route_len(r).is_finite());
                for &c in r {
                    seen[c] += 1;
                }
            }
            assert!(seen[1..].iter().all(|&k| k == 1), "{sol:?}");
            // the first call stopped at a local optimum: a second finds nothing
            let mut again = sol.clone();
            assert!(!improve(&mut search, &mut again));
            assert_eq!(again.routes, sol.routes);
        }
    }

    /// East and north rays from the depot.
    fn rays() -> Vec<(f64, f64)> {
        vec![
            (0.0, 0.0),
            (10.0, 0.0),
            (20.0, 0.0),
            (30.0, 0.0),
            (0.0, 10.0),
            (0.0, 20.0),
            (0.0, 30.0),
        ]
    }

    #[test]
    fn two_opt_star_repairs_crossed_tails() {
        let g = routing(&rays(), &[0.0; 7], None, 0.0);
        let mut search = Search::new(&g, 1, u64::MAX);
        // E10 then N20 | N10 then E20: exchanging the tails gives [E10, E20] and [N10, N20]
        let mut sol = Sol {
            routes: vec![vec![1, 5], vec![4, 2]],
            absent: Vec::new(),
        };
        let before = search.distance(&sol);
        assert!(two_opt_star(&mut search, &mut sol, 0, 0, 1, 1));
        assert_eq!(sol.routes, vec![vec![1, 2], vec![4, 5]]);
        assert!(search.distance(&sol) < before - 10.0);
    }

    #[test]
    fn swap_star_inserts_each_customer_at_its_best_position() {
        let g = routing(&rays(), &[0.0; 7], None, 0.0);
        let mut search = Search::new(&g, 1, u64::MAX);
        // E10 E30 N20 | N10 N30 E20: N20 belongs between N10 and N30 and E20 between E10 and E30
        let mut sol = Sol {
            routes: vec![vec![1, 3, 5], vec![4, 6, 2]],
            absent: Vec::new(),
        };
        let before = search.distance(&sol);
        assert!(swap_star(&mut search, &mut sol, 0, 1));
        // [E10, E30, E20] ties with [E10, E20, E30] in distance, so test the total only
        assert!((search.distance(&sol) - 120.0).abs() < 1e-9);
        assert!(before > 150.0);
    }

    #[test]
    fn capacity_blocks_a_move_the_distance_likes() {
        // E20 has demand 5 = the capacity, so it must stay alone, although the distance would
        // put it between E10 and E30; the other moves still improve the solution
        let q = [0.0, 1.0, 5.0, 1.0, 1.0, 1.0, 1.0];
        let g = routing(&rays(), &q, Some(5.0), 0.0);
        let mut search = Search::new(&g, 1, u64::MAX);
        let mut sol = Sol {
            routes: vec![vec![1, 3, 5], vec![2], vec![4, 6]],
            absent: Vec::new(),
        };
        let before = search.distance(&sol);
        assert!(improve(&mut search, &mut sol));
        assert!(search.distance(&sol) < before - 1.0);
        assert!(sol.routes.contains(&vec![2]), "{:?}", sol.routes);
        for r in &sol.routes {
            let l: f64 = r.iter().map(|&c| q[c]).sum();
            assert!(l <= 5.0 + 1e-9, "{r:?}");
        }
        // without the capacity the same start puts E20 on a route with others
        let free = routing(&rays(), &q, None, 0.0);
        let mut search = Search::new(&free, 1, u64::MAX);
        let mut sol = Sol {
            routes: vec![vec![1, 3, 5], vec![2], vec![4, 6]],
            absent: Vec::new(),
        };
        assert!(improve(&mut search, &mut sol));
        assert!(!sol.routes.contains(&vec![2]), "{:?}", sol.routes);
    }

    #[test]
    fn two_opt_star_links_the_other_direction_when_kmin_forbids_merging() {
        // N10 E20 | E10 N20, u = E20, v = E10: linking u -> v would merge the routes into one,
        // which kmin = 2 forbids, so the link v -> u gives [N10, N20] and [E10, E20]
        let mut g = routing(&rays(), &[0.0; 7], None, 0.0);
        g.kmin = 2;
        let mut search = Search::new(&g, 1, u64::MAX);
        let mut sol = Sol {
            routes: vec![vec![4, 2], vec![1, 5]],
            absent: Vec::new(),
        };
        assert!(two_opt_star(&mut search, &mut sol, 0, 1, 1, 0));
        assert_eq!(sol.routes, vec![vec![4, 5], vec![1, 2]]);
        assert!((search.distance(&sol) - 80.0).abs() < 1e-9);
    }

    #[test]
    fn a_solution_short_of_routes_still_improves() {
        // kmin = 3 but two routes: moves that keep the route count are still allowed
        let mut g = routing(&rays(), &[0.0; 7], None, 0.0);
        g.kmin = 3;
        let mut search = Search::new(&g, 1, u64::MAX);
        let mut sol = Sol {
            routes: vec![vec![1, 5], vec![4, 2]],
            absent: Vec::new(),
        };
        assert!(improve(&mut search, &mut sol));
        assert_eq!(sol.routes.len(), 2);
        assert!((search.distance(&sol) - 80.0).abs() < 1e-9, "{sol:?}");
    }

    #[test]
    fn swap_star_takes_a_customer_out_of_a_route_of_its_own() {
        // N20 alone and E10 N10 E20 E30: N20 for N10 gives [N10] and N20 at the end of the
        // east route, 126.5 -> 106.1
        let g = routing(&rays(), &[0.0; 7], None, 0.0);
        let mut search = Search::new(&g, 1, u64::MAX);
        let mut sol = Sol {
            routes: vec![vec![5], vec![1, 4, 2, 3]],
            absent: Vec::new(),
        };
        let before = search.distance(&sol);
        assert!(swap_star(&mut search, &mut sol, 0, 1));
        assert_eq!(sol.routes[0], vec![4]);
        assert!(search.distance(&sol) < before - 20.0, "{sol:?}");
        let mut all: Vec<usize> = sol.routes.concat();
        all.sort_unstable();
        assert_eq!(all, vec![1, 2, 3, 4, 5]);
    }

    #[test]
    fn swap_star_fills_a_gap_whose_closing_arc_is_missing() {
        // E10 N20 E30 | N10 E20 N30 with the arcs E10 -> E30 and N10 -> N30 missing: N20 and
        // E20 can only leave by taking each other's place, which gives the optimum, 120
        let mut g = routing(&rays(), &[0.0; 7], None, 0.0);
        g.cost[7 + 3] = f64::INFINITY;
        g.cost[4 * 7 + 6] = f64::INFINITY;
        let mut search = Search::new(&g, 1, u64::MAX);
        let mut sol = Sol {
            routes: vec![vec![1, 5, 3], vec![4, 2, 6]],
            absent: Vec::new(),
        };
        assert!(swap_star(&mut search, &mut sol, 0, 1));
        assert_eq!(sol.routes, vec![vec![1, 2, 3], vec![4, 5, 6]]);
        assert!((search.distance(&sol) - 120.0).abs() < 1e-9);
    }

    #[test]
    fn the_clock_stops_the_search_before_a_pass() {
        let g = routing(&rays(), &[0.0; 7], None, 0.0);
        let mut search = Search::new(&g, 1, u64::MAX);
        search.stop = Some(Box::new(|| true));
        let mut sol = Sol {
            routes: vec![vec![1, 5], vec![4, 2]],
            absent: Vec::new(),
        };
        let work = search.work;
        assert!(!improve(&mut search, &mut sol));
        assert_eq!(sol.routes, vec![vec![1, 5], vec![4, 2]]);
        assert_eq!(search.work, work);
    }
}
