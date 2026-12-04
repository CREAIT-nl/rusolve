//! The search on the routing structure: a savings start, then slack induction by string removals
//! with simulated annealing, and an intra-route polish of every new best solution.
//!
//! - Start: the parallel savings algorithm (Clarke and Wright, "Scheduling of vehicles from a
//!   central depot to a number of delivery points", Operations Research 12 (1964) 568-581),
//!   pairs taken from each customer's nearest neighbours.
//! - Search: SISR (Christiaens and Vanden Berghe, "Slack induction by string removals for
//!   vehicle routing problems", Transportation Science 54 (2020) 417-433). Ruin removes strings
//!   of consecutive customers from routes near a random seed customer, sometimes keeping a
//!   middle part of the string (split string); recreate inserts the removed customers one by one
//!   at their cheapest feasible position, skipping each position with a small probability
//!   (blinks). The new solution replaces the current one under the simulated-annealing test
//!   with an exponentially cooling temperature; the best solution is kept apart. A customer no
//!   route can take stays absent, and absences, like too few routes, are charged a penalty that
//!   outweighs any distance (the paper's absence-based fleet handling, in penalty form).
//! - Inter-route local search on every new best solution, after the polish, when
//!   `mip_route_ls_inter` is on: `ls.rs`.
//! - Polish (ours): on every new best solution, or-opt (Or, "Traveling salesman-type
//!   combinatorial problems and their relation to the logistics of regional blood banking",
//!   PhD thesis, Northwestern University, 1976) and, for symmetric costs, 2-opt (Croes, "A
//!   method for solving traveling-salesman problems", Operations Research 6 (1958) 791-812)
//!   inside each route, first improvement.
//!
//! Every route is checked by forward propagation of the resource rows from the depot: each
//! resource column starts at its lower bound, an arc raises its head to at least tail + d, and
//! the route is feasible when no column passes its upper bound. On a path this earliest
//! schedule is feasible exactly when some schedule is (the resource extension functions of
//! Irnich, "Resource extension functions: properties, inversion, and generalization to
//! segments", OR Spectrum 30 (2008) 113-148, with `max(lb, tail + d)`). Capacity (`d` = the
//! head's demand), positions (`d = 1`) and time windows (`d` = service plus travel time) are
//! all this one rule.
//!
//! Deviations from the paper, all ours: the recreate order draws from random, far-from-depot
//! and close-to-depot (weights 4, 2, 1; the demand order needs demands, which the matrix does
//! not name); temperatures scale with the mean arc cost of the start instead of the paper's
//! absolute 100 and 1; adjacency lists hold at most `ADJ_MAX` neighbours.

use super::detect::{NONE, Routing};
use crate::util::highs_random::HighsRandom;

/// Average number of customers a ruin removes (the paper's c-bar).
const C_BAR: f64 = 10.0;
/// Longest removed string (the paper's L-max).
const L_MAX: f64 = 10.0;
/// Probability that a string removal is a split-string removal.
const SPLIT_RATE: f64 = 0.5;
/// The kept part of a split string grows by one while a uniform draw is at least this (our
/// reading of the paper's split depth).
const SPLIT_DEPTH: f64 = 0.01;
/// Probability of skipping an insertion position (blink rate).
const BLINK: f64 = 0.01;
/// Start and final temperature, times the mean arc cost of the start solution.
const T0: f64 = 1.0;
const TF: f64 = 0.01;
/// Neighbours kept per customer for the ruin and the savings pairs.
const ADJ_MAX: usize = 100;
/// Polish only routes up to this length.
const POLISH_MAX: usize = 400;

/// Routes of customers (the depot is implicit at both ends) and the absent customers.
#[derive(Clone, Debug, Default)]
pub(super) struct Sol {
    pub routes: Vec<Vec<usize>>,
    pub absent: Vec<usize>,
}

/// Reusable resource propagation.
struct Prop {
    val: Vec<f64>,
    stamp: Vec<u32>,
    epoch: u32,
}

pub(super) struct Search<'a> {
    g: &'a Routing,
    pub rng: HighsRandom,
    prop: Prop,
    tmp: Vec<usize>,
    adj: Vec<Vec<usize>>,
    /// Penalty per absent customer and per missing route.
    pen: f64,
    /// Inner-loop steps (positions and propagation steps) so far.
    pub work: u64,
    pub budget: u64,
    /// Stop after this many iterations in a row without a new best (0: never).
    pub patience: u64,
    /// Checked between iterations; set when the caller's clock says stop.
    pub stop: Option<Box<dyn FnMut() -> bool + 'a>>,
    /// Run the inter-route local search of `ls.rs` on every new best solution
    /// (`mip_route_ls_inter`).
    pub inter: bool,
    pub iters: u64,
    pub accepted: u64,
    pub improved: u64,
}

impl<'a> Search<'a> {
    pub(super) fn new(g: &'a Routing, seed: u32, budget: u64) -> Search<'a> {
        let nn = g.nn;
        let mut maxc: f64 = 0.0;
        for &c in &g.cost {
            if c.is_finite() {
                maxc = maxc.max(c.abs());
            }
        }
        let mut adj = vec![Vec::new(); nn];
        let mut work = 0u64;
        for (i, a) in adj.iter_mut().enumerate().skip(1) {
            let mut v: Vec<(f64, usize)> = (1..nn)
                .filter(|&j| j != i)
                .map(|j| (g.c(i, j).min(g.c(j, i)), j))
                .filter(|x| x.0.is_finite())
                .collect();
            work += v.len() as u64;
            let k = v.len().min(ADJ_MAX);
            if k < v.len() {
                v.select_nth_unstable_by(k, |a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
                v.truncate(k);
            }
            v.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            *a = v.into_iter().map(|x| x.1).collect();
        }
        Search {
            g,
            rng: HighsRandom::new(seed),
            prop: Prop {
                val: vec![0.0; g.rvar.len()],
                stamp: vec![0; g.rvar.len()],
                epoch: 0,
            },
            tmp: Vec::new(),
            adj,
            pen: 10.0 * maxc + 1.0,
            work,
            budget,
            patience: 0,
            stop: None,
            inter: false,
            iters: 0,
            accepted: 0,
            improved: 0,
        }
    }

    /// The routing structure: graph, costs, resources.
    pub(super) fn g(&self) -> &'a Routing {
        self.g
    }

    /// Up to `ADJ_MAX` nearest customers of customer `c`, nearest first (by the shorter
    /// direction); empty for the depot.
    pub(super) fn neighbours(&self, c: usize) -> &[usize] {
        &self.adj[c]
    }

    /// Whether the work budget is spent.
    pub(super) fn spent(&self) -> bool {
        self.work >= self.budget
    }

    /// Distance of a route, depot to depot (infinite if an arc is missing).
    pub(super) fn route_len(&self, r: &[usize]) -> f64 {
        if r.is_empty() {
            return 0.0;
        }
        let g = self.g;
        let mut s = g.c(0, r[0]) + g.c(r[r.len() - 1], 0);
        for w in r.windows(2) {
            s += g.c(w[0], w[1]);
        }
        s
    }

    /// Distance plus the per-route cost; no penalties.
    pub(super) fn distance(&self, s: &Sol) -> f64 {
        s.routes
            .iter()
            .filter(|r| !r.is_empty())
            .map(|r| self.route_len(r) + self.g.route_cost)
            .sum()
    }

    /// The penalised objective the search minimises.
    pub(super) fn cost(&self, s: &Sol) -> f64 {
        let k = s.routes.iter().filter(|r| !r.is_empty()).count();
        let short = self.g.kmin.saturating_sub(k);
        self.distance(s) + self.pen * (s.absent.len() + short) as f64
    }

    /// The solution satisfies every degree and route-count rule.
    pub(super) fn complete(&self, s: &Sol) -> bool {
        let k = s.routes.iter().filter(|r| !r.is_empty()).count();
        s.absent.is_empty() && k >= self.g.kmin && k <= self.g.kmax
    }

    /// Whether a route satisfies its resource rows and may exist on its own (arcs assumed
    /// present; `route_len` tells whether they are). Counts one work unit per arc.
    pub(super) fn ok(&mut self, r: &[usize]) -> bool {
        let g = self.g;
        if r.len() == 1 && !g.lone[r[0]] {
            return false;
        }
        if g.res.is_empty() && g.bnd.is_empty() {
            return true;
        }
        let p = &mut self.prop;
        p.epoch = p.epoch.wrapping_add(1);
        if p.epoch == 0 {
            p.stamp.iter_mut().for_each(|s| *s = 0);
            p.epoch = 1;
        }
        let tol = |u: f64| 1e-6 * (1.0 + u.abs());
        let mut prev = 0;
        for k in 0..=r.len() {
            let node = if k == r.len() { 0 } else { r[k] };
            self.work += 1;
            let bs = g.arc_bnd(prev, node);
            // lower bounds first, so the relations of the arc see the raised value
            for b in bs.iter().filter(|b| b.lo > f64::NEG_INFINITY) {
                let vw = if p.stamp[b.w] == p.epoch {
                    p.val[b.w]
                } else {
                    g.rlo[b.w]
                };
                if b.lo > vw {
                    if b.lo > g.rup[b.w] + tol(g.rup[b.w]) {
                        return false;
                    }
                    p.val[b.w] = b.lo;
                    p.stamp[b.w] = p.epoch;
                }
            }
            for x in g.arc_res(prev, node) {
                let vp = if p.stamp[x.p] == p.epoch {
                    p.val[x.p]
                } else {
                    g.rlo[x.p]
                };
                let vq = if p.stamp[x.q] == p.epoch {
                    p.val[x.q]
                } else {
                    g.rlo[x.q]
                };
                let nv = vq.max(vp + x.d);
                if nv > g.rup[x.q] + tol(g.rup[x.q]) {
                    return false;
                }
                p.val[x.q] = nv;
                p.stamp[x.q] = p.epoch;
            }
            prev = node;
        }
        // upper bounds once the values are final: the arc out of a customer can still raise
        // the column an arc into it bounds
        if !g.bnd.is_empty() {
            let mut prev = 0;
            for k in 0..=r.len() {
                let node = if k == r.len() { 0 } else { r[k] };
                self.work += 1;
                for b in g
                    .arc_bnd(prev, node)
                    .iter()
                    .filter(|b| b.up < f64::INFINITY)
                {
                    let vw = if p.stamp[b.w] == p.epoch {
                        p.val[b.w]
                    } else {
                        g.rlo[b.w]
                    };
                    if vw > b.up + tol(b.up) {
                        return false;
                    }
                }
                prev = node;
            }
        }
        true
    }

    /// Whether `r` with `c` inserted before position `p` is feasible.
    fn ok_insert(&mut self, t: usize, sol: &Sol, p: usize, c: usize) -> bool {
        let mut tmp = std::mem::take(&mut self.tmp);
        tmp.clear();
        tmp.extend_from_slice(&sol.routes[t][..p]);
        tmp.push(c);
        tmp.extend_from_slice(&sol.routes[t][p..]);
        let ok = self.ok(&tmp);
        self.tmp = tmp;
        ok
    }

    /// Inserts `c` at its cheapest feasible position (with blinks), or leaves it absent.
    fn insert(&mut self, sol: &mut Sol, c: usize) {
        let g = self.g;
        let mut best = (f64::INFINITY, NONE, 0);
        for t in 0..sol.routes.len() {
            let len = sol.routes[t].len();
            if len == 0 {
                continue;
            }
            for p in 0..=len {
                self.work += 1;
                let prev = if p == 0 { 0 } else { sol.routes[t][p - 1] };
                let next = if p == len { 0 } else { sol.routes[t][p] };
                let d = g.c(prev, c) + g.c(c, next) - g.c(prev, next);
                if !(d < best.0) || self.rng.fraction() < BLINK {
                    continue;
                }
                if self.ok_insert(t, sol, p, c) {
                    best = (d, t, p);
                }
            }
        }
        let k = sol.routes.iter().filter(|r| !r.is_empty()).count();
        if k < g.kmax {
            let bonus = if k < g.kmin { self.pen } else { 0.0 };
            let d = g.c(0, c) + g.c(c, 0) + g.route_cost - bonus;
            if d < best.0 && self.ok(&[c]) {
                sol.routes.push(vec![c]);
                return;
            }
        }
        if best.1 == NONE {
            sol.absent.push(c);
        } else {
            sol.routes[best.1].insert(best.2, c);
        }
    }

    /// Recreate: inserts the absent customers in a drawn order.
    fn recreate(&mut self, sol: &mut Sol) {
        let mut todo = std::mem::take(&mut sol.absent);
        let g = self.g;
        let u = self.rng.integer_sup(7);
        if u < 4 {
            let n = todo.len() as i32;
            self.rng.shuffle(&mut todo, n);
        } else if u < 6 {
            todo.sort_by(|&a, &b| far(g, b).total_cmp(&far(g, a)).then(a.cmp(&b)));
        } else {
            todo.sort_by(|&a, &b| far(g, a).total_cmp(&far(g, b)).then(a.cmp(&b)));
        }
        for c in todo {
            self.insert(sol, c);
        }
        sol.routes.retain(|r| !r.is_empty());
    }

    /// Ruin: string and split-string removals around a random seed customer.
    fn ruin(&mut self, sol: &mut Sol) {
        let present: usize = sol.routes.iter().map(|r| r.len()).sum();
        if present == 0 || sol.routes.is_empty() {
            return;
        }
        let avg = present as f64 / sol.routes.len() as f64;
        let ls_max = L_MAX.min(avg);
        let ks_max = 4.0 * C_BAR / (1.0 + ls_max) - 1.0;
        let ks = (self.rng.real(1.0, ks_max.max(1.0) + 1.0).floor() as usize).max(1);
        // where each present customer is
        let mut loc = vec![(NONE, 0usize); self.g.nn];
        for (t, r) in sol.routes.iter().enumerate() {
            for (p, &c) in r.iter().enumerate() {
                loc[c] = (t, p);
            }
        }
        let mut pick = self.rng.integer_sup(present as i32) as usize;
        let mut seed = 0;
        for r in &sol.routes {
            if pick < r.len() {
                seed = r[pick];
                break;
            }
            pick -= r.len();
        }
        let mut ruined = vec![false; sol.routes.len()];
        let mut nruined = 0;
        let mut removed: Vec<usize> = Vec::new();
        let neigh: Vec<usize> = std::iter::once(seed)
            .chain(self.adj[seed].iter().copied())
            .collect();
        for c in neigh {
            if nruined >= ks {
                break;
            }
            let (t, pc) = loc[c];
            if t == NONE || ruined[t] {
                continue;
            }
            self.work += 1;
            let len = sol.routes[t].len();
            let lt_max = (len as f64).min(ls_max);
            let l = (self.rng.real(1.0, lt_max + 1.0).floor() as usize).clamp(1, len);
            let split = l < len && self.rng.fraction() < SPLIT_RATE;
            let (total, keep) = if split {
                let mut m = 1;
                while m < len - l && self.rng.fraction() >= SPLIT_DEPTH {
                    m += 1;
                }
                (l + m, m)
            } else {
                (l, 0)
            };
            // the window of `total` customers contains c; a random alignment
            let lo = pc.saturating_sub(total - 1);
            let hi = pc.min(len - total);
            let s0 = lo + self.rng.integer_sup((hi - lo + 1) as i32) as usize;
            // kept part: `keep` consecutive customers at a random offset inside the window
            let k0 = if keep > 0 {
                s0 + self.rng.integer_sup((total - keep + 1) as i32) as usize
            } else {
                usize::MAX
            };
            let route = std::mem::take(&mut sol.routes[t]);
            let mut kept = Vec::with_capacity(len);
            for (p, &x) in route.iter().enumerate() {
                let in_win = p >= s0 && p < s0 + total;
                let in_keep = keep > 0 && p >= k0 && p < k0 + keep;
                if in_win && !in_keep {
                    removed.push(x);
                    loc[x] = (NONE, 0);
                } else {
                    kept.push(x);
                }
            }
            // what is left must still be a route: its new arcs exist and its resources hold
            // (not guaranteed without the triangle inequality); otherwise it goes too
            if !self.route_len(&kept).is_finite() || !self.ok(&kept) {
                removed.append(&mut kept);
            }
            sol.routes[t] = kept;
            ruined[t] = true;
            nruined += 1;
        }
        sol.absent.extend(removed);
    }

    /// Or-opt and (symmetric costs) 2-opt inside each route, first improvement.
    pub(super) fn polish(&mut self, sol: &mut Sol) {
        let g = self.g;
        for t in 0..sol.routes.len() {
            if sol.routes[t].len() < 3 || sol.routes[t].len() > POLISH_MAX {
                continue;
            }
            let mut improved = true;
            while improved && self.work < self.budget {
                improved = false;
                let r = sol.routes[t].clone();
                let n = r.len();
                let at = |p: isize| {
                    if p < 0 || p as usize >= n {
                        0
                    } else {
                        r[p as usize]
                    }
                };
                // or-opt: move r[i..i+s] between positions j-1 and j (outside the segment)
                'or: for s in 1..=3.min(n - 1) {
                    for i in 0..=(n - s) {
                        let (a, b) = (at(i as isize - 1), at((i + s) as isize));
                        let (f, l) = (r[i], r[i + s - 1]);
                        let gain = g.c(a, f) + g.c(l, b) - g.c(a, b);
                        for j in 0..=n {
                            if j >= i && j <= i + s {
                                continue;
                            }
                            self.work += 1;
                            let (p, q) = (at(j as isize - 1), at(j as isize));
                            let add = g.c(p, f) + g.c(l, q) - g.c(p, q);
                            if add < gain - 1e-9 * (1.0 + gain.abs()) {
                                let mut nr: Vec<usize> = Vec::with_capacity(n);
                                let seg = &r[i..i + s];
                                for (k, &x) in r.iter().enumerate() {
                                    if k == j {
                                        nr.extend_from_slice(seg);
                                    }
                                    if k < i || k >= i + s {
                                        nr.push(x);
                                    }
                                }
                                if j == n {
                                    nr.extend_from_slice(seg);
                                }
                                if self.route_len(&nr) < self.route_len(&r) && self.ok(&nr) {
                                    sol.routes[t] = nr;
                                    improved = true;
                                    break 'or;
                                }
                            }
                        }
                    }
                }
                if improved || !g.symmetric {
                    continue;
                }
                // 2-opt: reverse r[i..=j]
                'two: for i in 0..n - 1 {
                    for j in i + 1..n {
                        self.work += 1;
                        let (a, b) = (at(i as isize - 1), at(j as isize + 1));
                        let delta = g.c(a, r[j]) + g.c(r[i], b) - g.c(a, r[i]) - g.c(r[j], b);
                        if delta < -1e-9 * (1.0 + self.route_len(&r).abs()) {
                            let mut nr = r.clone();
                            nr[i..=j].reverse();
                            // costs are symmetric only where both arcs exist
                            if self.route_len(&nr).is_finite() && self.ok(&nr) {
                                sol.routes[t] = nr;
                                improved = true;
                                break 'two;
                            }
                        }
                    }
                }
            }
        }
    }

    /// The savings start, or greedy insertion when some customer has no depot arcs.
    pub(super) fn construct(&mut self) -> Sol {
        let g = self.g;
        let nn = g.nn;
        let mut sol = Sol::default();
        let direct = (1..nn).all(|c| g.c(0, c).is_finite() && g.c(c, 0).is_finite());
        if !direct {
            sol.absent = (1..nn).collect();
            self.recreate(&mut sol);
            return sol;
        }
        let mut routes: Vec<Vec<usize>> = (1..nn).map(|c| vec![c]).collect();
        let mut route_of: Vec<usize> = (0..nn).map(|c| c.wrapping_sub(1)).collect();
        let mut pairs: Vec<(f64, usize, usize)> = Vec::new();
        for i in 1..nn {
            for &j in &self.adj[i] {
                // a pair in both lists is taken from the smaller customer's list only
                if j < i && self.adj[j].contains(&i) {
                    continue;
                }
                for (a, b) in [(i, j), (j, i)] {
                    let c = g.c(a, b);
                    if c.is_finite() {
                        pairs.push((g.c(a, 0) + g.c(0, b) - c, a, b));
                    }
                }
            }
        }
        self.work += pairs.len() as u64;
        pairs.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
        let mut alive = nn - 1;
        for &(s, a, b) in &pairs {
            // a fleet of exactly kmin routes or more: stop merging when it is reached
            if (s <= 0.0 && alive <= g.kmax) || alive <= g.kmin {
                break;
            }
            let (ra, rb) = (route_of[a], route_of[b]);
            if ra == rb || *routes[ra].last().unwrap() != a || routes[rb][0] != b {
                continue;
            }
            let mut m = routes[ra].clone();
            m.extend_from_slice(&routes[rb]);
            if !self.ok(&m) {
                continue;
            }
            for &x in &routes[rb] {
                route_of[x] = ra;
            }
            routes[rb].clear();
            routes[ra] = m;
            alive -= 1;
        }
        routes.retain(|r| !r.is_empty());
        // more routes than the fleet allows: the smallest go absent and are reinserted
        if routes.len() > g.kmax {
            routes.sort_by_key(|r| std::cmp::Reverse(r.len()));
            for r in routes.drain(g.kmax..) {
                sol.absent.extend(r);
            }
        }
        // routes infeasible on their own (a customer alone breaks a window) go absent too
        for r in routes {
            if self.ok(&r) {
                sol.routes.push(r);
            } else {
                sol.absent.extend(r);
            }
        }
        if !sol.absent.is_empty() {
            self.recreate(&mut sol);
        }
        sol
    }

    /// Runs SISR from `start` until the budget is spent or `patience` iterations pass without a
    /// new best; calls `found` on every new best solution that is complete. Returns the best
    /// solution.
    pub(super) fn run(&mut self, start: Sol, found: &mut dyn FnMut(&Sol)) -> Sol {
        let mut cur = start;
        self.polish(&mut cur);
        if self.inter {
            super::ls::improve(self, &mut cur);
        }
        let mut cur_cost = self.cost(&cur);
        let mut best = cur.clone();
        let mut best_cost = cur_cost;
        if self.complete(&best) {
            found(&best);
        }
        let arcs: usize = cur.routes.iter().map(|r| r.len() + 1).sum();
        let scale = if arcs > 0 {
            (self.distance(&cur) / arcs as f64).abs().max(1e-9)
        } else {
            1.0
        };
        let (t0, tf) = (T0 * scale, TF * scale);
        let w0 = self.work;
        let mut last_best = self.iters;
        while self.work < self.budget {
            if self.patience > 0 && self.iters - last_best >= self.patience {
                break;
            }
            if let Some(stop) = self.stop.as_mut()
                && self.iters.is_multiple_of(64)
                && stop()
            {
                break;
            }
            self.iters += 1;
            let frac = (self.work - w0) as f64 / (self.budget - w0).max(1) as f64;
            let temp = t0 * (tf / t0).powf(frac.min(1.0));
            let mut cand = cur.clone();
            self.ruin(&mut cand);
            self.recreate(&mut cand);
            let c = self.cost(&cand);
            let u = self.rng.fraction().max(1e-300);
            if c < cur_cost - temp * u.ln() {
                self.accepted += 1;
                cur = cand;
                cur_cost = c;
                if cur_cost < best_cost - 1e-9 * (1.0 + best_cost.abs()) {
                    let mut b = cur.clone();
                    self.polish(&mut b);
                    if self.inter {
                        super::ls::improve(self, &mut b);
                    }
                    let bc = self.cost(&b);
                    best = b;
                    best_cost = bc;
                    last_best = self.iters;
                    self.improved += 1;
                    if self.complete(&best) {
                        found(&best);
                    }
                }
            }
        }
        best
    }
}

/// Distance of a customer from the depot (the shorter direction).
fn far(g: &Routing, c: usize) -> f64 {
    g.c(0, c).min(g.c(c, 0))
}

/// Earliest values of the resource columns along a route, written into `out` (indexed like
/// `Routing::rvar`): each column takes the largest value any route gives it.
pub(super) fn schedule(g: &Routing, r: &[usize], out: &mut [f64]) {
    let mut val: Vec<(usize, f64)> = Vec::new();
    let get = |val: &Vec<(usize, f64)>, x: usize| {
        val.iter()
            .rev()
            .find(|e| e.0 == x)
            .map_or(g.rlo[x], |e| e.1)
    };
    let mut prev = 0;
    for k in 0..=r.len() {
        let node = if k == r.len() { 0 } else { r[k] };
        for b in g.arc_bnd(prev, node) {
            if b.lo > get(&val, b.w) {
                val.push((b.w, b.lo));
            }
        }
        for x in g.arc_res(prev, node) {
            let nv = get(&val, x.q).max(get(&val, x.p) + x.d);
            val.push((x.q, nv));
        }
        prev = node;
    }
    for (x, v) in val {
        if v > out[x] {
            out[x] = v;
        }
    }
}
