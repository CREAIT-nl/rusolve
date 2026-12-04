//! `mip_cover_ls_wls` (default off): weighting local search. Sources: Yagiura, Kishida and
//! Ibaraki, "A 3-flip neighborhood local search for the set covering problem", European Journal
//! of Operational Research 172(2) (2006) 472-499 (a search over infeasible points evaluated by
//! cost plus weighted penalties on the uncovered rows, restricted to points of cost below the
//! best feasible cost; 1-, 2- and 3-flip moves, a 2-flip pair only between a chosen and an
//! unchosen column that share a row; adaptive control of the penalty weights); for partition
//! and packing rows, Umetani, "Exploiting variable associations to configure efficient local
//! search algorithms in large-scale binary integer programs", European Journal of Operational
//! Research 263(1) (2017) 72-81 (the same penalised evaluation over the violation of `<=`, `>=`
//! and `=` rows; a 4-flip neighbourhood search whose 2-flip pairs are restricted to a lazily
//! built neighbour list of the columns sharing the most rows with each column; adaptive
//! penalty weights).
//!
//! The search runs over infeasible points. Every row `i` has a penalty weight `w_i` (start 1).
//! A point is judged by its weighted violation `sum_i w_i viol(i, count_i)`, where `viol` is the
//! shortfall of a cover or partition row and the excess of a partition or packing row
//! (`detect::Cover::viol`); its cost enters only through the cost bound and as the tie-break
//! between moves of equal weighted change (see the deviations below). One function serves the
//! cover rows of Yagiura et al. and the `=` and `<=` rows of Umetani.
//!
//! # The search
//!
//! - **Start.** The greedy's point (`Run::best`), from which the first step drops one column
//!   (the drop rule of feasible points below), or the empty point (the fixings only) when the
//!   greedy could not satisfy every `= 1` row. A move is admissible only when the cost after it
//!   stays below the best cost found, as in Yagiura et al. Without an incumbent there is no cost
//!   bound and the search only repairs the rows.
//! - **A step.** Pick a violated row at random. If it is short, the candidates are its
//!   columns at 0 (flip in); if it is over, its columns at 1 (flip out). At most `ROW_WINDOW`
//!   entries of the row, from a random start, are read (the whole row when the window holds no
//!   candidate), which keeps a step cheap on rows with thousands of columns. This
//!   neighbourhood is ours: both papers evaluate every column, from incrementally kept scores.
//! - **1-flip and 2-flip.** Every candidate is a 1-flip move, evaluated exactly in time
//!   proportional to its column. The `TOP2` best candidates are also paired, as a 2-flip swap
//!   (one column out, one in), with each column of their neighbour list that is currently in the
//!   other state; the pair's evaluation is exact (the first flip is applied, the second
//!   evaluated, the first undone), so rows shared by the two columns are right.
//! - **Neighbour list** (after Umetani 2017): for column `j`, `NL_K` free columns that share
//!   rows with it, built lazily when the column is first needed and cached. Ours: the score is
//!   shared rows over `sqrt(|col j| |col k|)` (cosine similarity of the incidence vectors; Umetani
//!   ranks by the shared-row count itself), ties by lower cost, then index, and only a window of
//!   at most `NL_SCAN` entries of each row of `j`, from a random start, is read.
//! - **Weights.** The best move is applied when it strictly lowers the weighted violation.
//!   Otherwise the point is a local minimum of the neighbourhood and every violated row's weight
//!   grows by one, with no move that iteration. When no admissible move exists at all, the
//!   weights grow and one random chosen column is dropped.
//! - **Tabu.** A flipped column cannot be flipped again for `1 + rand(TENURE)` iterations.
//! - **Feasible points.** The redundant chosen columns are dropped (most expensive first, as
//!   in `greedy::reduce`), the point is offered, then the chosen column with the highest
//!   `cost / (1 + weighted violation its removal causes)` is dropped, which lowers the cost
//!   below the new incumbent and restarts the search for a feasible point.
//! - **Restart.** After `restart_after` iterations without a new lowest violation, the search
//!   goes back to the incumbent (or the start) with all weights at 1.
//!
//! Deviations from the papers, stated:
//!
//! - **Evaluation.** Both papers minimise cost plus weighted violation in one function. Here the
//!   weighted violation alone decides a move, the cost bound (Yagiura et al.'s `cost < UB`
//!   restriction, which Umetani does not use) keeps the cost down, and the cost change only
//!   breaks ties. The weights therefore need no scale in cost units.
//! - **Weights.** Yagiura et al. start each weight at the cheapest cost of a column covering the
//!   row and update all weights multiplicatively (a growth on the uncovered rows, a uniform
//!   decrease when the search is stuck against the cost bound), with step sizes computed from
//!   the neighbourhood; Umetani adds `(z* - z~(x)) y_i / sum_l y_l^2` to the weight of each
//!   violated row and decreases all weights by a factor when the penalised value reaches the
//!   best feasible cost. Here every weight starts at 1, grows by 1 on a violated row at a local
//!   minimum and is never decreased; the restart, which sets all weights back to 1, replaces the
//!   decrease.
//! - **Neighbourhoods.** The scores are computed on demand for the columns of one violated row
//!   (the papers keep every move's score in incrementally updated tables over all columns), the
//!   2-flip pairs are limited to the best `TOP2` candidates, and the 3-flip neighbourhood of
//!   Yagiura et al. and the 4-flip search of Umetani are not implemented, nor is the Lagrangian
//!   size reduction of Yagiura et al.
//! - **Stop.** Without `mip_cover_ls_stall` the search runs to the end of the work budget. With
//!   it (ours; the papers stop on a time limit), it stops after `STALL_PER_ROW` (200) times the
//!   number of rows moves without a new incumbent, or without a new lowest violation while
//!   there is no incumbent (at least `STALL_MIN` moves and twice the restart interval, so the
//!   restart still fires on small models), never on a feasible point not yet offered.
//! - The tabu rule and its tenure, the kick, the drop-after-feasible rule and the restart are
//!   ours.

use std::cmp::Ordering;

use super::{Run, Sink, State};

/// Entries of a row read per step.
const ROW_WINDOW: usize = 128;
/// Candidates whose 2-flip pairs are evaluated.
const TOP2: usize = 6;
/// Neighbour list length.
const NL_K: usize = 16;
/// Entries of each row read when a neighbour list is built.
const NL_SCAN: usize = 64;
/// Largest tabu tenure.
const TENURE: i32 = 10;
const NONE: usize = usize::MAX;
/// With `Run::stall` (`mip_cover_ls_stall`, ours): the search stops after `STALL_PER_ROW` times
/// the number of rows moves without a new incumbent (a new lowest violation while there is
/// none). The papers stop on a time limit; this scales the stop to the model.
const STALL_PER_ROW: u64 = 200;
const STALL_MIN: u64 = 1_000;

/// Moves without a new incumbent after which the search restarts from the best point.
fn restart_after(m: usize) -> u64 {
    20_000 + 50 * m as u64
}

/// Moves without progress after which `Run::stall` stops the search: `STALL_PER_ROW` per row,
/// at least `STALL_MIN`, and at least twice `restart_after`, so a restart can always fire
/// before the stop (the restart counter is reset at least as often as the stall counter).
fn stall_after(m: usize) -> u64 {
    (STALL_PER_ROW * m as u64)
        .max(STALL_MIN)
        .max(2 * restart_after(m))
}

/// The stall stop fires: the lever is on, `idle` moves passed without progress, and the state
/// is not a feasible point still to be offered (that would drop an improvement found on the
/// last move).
fn stall_now(stall: bool, idle: u64, after: u64, viol: u64) -> bool {
    stall && idle > after && viol != 0
}

/// Weighted change of the violation if `j` were flipped in `st`.
fn wdelta(r: &mut Run, w: &[i64], st: &State, j: usize) -> i64 {
    let cv = r.cv;
    let rows = cv.col(j);
    r.spend(rows.len() as u64 + 1);
    let on = !st.x[j];
    let mut d = 0i64;
    for &i in rows {
        let c = st.cov[i];
        let c2 = if on { c + 1 } else { c - 1 };
        d += w[i] * (i64::from(cv.viol(i, c2)) - i64::from(cv.viol(i, c)));
    }
    d
}

/// A move: `drop` (flipped from 1 to 0) and `add` (flipped from 0 to 1), at least one.
#[derive(Clone, Copy, Debug)]
struct Mv {
    drop: usize,
    add: usize,
    dpen: i64,
    dobj: f64,
}

impl Mv {
    fn key(&self, o: &Mv) -> Ordering {
        self.dpen.cmp(&o.dpen).then(self.dobj.total_cmp(&o.dobj))
    }
}

struct Search {
    /// Row weights.
    w: Vec<i64>,
    /// The violated rows, and each row's position in that list (`NONE`: not violated).
    viol: Vec<usize>,
    vpos: Vec<usize>,
    /// The chosen free columns, and each one's position.
    sel: Vec<usize>,
    spos: Vec<usize>,
    /// Iteration until which a column may not be flipped.
    tabu: Vec<u64>,
    it: u64,
    /// Neighbour lists (lazy) and the scratch of their construction.
    nl: Vec<Option<Box<[u32]>>>,
    cnt: Vec<u32>,
    touched: Vec<usize>,
}

impl Search {
    fn new(r: &mut Run, st: &State) -> Search {
        let cv = r.cv;
        let mut s = Search {
            w: Vec::new(),
            viol: Vec::new(),
            vpos: Vec::new(),
            sel: Vec::new(),
            spos: vec![NONE; cv.n],
            tabu: vec![0; cv.n],
            it: 0,
            nl: vec![None; cv.n],
            cnt: vec![0; cv.n],
            touched: Vec::new(),
        };
        s.reset(r, st);
        s
    }

    /// Weights back to 1 and the lists rebuilt from `st`.
    fn reset(&mut self, r: &mut Run, st: &State) {
        let cv = r.cv;
        r.spend((cv.n + cv.m) as u64);
        self.w.clear();
        self.w.resize(cv.m, 1);
        self.viol.clear();
        self.vpos.clear();
        self.vpos.resize(cv.m, NONE);
        for i in 0..cv.m {
            if cv.viol(i, st.cov[i]) > 0 {
                self.vpos[i] = self.viol.len();
                self.viol.push(i);
            }
        }
        for &j in &self.sel {
            self.spos[j] = NONE;
        }
        self.sel.clear();
        for j in 0..cv.n {
            if st.x[j] && cv.fixed[j].is_none() {
                self.spos[j] = self.sel.len();
                self.sel.push(j);
            }
        }
        self.tabu.iter_mut().for_each(|t| *t = 0);
    }

    fn mark(&mut self, r: &Run, st: &State, i: usize) {
        let v = r.cv.viol(i, st.cov[i]) > 0;
        let p = self.vpos[i];
        if v && p == NONE {
            self.vpos[i] = self.viol.len();
            self.viol.push(i);
        } else if !v && p != NONE {
            let last = *self.viol.last().unwrap();
            self.viol.swap_remove(p);
            if last != i {
                self.vpos[last] = p;
            }
            self.vpos[i] = NONE;
        }
    }

    /// Flips `j` in `st` and keeps the lists; `j` becomes tabu.
    fn apply(&mut self, r: &mut Run, st: &mut State, j: usize) {
        r.flip(st, j);
        let cv = r.cv;
        r.spend(cv.col(j).len() as u64);
        for &i in cv.col(j) {
            self.mark(r, st, i);
        }
        if st.x[j] {
            self.spos[j] = self.sel.len();
            self.sel.push(j);
        } else {
            let p = self.spos[j];
            let last = *self.sel.last().unwrap();
            self.sel.swap_remove(p);
            if last != j {
                self.spos[last] = p;
            }
            self.spos[j] = NONE;
        }
        let ten = TENURE.min(1 + (cv.n / 8) as i32);
        self.tabu[j] = self.it + 1 + r.rng.integer_sup(ten) as u64;
    }

    /// Builds the neighbour list of `j` on first use (`self.nl[j]` is `Some` after the call)
    /// and charges its reading.
    fn neighbours(&mut self, r: &mut Run, j: usize) {
        if let Some(l) = &self.nl[j] {
            r.spend(l.len() as u64 + 1);
            return;
        }
        let cv = r.cv;
        self.touched.clear();
        for &i in cv.col(j) {
            let row = cv.row(i);
            let len = row.len();
            let take = len.min(NL_SCAN);
            let start = if len > take {
                r.rng.integer_sup(len as i32) as usize
            } else {
                0
            };
            r.spend(take as u64 + 1);
            for k in 0..take {
                let c = row[(start + k) % len];
                if c == j || cv.fixed[c].is_some() {
                    continue;
                }
                if self.cnt[c] == 0 {
                    self.touched.push(c);
                }
                self.cnt[c] += 1;
            }
        }
        let lj = cv.col(j).len() as f64;
        let mut scored: Vec<(f64, usize)> = Vec::with_capacity(self.touched.len());
        for &c in &self.touched {
            let sim = f64::from(self.cnt[c]) / (lj * cv.col(c).len() as f64).sqrt();
            scored.push((sim, c));
            self.cnt[c] = 0;
        }
        let t = scored.len() as u64;
        r.spend(t * (1 + t.max(1).ilog2() as u64));
        scored.sort_by(|a, b| {
            b.0.total_cmp(&a.0)
                .then(cv.cost[a.1].total_cmp(&cv.cost[b.1]))
                .then(a.1.cmp(&b.1))
        });
        scored.truncate(NL_K);
        self.nl[j] = Some(scored.iter().map(|&(_, c)| c as u32).collect());
    }

    /// Exact weighted change and cost change of the swap (`j1` out, `j2` in).
    fn pair(&self, r: &mut Run, st: &mut State, j1: usize, j2: usize) -> (i64, f64) {
        let obj = st.obj;
        let d1 = wdelta(r, &self.w, st, j1);
        r.flip(st, j1);
        let d2 = wdelta(r, &self.w, st, j2);
        r.flip(st, j1);
        st.obj = obj;
        (d1 + d2, r.cv.cost[j2] - r.cv.cost[j1])
    }

    /// The best admissible move for a random violated row, if any.
    fn best_move(&mut self, r: &mut Run, st: &mut State, bound: f64) -> Option<Mv> {
        let cv = r.cv;
        let i = self.viol[r.rng.integer_sup(self.viol.len() as i32) as usize];
        let short = st.cov[i] < cv.lo[i];
        let row = cv.row(i);
        let len = row.len();
        let window = len.min(ROW_WINDOW);
        let mut singles: Vec<(i64, f64, usize)> = Vec::new();
        let mut scan = |s: &Self, r: &mut Run, st: &State, from: usize, to: usize| {
            let start = from;
            r.spend((to - from) as u64 + 1);
            let mut out = Vec::new();
            for k in start..to {
                let j = row[k];
                if cv.fixed[j].is_some() || st.x[j] == short || s.tabu[j] > s.it {
                    continue;
                }
                let dpen = wdelta(r, &s.w, st, j);
                let dobj = if st.x[j] { -cv.cost[j] } else { cv.cost[j] };
                out.push((dpen, dobj, j));
            }
            out
        };
        // the window starts at a random entry and wraps: two plain ranges
        let start = if len > window {
            r.rng.integer_sup(len as i32) as usize
        } else {
            0
        };
        let end = (start + window).min(len);
        singles.extend(scan(self, r, st, start, end));
        if end - start < window {
            singles.extend(scan(self, r, st, 0, window - (end - start)));
        }
        if singles.is_empty() && len > window {
            // the window held no candidate: read the rest of the row
            singles.extend(scan(self, r, st, 0, len));
        }
        let mut best: Option<Mv> = None;
        let mut ties = 0u32;
        let mut take =
            |mv: Mv, r: &mut Run, best: &mut Option<Mv>| match best.as_ref().map(|b| mv.key(b)) {
                None | Some(Ordering::Less) => {
                    *best = Some(mv);
                    ties = 1;
                }
                Some(Ordering::Equal) => {
                    ties += 1;
                    if r.rng.integer_sup(ties as i32) == 0 {
                        *best = Some(mv);
                    }
                }
                Some(Ordering::Greater) => {}
            };
        for &(dpen, dobj, j) in &singles {
            if st.obj + dobj <= bound {
                let mv = if st.x[j] {
                    Mv {
                        drop: j,
                        add: NONE,
                        dpen,
                        dobj,
                    }
                } else {
                    Mv {
                        drop: NONE,
                        add: j,
                        dpen,
                        dobj,
                    }
                };
                take(mv, r, &mut best);
            }
        }
        r.spend(singles.len() as u64 + 1);
        singles.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2)));
        for &(_, _, j) in singles.iter().take(TOP2) {
            self.neighbours(r, j);
            let list = self.nl[j].as_deref().unwrap_or(&[]);
            for &c in list {
                let c = c as usize;
                // the partner is in the state opposite to the move's own: `j` flips to
                // `!st.x[j]`, the partner flips the other way
                if st.x[c] == st.x[j] || self.tabu[c] > self.it {
                    continue;
                }
                let (j1, j2) = if st.x[j] { (j, c) } else { (c, j) };
                let dobj = cv.cost[j2] - cv.cost[j1];
                if st.obj + dobj > bound {
                    continue;
                }
                let (dpen, dobj) = self.pair(r, st, j1, j2);
                take(
                    Mv {
                        drop: j1,
                        add: j2,
                        dpen,
                        dobj,
                    },
                    r,
                    &mut best,
                );
            }
        }
        best
    }

    /// Weights of the violated rows grow by one.
    fn bump(&mut self, r: &mut Run) {
        r.spend(self.viol.len() as u64 + 1);
        for &i in &self.viol {
            self.w[i] += 1;
        }
    }

    /// Drops the redundant chosen columns, most expensive first (`greedy::reduce`).
    fn reduce(&mut self, r: &mut Run, st: &mut State) {
        let cv = r.cv;
        let mut chosen = self.sel.clone();
        chosen.sort_by(|&a, &b| cv.cost[b].total_cmp(&cv.cost[a]).then(a.cmp(&b)));
        let t = chosen.len() as u64;
        r.spend(t * (1 + t.max(1).ilog2() as u64));
        for j in chosen {
            let rows = cv.col(j);
            r.spend(rows.len() as u64 + 1);
            if rows.iter().all(|&i| st.cov[i] > cv.lo[i]) {
                self.apply(r, st, j);
            }
        }
    }

    /// Drops the chosen column with the highest `cost / (1 + weighted violation caused)`.
    /// False when no chosen column has a positive cost (the cost cannot go lower).
    fn drop_step(&mut self, r: &mut Run, st: &mut State) -> bool {
        let cv = r.cv;
        let mut pick: Option<(f64, usize)> = None;
        for k in 0..self.sel.len() {
            let j = self.sel[k];
            if cv.cost[j] <= 0.0 {
                continue;
            }
            let d = wdelta(r, &self.w, st, j).max(0);
            let score = cv.cost[j] / (1.0 + d as f64);
            if pick.is_none_or(|(s, _)| score > s) {
                pick = Some((score, j));
            }
        }
        match pick {
            Some((_, j)) => {
                self.apply(r, st, j);
                true
            }
            None => false,
        }
    }

    /// Test builds only: the incremental state and lists agree with a full recount, and no
    /// fixed column moved.
    #[cfg(test)]
    fn check(&self, r: &Run, st: &State) {
        let cv = r.cv;
        let fresh = State::from_x(cv, st.x.clone());
        assert_eq!(st.cov, fresh.cov, "row counts drifted");
        assert_eq!(st.viol, fresh.viol, "violation drifted");
        assert!(
            (st.obj - fresh.obj).abs() <= 1e-9 * fresh.obj.abs().max(1.0),
            "objective drifted: {} vs {}",
            st.obj,
            fresh.obj
        );
        assert_eq!(self.w.len(), cv.m);
        assert!(self.w.iter().all(|&w| w >= 1));
        let mut nv = 0;
        for i in 0..cv.m {
            let v = cv.viol(i, st.cov[i]) > 0;
            assert_eq!(v, self.vpos[i] != NONE, "row {i} in the violated list");
            if v {
                assert_eq!(self.viol[self.vpos[i]], i);
                nv += 1;
            }
        }
        assert_eq!(nv, self.viol.len());
        let mut ns = 0;
        for j in 0..cv.n {
            if let Some(v) = cv.fixed[j] {
                assert_eq!(st.x[j], v, "fixed column {j} moved");
                assert_eq!(self.spos[j], NONE);
            } else if st.x[j] {
                assert_eq!(self.sel[self.spos[j]], j);
                ns += 1;
            } else {
                assert_eq!(self.spos[j], NONE);
            }
        }
        assert_eq!(ns, self.sel.len());
    }

    /// Drops one random chosen column (when no admissible move exists).
    fn kick(&mut self, r: &mut Run, st: &mut State) {
        if !self.sel.is_empty() {
            let j = self.sel[r.rng.integer_sup(self.sel.len() as i32) as usize];
            self.apply(r, st, j);
        }
    }
}

/// The cost a move may not reach: below the incumbent by a relative `1e-9`.
fn bound(r: &Run) -> f64 {
    let b = r.best_obj();
    if b.is_finite() {
        b - 1e-9 * b.abs().max(1.0)
    } else {
        f64::INFINITY
    }
}

/// Runs the weighting local search.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    let cv = r.cv;
    if cv.m == 0 || cv.free_cols == 0 {
        return;
    }
    let mut st = match &r.best {
        Some(b) => b.clone(),
        None => State::new(cv),
    };
    if r.best.is_none() && (0..cv.m).any(|i| st.cov[i] > cv.up[i]) {
        // the fixings alone over-cover a row: no point exists
        return;
    }
    let start = st.clone();
    r.spend((cv.n + cv.nnz()) as u64);
    let mut s = Search::new(r, &st);
    let restart_after = restart_after(cv.m);
    let mut since = 0u64;
    let mut min_viol = st.viol;
    let stall_after = stall_after(cv.m);
    let mut idle = 0u64;
    let mut stalled = false;
    while !r.exhausted() {
        #[cfg(test)]
        s.check(r, &st);
        s.it += 1;
        since += 1;
        idle += 1;
        if stall_now(r.stall, idle, stall_after, st.viol) {
            stalled = true;
            break;
        }
        if st.viol == 0 {
            s.reduce(r, &mut st);
            if r.offer(&st, sink) {
                since = 0;
                idle = 0;
                // the objective recomputed by `offer`: the incremental one does not drift
                st.obj = r.best_obj();
            }
            if !s.drop_step(r, &mut st) {
                break;
            }
            min_viol = st.viol;
            continue;
        }
        if st.viol < min_viol {
            min_viol = st.viol;
            since = 0;
            if r.best.is_none() {
                idle = 0;
            }
        }
        if since > restart_after {
            st = r.best.clone().unwrap_or_else(|| start.clone());
            s.reset(r, &st);
            since = 0;
            if st.viol == 0 && !s.drop_step(r, &mut st) {
                break;
            }
            min_viol = st.viol;
            continue;
        }
        let b = bound(r);
        match s.best_move(r, &mut st, b) {
            Some(mv) if mv.dpen < 0 => {
                if mv.drop != NONE {
                    s.apply(r, &mut st, mv.drop);
                }
                if mv.add != NONE {
                    s.apply(r, &mut st, mv.add);
                }
            }
            Some(_) => s.bump(r),
            None => {
                s.bump(r);
                s.kick(r, &mut st);
            }
        }
    }
    #[cfg(test)]
    s.check(r, &st);
    if stalled {
        r.stop = "wls stall";
    } else if !r.exhausted() {
        r.stop = "wls";
    }
}

#[cfg(test)]
mod tests;
