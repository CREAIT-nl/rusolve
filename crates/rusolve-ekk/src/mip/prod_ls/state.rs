//! The search state and its evaluator: binaries in `y`, row activities, product
//! zero-counters, `try_move` (apply all, single-candidate repair of hard rows, chain at most
//! `MAX_CHAIN`, then judge), the undo log and the don't-look-bit queue.
//!
//! With every `mip_assign_ls*` option off the arithmetic, the work counting and the order of
//! the moves are those of the original `mip_prod_ls`; the extra bookkeeping (row kinds,
//! unassigned items, capacity excess) is integer counting and changes no float.

use super::detect::{self, NONE, RowKind};
use super::view::ModelView;
use super::{Cfg, MAX_CHAIN, MAX_NEIGH_ROW, eject};
use crate::util::highs_timer::HighsTimer;

/// Moves between two looks at the clock.
const POLL_MOVES: u32 = 4096;

/// Why the engine does not run on this model (now).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Decline {
    /// Neither gate passes: a property of the model, remembered under `mip_assign_ls`.
    Gate,
    /// No incumbent and no construction possible (or a malformed start).
    NoStart,
    /// The incumbent violates a row the search treats as hard.
    Infeasible,
}

/// Counters the driver copies into the solve statistics. Lanes count into their own pair.
#[derive(Default, Clone, Copy, Debug)]
pub(super) struct Counters {
    pub gate: u8,
    pub construct_calls: u64,
    pub construct_found: u64,
    pub bumps: u64,
    pub eject_tried: u64,
    pub eject_applied: u64,
    pub eject_capped: u64,
    pub empty_tried: u64,
    pub empty_applied: u64,
    pub ruin_tried: u64,
    pub ruin_applied: u64,
}

pub(super) struct State {
    pub n: usize,
    // non-link rows, row-wise
    pub rstart: Vec<usize>,
    pub rindex: Vec<usize>,
    pub rvalue: Vec<f64>,
    pub rlo: Vec<f64>,
    pub rup: Vec<f64>,
    // per free binary: its non-link rows
    pub cstart: Vec<usize>,
    pub crow: Vec<usize>,
    pub cval: Vec<f64>,
    pub free: Vec<bool>,
    pub cost: Vec<f64>,
    // products
    pub pcol: Vec<usize>,
    pub pcost: Vec<f64>,
    pub pstart: Vec<usize>,
    pub pparent: Vec<usize>,
    pub chstart: Vec<usize>,
    pub child: Vec<usize>,
    // set-partitioning rows of each free binary
    pub gstart: Vec<usize>,
    pub grow: Vec<usize>,
    // state
    pub y: Vec<u8>,
    pub act: Vec<f64>,
    pub zeros: Vec<u32>,
    pub obj: f64,
    pub tol: f64,
    // move scratch
    pub epoch: u32,
    pub fstamp: Vec<u32>,
    pub fval: Vec<u8>,
    pub flips: Vec<usize>,
    pub rstamp: Vec<u32>,
    pub dact: Vec<f64>,
    pub trows: Vec<usize>,
    pub pstamp: Vec<u32>,
    pub dz: Vec<i32>,
    pub tprods: Vec<usize>,
    pub queue: Vec<(usize, u8)>,
    pub work: u64,
    pub pend: Vec<usize>,
    // assignment structure (all `Hard` / NONE unless a `mip_assign_ls*` option is on)
    pub kind: Vec<RowKind>,
    /// Row is a set-partitioning row (`= 1`, unit coefficients on free binaries).
    pub partition: Vec<bool>,
    pub act_col: Vec<usize>,
    /// Largest positive coefficient of a capacity row normalised to `<=`.
    pub norm: Vec<f64>,
    /// Penalty weight of a capacity row.
    pub w: Vec<f64>,
    /// Per column: the choice row of a covered binary, else NONE.
    pub item: Vec<usize>,
    pub choice_rows: Vec<usize>,
    pub cap_rows: Vec<usize>,
    /// Partition rows with no member at 1.
    pub unassigned: usize,
    /// Capacity rows with excess.
    pub nviol: usize,
    /// Capacity rows are soft (`mip_assign_ls_penalty`).
    pub penalty: bool,
    /// Evaluate as if every row were hard, for the moment (construction asks for feasible
    /// options first).
    pub force_hard: bool,
    /// Ejection chains are on (`mip_assign_ls_eject`).
    pub eject: bool,
    /// Work spent in ejection chains in this call, and the most they may spend (the rest of the
    /// call budget is kept for the plain and penalised search).
    pub eject_work: u64,
    pub eject_cap: u64,
    /// Penalty change of the last evaluated move (0 unless `penalty`).
    pub dpen: f64,
    /// Mean |cost| of the free binaries and products: the unit of a weight bump.
    pub w0: f64,
    /// Number of capacity rows with an activation binary.
    pub n_act: usize,
    /// Stop a construction (not a descent) when `work` passes this.
    pub work_cap: u64,
    /// The clock and the time limit, polled by `descend` when set.
    pub clock: Option<(HighsTimer, f64)>,
    pub timed_out: bool,
    since_poll: u32,
    pub cnt: Counters,
}

impl State {
    pub(super) fn row(&self, i: usize) -> std::ops::Range<usize> {
        self.rstart[i]..self.rstart[i + 1]
    }

    /// Row `i` is soft in the move being evaluated.
    #[inline]
    fn soft_on(&self, i: usize) -> bool {
        self.penalty && !self.force_hard && self.kind[i] == RowKind::Capacity
    }

    /// Excess of activity `a` over the bounds of row `i`, 0 within the tolerance.
    pub(super) fn excess(&self, i: usize, a: f64) -> f64 {
        let e = (a - self.rup[i]).max(self.rlo[i] - a);
        if e > self.tol { e } else { 0.0 }
    }

    /// Weighted, normalised excess of capacity row `i` at activity `a`.
    pub(super) fn pen(&self, i: usize, a: f64) -> f64 {
        self.w[i] * self.excess(i, a) / self.norm[i]
    }

    /// A point that may go to the MIP: no capacity excess and no unassigned partition item.
    pub(super) fn feasible(&self) -> bool {
        self.nviol == 0 && self.unassigned == 0
    }

    /// The activity of `row` if column `col` were set to `val` (no change to the state).
    #[allow(dead_code)] // extension point for the lanes
    pub(super) fn activity_after(&self, row: usize, col: usize, val: u8) -> f64 {
        if !self.free[col] {
            return self.act[row];
        }
        let d = val as f64 - self.y[col] as f64;
        for k in self.cstart[col]..self.cstart[col + 1] {
            if self.crow[k] == row {
                return self.act[row] + self.cval[k] * d;
            }
        }
        self.act[row]
    }

    /// Evaluates moving the columns of `first` (and the repairs they force). Leaves the moved
    /// columns in `flips` / `fval`; returns the objective change, or None if infeasible. Under
    /// penalty the change of the penalty is left in `dpen`.
    pub(super) fn try_move(&mut self, first: &[(usize, u8)]) -> Option<f64> {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.fstamp.iter_mut().for_each(|s| *s = 0);
            self.rstamp.iter_mut().for_each(|s| *s = 0);
            self.pstamp.iter_mut().for_each(|s| *s = 0);
            self.epoch = 1;
        }
        let ep = self.epoch;
        self.flips.clear();
        self.trows.clear();
        self.pend.clear();
        self.queue.clear();
        self.queue.extend_from_slice(first);
        loop {
            // apply every queued move before judging any row
            while let Some((j, v)) = self.queue.pop() {
                if self.fstamp[j] == ep {
                    if self.fval[j] != v {
                        return None;
                    }
                    continue;
                }
                if self.y[j] == v {
                    continue;
                }
                if !self.free[j] || self.flips.len() >= MAX_CHAIN {
                    return None;
                }
                self.fstamp[j] = ep;
                self.fval[j] = v;
                self.flips.push(j);
                let d = v as f64 - self.y[j] as f64;
                for k in self.cstart[j]..self.cstart[j + 1] {
                    let i = self.crow[k];
                    if self.rstamp[i] != ep {
                        self.rstamp[i] = ep;
                        self.dact[i] = 0.0;
                        self.trows.push(i);
                    }
                    self.dact[i] += self.cval[k] * d;
                    self.pend.push(i);
                }
                self.work += (self.cstart[j + 1] - self.cstart[j]) as u64;
            }
            // repair the first row still violated; its repair may fix the others
            let mut repaired = false;
            while let Some(i) = self.pend.pop() {
                let na = self.act[i] + self.dact[i];
                let up = na > self.rup[i] + self.tol;
                let lo = na < self.rlo[i] - self.tol;
                if !up && !lo {
                    continue;
                }
                if self.soft_on(i) {
                    // a soft row may stay violated, but a move that overloads it while its
                    // activation binary is closed opens that binary
                    let a = self.act_col[i];
                    if self.excess(i, na) > 0.0
                        && a != NONE
                        && self.fstamp[a] != ep
                        && self.y[a] == 0
                    {
                        self.queue.push((a, 1));
                        repaired = true;
                        break;
                    }
                    continue;
                }
                let need = if up {
                    na - self.rup[i]
                } else {
                    self.rlo[i] - na
                };
                let r = self.row(i);
                if r.len() > super::MAX_SCAN {
                    return None;
                }
                self.work += r.len() as u64;
                let mut cand = None;
                for e in r {
                    let jj = self.rindex[e];
                    let a = self.rvalue[e];
                    if !self.free[jj] || self.fstamp[jj] == ep || a.abs() < need - self.tol {
                        continue;
                    }
                    // a move of jj that lowers (up) or raises (lo) the activity
                    let target = if (a > 0.0) == up { 0u8 } else { 1u8 };
                    if self.y[jj] == target {
                        continue;
                    }
                    if cand.is_some() {
                        return None;
                    }
                    cand = Some((jj, target));
                }
                self.queue.push(cand?);
                repaired = true;
                break;
            }
            if !repaired {
                break;
            }
        }
        let mut dpen = 0.0;
        for t in 0..self.trows.len() {
            let i = self.trows[t];
            let na = self.act[i] + self.dact[i];
            if self.soft_on(i) {
                // closing the activation binary is legal only when the row is empty
                let a = self.act_col[i];
                if a != NONE
                    && self.fstamp[a] == ep
                    && self.fval[a] == 0
                    && self.excess(i, na) > 0.0
                {
                    return None;
                }
                dpen += self.pen(i, na) - self.pen(i, self.act[i]);
                continue;
            }
            if na > self.rup[i] + self.tol || na < self.rlo[i] - self.tol {
                return None;
            }
        }
        self.dpen = dpen;
        let mut delta = 0.0;
        self.tprods.clear();
        for &j in &self.flips {
            let v = self.fval[j];
            delta += self.cost[j] * (v as f64 - self.y[j] as f64);
            let s: i32 = if v == 1 { -1 } else { 1 };
            for &p in &self.child[self.chstart[j]..self.chstart[j + 1]] {
                if self.pstamp[p] != ep {
                    self.pstamp[p] = ep;
                    self.dz[p] = 0;
                    self.tprods.push(p);
                }
                self.dz[p] += s;
            }
            self.work += (self.chstart[j + 1] - self.chstart[j]) as u64;
        }
        for &p in &self.tprods {
            let before = self.zeros[p] == 0;
            let after = self.zeros[p] as i32 + self.dz[p] == 0;
            if before != after {
                delta += if after { self.pcost[p] } else { -self.pcost[p] };
            }
        }
        Some(delta)
    }

    pub(super) fn apply_one(&mut self, j: usize, v: u8) {
        let d = v as f64 - self.y[j] as f64;
        for k in self.cstart[j]..self.cstart[j + 1] {
            let i = self.crow[k];
            let old = self.act[i];
            self.act[i] += self.cval[k] * d;
            match self.kind[i] {
                RowKind::Hard => {}
                RowKind::Capacity => {
                    let new = self.act[i];
                    if (self.excess(i, old) > 0.0) != (self.excess(i, new) > 0.0) {
                        if self.excess(i, new) > 0.0 {
                            self.nviol += 1;
                        } else {
                            self.nviol -= 1;
                        }
                    }
                }
                RowKind::Choice => {
                    if self.partition[i] {
                        let new = self.act[i];
                        if (old < 0.5) != (new < 0.5) {
                            if new < 0.5 {
                                self.unassigned += 1;
                            } else {
                                self.unassigned -= 1;
                            }
                        }
                    }
                }
            }
        }
        for &p in &self.child[self.chstart[j]..self.chstart[j + 1]] {
            if v == 1 {
                self.zeros[p] -= 1;
            } else {
                self.zeros[p] += 1;
            }
        }
        self.y[j] = v;
    }

    /// Applies the last evaluated move; logs the old values in `undo`.
    pub(super) fn apply_last(&mut self, delta: f64, undo: &mut Vec<(usize, u8)>) {
        let flips = std::mem::take(&mut self.flips);
        for &j in &flips {
            undo.push((j, self.y[j]));
            let v = self.fval[j];
            self.apply_one(j, v);
        }
        self.flips = flips;
        self.obj += delta;
    }

    /// Sets free binary `col` to `val` with no feasibility check: activities, product
    /// counters, the objective, and the unassigned and excess counts follow; the old value is
    /// logged in `undo`. Does not queue anything. Returns whether the value changed.
    #[allow(dead_code)] // extension point for the lanes
    pub(super) fn force(&mut self, col: usize, val: u8, undo: &mut Vec<(usize, u8)>) -> bool {
        if !self.free[col] || self.y[col] == val {
            return false;
        }
        let mut delta = self.cost[col] * (val as f64 - self.y[col] as f64);
        let s: i32 = if val == 1 { -1 } else { 1 };
        for &p in &self.child[self.chstart[col]..self.chstart[col + 1]] {
            let before = self.zeros[p] == 0;
            let after = self.zeros[p] as i32 + s == 0;
            if before != after {
                delta += if after { self.pcost[p] } else { -self.pcost[p] };
            }
        }
        undo.push((col, self.y[col]));
        self.apply_one(col, val);
        self.obj += delta;
        true
    }

    /// Reverts the entries of `undo` past `mark`, newest first, and truncates the log. The
    /// objective is not logged: the caller restores `obj` from a value it saved.
    #[allow(dead_code)] // extension point for the lanes
    pub(super) fn undo_to(&mut self, undo: &mut Vec<(usize, u8)>, mark: usize) {
        while undo.len() > mark {
            let (j, v) = undo.pop().expect("length checked");
            self.apply_one(j, v);
        }
    }

    /// The candidate first moves of column `j`.
    pub(super) fn moves_of(&self, j: usize, out: &mut Vec<(usize, u8)>) {
        out.clear();
        if self.y[j] == 0 {
            out.push((j, 1));
            return;
        }
        let g = &self.grow[self.gstart[j]..self.gstart[j + 1]];
        if g.is_empty() {
            out.push((j, 0));
            return;
        }
        for &i in g {
            for e in self.row(i) {
                let jj = self.rindex[e];
                if jj != j && self.free[jj] {
                    out.push((jj, 1));
                }
            }
        }
    }

    /// The first move that takes `j` to its rounded LP value: a 0 goes to 1 (repairs drop the
    /// old member of its set-partitioning rows); a 1 hands over to the partner the LP likes most.
    pub(super) fn toward(
        &self,
        j: usize,
        lp: &[f64],
        mv: &mut Vec<(usize, u8)>,
    ) -> [(usize, u8); 2] {
        if self.y[j] == 0 {
            return [(j, 1), (j, 1)];
        }
        self.moves_of(j, mv);
        match mv
            .iter()
            .filter(|m| m.0 != j)
            .max_by(|a, b| lp[a.0].total_cmp(&lp[b.0]))
        {
            Some(&m) => [(j, 0), m],
            None => [(j, 0), (j, 0)],
        }
    }

    /// Best improving move of `j`, applied. Returns whether one was applied. Under penalty a
    /// move improves when objective plus penalty falls. When `j` has none and ejection chains
    /// are on, `eject::chain` tries one.
    pub(super) fn improve(
        &mut self,
        j: usize,
        undo: &mut Vec<(usize, u8)>,
        mv: &mut Vec<(usize, u8)>,
    ) -> bool {
        self.moves_of(j, mv);
        let tol = 1e-9 * (1.0 + self.obj.abs());
        let mut best: Option<(f64, [(usize, u8); 2])> = None;
        for &m in mv.iter() {
            // a swap is (other, 1) plus (j, 0)
            let pair = if m.0 == j { [m, m] } else { [(j, 0), m] };
            if let Some(d) = self.try_move(&pair) {
                let d = if self.penalty { d + self.dpen } else { d };
                if d < -tol && best.is_none_or(|b| d < b.0) {
                    best = Some((d, pair));
                }
            }
        }
        let Some((_, pair)) = best else {
            if !self.eject || self.eject_work >= self.eject_cap {
                return false;
            }
            let w0 = self.work;
            let found = eject::chain(self, j, undo, mv);
            self.eject_work += self.work - w0;
            return found;
        };
        let d = self
            .try_move(&pair)
            .expect("re-evaluating an accepted move");
        self.apply_last(d, undo);
        true
    }

    pub(super) fn push_neighbours(
        &self,
        j: usize,
        inq: &mut [bool],
        q: &mut std::collections::VecDeque<usize>,
    ) {
        let mut push = |c: usize| {
            if self.free[c] && !inq[c] {
                inq[c] = true;
                q.push_back(c);
            }
        };
        push(j);
        for k in self.cstart[j]..self.cstart[j + 1] {
            let r = self.row(self.crow[k]);
            if r.len() <= MAX_NEIGH_ROW {
                for e in r {
                    push(self.rindex[e]);
                }
            }
        }
        for &p in &self.child[self.chstart[j]..self.chstart[j + 1]] {
            for &c in &self.pparent[self.pstart[p]..self.pstart[p + 1]] {
                push(c);
            }
        }
    }

    /// Whether the clock says stop; looks every `POLL_MOVES` calls, only when a clock is set.
    pub(super) fn poll(&mut self) -> bool {
        let Some((timer, limit)) = &self.clock else {
            return false;
        };
        self.since_poll += 1;
        if self.since_poll >= POLL_MOVES {
            self.since_poll = 0;
            if timer.read() >= *limit {
                self.timed_out = true;
            }
        }
        self.timed_out
    }

    /// Descends from the current point until no queued column improves.
    pub(super) fn descend(
        &mut self,
        q: &mut std::collections::VecDeque<usize>,
        inq: &mut [bool],
        undo: &mut Vec<(usize, u8)>,
        budget: u64,
    ) {
        let mut mv = Vec::new();
        while let Some(j) = q.pop_front() {
            inq[j] = false;
            if self.work > budget || self.poll() {
                q.clear();
                inq.iter_mut().for_each(|b| *b = false);
                return;
            }
            let start = undo.len();
            if self.improve(j, undo, &mut mv) {
                for t in start..undo.len() {
                    let c = undo[t].0;
                    self.push_neighbours(c, inq, q);
                }
            }
        }
    }

    pub(super) fn solution(&self, base: &[f64]) -> Vec<f64> {
        let mut x = base.to_vec();
        for j in 0..self.n {
            if self.free[j] {
                x[j] = self.y[j] as f64;
            }
        }
        for (p, &c) in self.pcol.iter().enumerate() {
            x[c] = if self.zeros[p] == 0 { 1.0 } else { 0.0 };
        }
        x
    }

    /// Builds the search state from the incumbent (or, with `cfg.construct` and no incumbent,
    /// from the all-zero point of the free binaries), or says why not.
    pub(super) fn build(v: &ModelView, cfg: &Cfg) -> Result<State, Decline> {
        State::build_gate(v, cfg, &mut 0)
    }

    /// `build`, also reporting the gate value (see `detect::gate`) once it is computed, so a
    /// decline after the gate is not mistaken for a gate decline.
    pub(super) fn build_gate(v: &ModelView, cfg: &Cfg, gate: &mut u8) -> Result<State, Decline> {
        let (n, m) = (v.n, v.m);
        if n == 0 || m == 0 {
            return Err(Decline::Gate);
        }
        let constructing = v.inc.len() != n;
        if constructing && !(cfg.construct && v.inc.is_empty()) {
            return Err(Decline::NoStart);
        }
        let cols = detect::columns(v);
        let prod = detect::products(v, &cols);
        let np = prod.pcol.len();
        let free: Vec<bool> = (0..n)
            .map(|j| {
                prod.is_bin[j] && !prod.is_prod[j] && v.dom_lower[j] == 0.0 && v.dom_upper[j] == 1.0
            })
            .collect();
        let stru = cfg
            .any_new()
            .then(|| detect::structure(v, &free, &prod.link_row));
        let g = detect::gate(v, np, stru.as_ref());
        *gate = g;
        let runs = if cfg.any_new() {
            (cfg.prod_ls && g & 1 != 0) || (cfg.assign_ls && g != 0)
        } else {
            g & 1 != 0
        };
        if !runs {
            return Err(Decline::Gate);
        }
        if constructing
            && !(0..n).all(|j| free[j] || prod.is_prod[j] || v.dom_lower[j] == v.dom_upper[j])
        {
            return Err(Decline::NoStart);
        }
        let (ars, ari, arv, rlo, rup) = (&v.ars, &v.ari, &v.arv, &v.rlo, &v.rup);
        let link_row = &prod.link_row;
        let (pcol, pcost, pstart, pparent) = (prod.pcol, prod.pcost, prod.pstart, prod.pparent);
        let is_prod = &prod.is_prod;
        let cost = v.cost.clone();
        // the value a column that is not a free binary keeps
        let held = |c: usize| -> f64 {
            if constructing {
                v.dom_lower[c]
            } else {
                v.inc[c]
            }
        };

        // non-link rows, row-wise, and the free binaries' column view of them
        let mut rstart = vec![0usize; m + 1];
        let mut rindex = Vec::new();
        let mut rvalue = Vec::new();
        for i in 0..m {
            if !link_row[i] {
                for k in ars[i]..ars[i + 1] {
                    rindex.push(ari[k]);
                    rvalue.push(arv[k]);
                }
            }
            rstart[i + 1] = rindex.len();
        }
        // column view of the non-link rows of the free binaries, by one row-wise pass (the rows
        // of a column come out in increasing order, as in `cols.rows`)
        let mut cstart = vec![0usize; n + 1];
        for j in 0..n {
            let kept = if free[j] {
                cols.rows[cols.cnt[j]..cols.cnt[j + 1]]
                    .iter()
                    .filter(|&&i| !link_row[i])
                    .count()
            } else {
                0
            };
            cstart[j + 1] = cstart[j] + kept;
        }
        let mut crow = vec![0usize; cstart[n]];
        let mut cval = vec![0.0; cstart[n]];
        let mut cfill = cstart.clone();
        for i in 0..m {
            if link_row[i] {
                continue;
            }
            for k in ars[i]..ars[i + 1] {
                let c = ari[k];
                if free[c] {
                    crow[cfill[c]] = i;
                    cval[cfill[c]] = arv[k];
                    cfill[c] += 1;
                }
            }
        }
        // children: products of each binary
        let mut chcnt = vec![0usize; n + 1];
        for &y in &pparent {
            chcnt[y + 1] += 1;
        }
        for j in 0..n {
            chcnt[j + 1] += chcnt[j];
        }
        let mut child = vec![0usize; chcnt[n]];
        let mut cf = chcnt.clone();
        for p in 0..np {
            for &y in &pparent[pstart[p]..pstart[p + 1]] {
                child[cf[y]] = p;
                cf[y] += 1;
            }
        }
        // set-partitioning rows
        let mut gstart = vec![0usize; n + 1];
        let mut grow = Vec::new();
        let is_gub: Vec<bool> = (0..m)
            .map(|i| {
                let r = rstart[i]..rstart[i + 1];
                // with the assignment structure an option fixed by the domain drops out
                let gone =
                    |c: usize| stru.is_some() && !free[c] && v.dom_lower[c] == v.dom_upper[c];
                r.clone().filter(|&k| !gone(rindex[k])).count() > 1
                    && rlo[i] == 1.0
                    && rup[i] == 1.0
                    && r.clone()
                        .all(|k| gone(rindex[k]) || (rvalue[k] == 1.0 && free[rindex[k]]))
            })
            .collect();
        for j in 0..n {
            if free[j] {
                for k in cstart[j]..cstart[j + 1] {
                    if is_gub[crow[k]] {
                        grow.push(crow[k]);
                    }
                }
            }
            gstart[j + 1] = grow.len();
        }

        // state from the incumbent
        let tol = v.feastol * 0.5;
        let mut y = vec![0u8; n];
        if !constructing {
            for j in 0..n {
                if free[j] {
                    y[j] = (v.inc[j] > 0.5) as u8;
                }
            }
        }
        let kind = stru
            .as_ref()
            .map_or_else(|| vec![RowKind::Hard; m], |s| s.kind.clone());
        let mut act = vec![0.0; m];
        let (mut unassigned, mut nviol) = (0usize, 0usize);
        for i in 0..m {
            if link_row[i] {
                continue;
            }
            let mut a = 0.0;
            for k in rstart[i]..rstart[i + 1] {
                let c = rindex[k];
                a += rvalue[k] * if free[c] { y[c] as f64 } else { held(c) };
            }
            if a > rup[i] + tol || a < rlo[i] - tol {
                // a partition row with no member yet is an unassigned item, not an error
                if constructing && kind[i] == RowKind::Choice && is_gub[i] && a == 0.0 {
                    unassigned += 1;
                } else {
                    return Err(Decline::Infeasible);
                }
            } else if kind[i] == RowKind::Choice && is_gub[i] && a < 0.5 {
                unassigned += 1;
            }
            act[i] = a;
        }
        let zeros: Vec<u32> = (0..np)
            .map(|p| {
                pparent[pstart[p]..pstart[p + 1]]
                    .iter()
                    .filter(|&&q| y[q] == 0)
                    .count() as u32
            })
            .collect();
        let mut obj = 0.0;
        for j in 0..n {
            if !is_prod[j] {
                obj += cost[j] * if free[j] { y[j] as f64 } else { held(j) };
            }
        }
        for p in 0..np {
            if zeros[p] == 0 {
                obj += pcost[p];
            }
        }
        // penalty unit: mean |cost| over the free binaries and the products with a cost
        let (mut s, mut c) = (0.0, 0usize);
        for j in 0..n {
            if (free[j] || is_prod[j]) && cost[j] != 0.0 {
                s += cost[j].abs();
                c += 1;
            }
        }
        let w0 = if c > 0 { s / c as f64 } else { 1.0 };
        let (act_col, norm, item, choice_rows, cap_rows, n_act) = match stru {
            Some(s) => (
                s.act_col,
                s.norm,
                s.item,
                s.choice_rows,
                s.cap_rows,
                s.n_act,
            ),
            None => (
                vec![NONE; m],
                vec![1.0; m],
                vec![NONE; n],
                vec![],
                vec![],
                0,
            ),
        };
        let mut st = State {
            n,
            rstart,
            rindex,
            rvalue,
            rlo: rlo.clone(),
            rup: rup.clone(),
            cstart,
            crow,
            cval,
            free,
            cost,
            pcol,
            pcost,
            pstart,
            pparent,
            chstart: chcnt,
            child,
            gstart,
            grow,
            y,
            act,
            zeros,
            obj,
            tol,
            epoch: 0,
            fstamp: vec![0; n],
            fval: vec![0; n],
            flips: Vec::new(),
            rstamp: vec![0; m],
            dact: vec![0.0; m],
            trows: Vec::new(),
            pstamp: vec![0; np],
            dz: vec![0; np],
            tprods: Vec::new(),
            queue: Vec::new(),
            work: 0,
            pend: Vec::new(),
            kind,
            partition: is_gub,
            act_col,
            norm,
            w: vec![w0; m],
            item,
            choice_rows,
            cap_rows,
            unassigned,
            nviol,
            penalty: cfg.penalty,
            force_hard: false,
            eject: cfg.eject,
            eject_work: 0,
            eject_cap: u64::MAX,
            dpen: 0.0,
            w0,
            n_act,
            work_cap: u64::MAX,
            clock: None,
            timed_out: false,
            since_poll: 0,
            cnt: Counters {
                gate: g,
                ..Counters::default()
            },
        };
        // capacity rows already in excess (a start that is not feasible for them)
        for t in 0..st.cap_rows.len() {
            let i = st.cap_rows[t];
            if st.excess(i, st.act[i]) > 0.0 {
                nviol += 1;
            }
        }
        st.nviol = nviol;
        Ok(st)
    }
}

#[cfg(test)]
mod tests {
    use super::super::test_util;
    use super::*;

    #[test]
    fn force_and_undo_restore_activities_and_counts_exactly() {
        let mut st = test_util::tiny_binpack_state(&[4.0, 4.0, 3.0, 3.0], 2, 10.0, true);
        assert_eq!(st.unassigned, 4);
        let (act0, y0, u0, v0, obj0) = (
            st.act.clone(),
            st.y.clone(),
            st.unassigned,
            st.nviol,
            st.obj,
        );
        let mut undo = Vec::new();
        // all four items into bin 0, then open it: 14 against capacity 10
        for (c, v) in [(0usize, 1u8), (2, 1), (4, 1), (6, 1), (8, 1)] {
            assert!(st.force(c, v, &mut undo));
        }
        assert!(!st.force(6, 1, &mut undo), "no change, no log");
        assert_eq!(undo.len(), 5);
        assert_eq!(st.unassigned, 0);
        assert_eq!(
            st.nviol, 1,
            "4 + 4 + 3 + 3 against capacity 10 with y_0 open"
        );
        assert_eq!(st.obj, 1.0);
        st.undo_to(&mut undo, 2);
        assert_eq!(undo.len(), 2);
        assert_eq!(st.unassigned, 2);
        st.undo_to(&mut undo, 0);
        st.obj = obj0;
        assert_eq!(st.act, act0);
        assert_eq!(st.y, y0);
        assert_eq!((st.unassigned, st.nviol), (u0, v0));
    }

    #[test]
    fn activity_after_matches_apply() {
        let mut st = test_util::tiny_binpack_state(&[4.0, 3.0], 2, 10.0, true);
        let cap0 = st.cap_rows[0];
        let after = st.activity_after(cap0, 0, 1);
        assert_eq!(after, 4.0);
        assert_eq!(st.activity_after(cap0, 1, 1), 0.0, "column of another bin");
        let mut undo = Vec::new();
        st.force(0, 1, &mut undo);
        assert_eq!(st.act[cap0], after);
    }

    #[test]
    fn a_soft_move_that_overloads_a_closed_bin_opens_it() {
        let mut st = test_util::tiny_binpack_state(&[4.0, 3.0], 2, 10.0, true);
        let d = st.try_move(&[(0, 1)]).expect("soft rows never reject");
        // x_00 = 1 repaired by opening y_0: objective +1
        assert_eq!(d, 1.0);
        assert!(st.flips.contains(&4));
        assert_eq!(st.dpen, 0.0);
        // closing it again while the row is loaded is not legal
        let mut undo = Vec::new();
        let d = st.try_move(&[(0, 1)]).unwrap();
        st.apply_last(d, &mut undo);
        assert!(st.try_move(&[(4, 0)]).is_none());
    }

    #[test]
    fn a_ge_form_capacity_row_opens_and_keeps_its_activation_binary() {
        // 10 y_j - 4 x_0j - 3 x_1j >= 0 for two bins
        let mut b = test_util::Mb::new();
        for _ in 0..4 {
            b.bin(0.0);
        }
        for _ in 0..2 {
            b.bin(1.0);
        }
        b.row(&[(0, 1.0), (1, 1.0)], 1.0, 1.0);
        b.row(&[(2, 1.0), (3, 1.0)], 1.0, 1.0);
        for j in 0..2 {
            b.row(
                &[(j, -4.0), (2 + j, -3.0), (4 + j, 10.0)],
                0.0,
                f64::INFINITY,
            );
        }
        let cfg = Cfg {
            assign_ls: true,
            construct: true,
            penalty: true,
            ..Cfg::default()
        };
        let mut st = State::build(&b.view(), &cfg).expect("admitted");
        let d = st.try_move(&[(0, 1)]).expect("soft rows never reject");
        assert_eq!(d, 1.0, "x_00 opens y_0");
        assert!(st.flips.contains(&4));
        let mut undo = Vec::new();
        st.apply_last(d, &mut undo);
        assert!(st.try_move(&[(4, 0)]).is_none(), "a loaded bin stays open");
    }

    #[test]
    fn an_option_fixed_at_zero_does_not_hide_the_structure() {
        let mut v = test_util::binpack(&[4.0, 3.0, 3.0], 3, 10.0);
        v.dom_upper[2] = 0.0;
        let cfg = Cfg {
            assign_ls: true,
            construct: true,
            penalty: true,
            ..Cfg::default()
        };
        let st = State::build(&v, &cfg).expect("still admitted");
        assert_eq!(st.cnt.gate, 2);
        assert_eq!(st.cap_rows.len(), 3);
        assert_eq!(st.unassigned, 3);
        // fixed at 1: the item is placed, its capacity use is a constant
        let mut v = test_util::binpack(&[4.0, 3.0, 3.0], 3, 10.0);
        v.dom_lower[2] = 1.0;
        v.dom_lower[11] = 1.0; // and its bin is open
        let st = State::build(&v, &cfg).expect("still admitted");
        assert_eq!(st.cnt.gate, 2);
        assert_eq!(st.unassigned, 2);
    }
}
