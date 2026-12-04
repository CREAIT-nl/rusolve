//! Lane `eject`: ejection chains for capacity-blocked shifts (`mip_assign_ls_eject`).
//!
//! A covered column `j` (item `i`, currently at 0) has no improving simple move. Shift item `i`
//! to option `j` (the head move). If that overloads a capacity row, eject an item from the most
//! overloaded row to another option of its own item (or, for a packing item, to "unassigned");
//! if the new option overloads another row the chain goes on. A complete chain is judged as one
//! `State::try_move` in the current mode (penalised score when the penalty is on).
//!
//! Sources: Yagiura, Ibaraki and Glover, "An ejection chain approach for the generalized
//! assignment problem", INFORMS J. Computing 16 (2004) 133-151 (chain of shifts that each
//! overload the next machine, bounded depth and branching); Glover, "Ejection chains, reference
//! structures and alternating path methods for traveling salesman problems", Discrete Appl.
//! Math. 65 (1996) 223-253. Candidate ranking by the objective change of the ejected item's
//! best reassignment follows the GAP shift neighbourhoods of the first reference.

use super::detect::{NONE, RowKind};
use super::state::State;

/// Ejections in one chain: a chain of three moves already reaches the cases that a shift plus
/// one swap cannot, and the cost per call grows with BRANCH^DEPTH.
const DEPTH: usize = 3;
/// Candidates tried at each level, best key first: keeps the tree small and the order fixed.
const BRANCH: usize = 4;
/// Cells (matrix entries and product links inspected) after which a call starts no further
/// candidate scan: bounds the cost of a failed call on a long knapsack row. A scan that began
/// below the cap runs to its end and its best candidates are still judged.
const CELLS: u64 = 4096;
/// Members of an overloaded row whose targets are scanned: the ones that free the most weight.
/// Bounds the scan of a long row (every member would cost its item's options and product links).
const SCAN: usize = BRANCH;

/// One ejection: item at column `k` leaves for column `t` (`NONE`: unassigned).
struct Cand {
    k: usize,
    t: usize,
    /// Objective change estimate of the reassignment (cost and product terms).
    delta: f64,
    /// Weight that `k` frees in the overloaded row.
    freed: f64,
}

struct Chain<'a> {
    st: &'a mut State,
    undo: &'a mut Vec<(usize, u8)>,
    cells: u64,
    /// A scan was refused because the call had reached CELLS.
    capped: bool,
    built: bool,
    /// Tolerance of the activity comparisons (the state's) and of the score test.
    act_tol: f64,
    obj_tol: f64,
}

/// Row `i` as a `<=` row: the sign that turns it into one, and its bound; None if it is not a
/// capacity row.
fn le_form(st: &State, i: usize) -> Option<(f64, f64)> {
    if st.kind[i] != RowKind::Capacity {
        return None;
    }
    if st.rup[i].is_finite() {
        Some((1.0, st.rup[i]))
    } else if st.rlo[i].is_finite() {
        Some((-1.0, -st.rlo[i]))
    } else {
        None
    }
}

fn delta_of(deltas: &[(usize, f64)], i: usize) -> f64 {
    deltas.iter().find(|d| d.0 == i).map_or(0.0, |d| d.1)
}

/// Adds the change of setting `col` to `val` to the pending activity changes of the capacity
/// rows.
fn add_col(st: &State, deltas: &mut Vec<(usize, f64)>, col: usize, val: u8) {
    let d = val as f64 - st.y[col] as f64;
    for k in st.cstart[col]..st.cstart[col + 1] {
        let i = st.crow[k];
        if st.kind[i] != RowKind::Capacity {
            continue;
        }
        match deltas.iter_mut().find(|e| e.0 == i) {
            Some(e) => e.1 += st.cval[k] * d,
            None => deltas.push((i, st.cval[k] * d)),
        }
    }
}

impl Chain<'_> {
    /// The row that the chain so far loads most (normalised excess), or NONE. Only rows whose
    /// activity the chain raised count: an excess that was already there is not the chain's.
    fn worst(&self, deltas: &[(usize, f64)]) -> usize {
        let mut best = (self.act_tol, NONE);
        for &(i, d) in deltas {
            let Some((sg, b)) = le_form(self.st, i) else {
                continue;
            };
            if sg * d <= self.act_tol {
                continue;
            }
            let ex = sg * (self.st.act[i] + d) - b;
            if ex > self.act_tol {
                let nx = ex / self.st.norm[i];
                if nx > best.0 || (nx == best.0 && i < best.1) {
                    best = (nx, i);
                }
            }
        }
        best.1
    }

    /// Judges the chain `moves` as one move; applies it when the score strictly falls.
    fn evaluate(&mut self, moves: &[(usize, u8)]) -> bool {
        if !self.built {
            self.built = true;
            self.st.cnt.eject_tried += 1;
        }
        self.cells += moves.len() as u64;
        let Some(d) = self.st.try_move(moves) else {
            return false;
        };
        let score = if self.st.penalty { d + self.st.dpen } else { d };
        if score < -self.obj_tol {
            self.st.apply_last(d, self.undo);
            self.st.cnt.eject_applied += 1;
            return true;
        }
        false
    }

    /// The ejection candidates of row `r`, best key first (at most BRANCH).
    fn candidates(
        &mut self,
        r: usize,
        moves: &[(usize, u8)],
        deltas: &[(usize, f64)],
        depth: usize,
    ) -> Vec<Cand> {
        let st = &*self.st;
        let (sg, _) = le_form(st, r).expect("a capacity row");
        let touched = |c: usize| moves.iter().any(|m| m.0 == c);
        let mut out: Vec<Cand> = Vec::new();
        self.cells += st.row(r).len() as u64;
        // rank the members by the weight they free (cheap key), then scan only the best SCAN
        let mut members: Vec<(usize, f64)> = Vec::new();
        for e in st.row(r) {
            let k = st.rindex[e];
            let freed = sg * st.rvalue[e];
            if freed <= 0.0 || !st.free[k] || st.y[k] != 1 || touched(k) || st.item[k] == NONE {
                continue;
            }
            members.push((k, freed));
        }
        members.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        members.truncate(SCAN);
        for (k, freed) in members {
            let ir = st.item[k];
            // best target with room, best target that overloads another row (extends the chain)
            let mut room: Option<(f64, usize)> = None;
            let mut over: Option<(f64, usize)> = None;
            let loss = |k: usize| -> f64 {
                -st.cost[k]
                    + st.child[st.chstart[k]..st.chstart[k + 1]]
                        .iter()
                        .filter(|&&p| st.zeros[p] == 0)
                        .map(|&p| -st.pcost[p])
                        .sum::<f64>()
            };
            let base = loss(k);
            self.cells += 1 + (st.chstart[k + 1] - st.chstart[k]) as u64;
            if !st.partition[ir] {
                // a packing item may stay unassigned
                room = Some((base, NONE));
            }
            for e2 in st.row(ir) {
                let t = st.rindex[e2];
                if t == k || !st.free[t] || st.y[t] != 0 || touched(t) {
                    continue;
                }
                self.cells += 1
                    + (st.cstart[t + 1] - st.cstart[t]) as u64
                    + (st.chstart[t + 1] - st.chstart[t]) as u64;
                let mut enters_r = false;
                let mut fits = true;
                for q in st.cstart[t]..st.cstart[t + 1] {
                    let i2 = st.crow[q];
                    if i2 == r {
                        enters_r = true;
                        break;
                    }
                    if let Some((sg2, b2)) = le_form(st, i2)
                        && sg2 * (st.act[i2] + delta_of(deltas, i2) + st.cval[q]) > b2 + st.tol
                    {
                        fits = false;
                    }
                }
                if enters_r {
                    continue;
                }
                let gain = st.child[st.chstart[t]..st.chstart[t + 1]]
                    .iter()
                    .filter(|&&p| st.zeros[p] == 1)
                    .map(|&p| st.pcost[p])
                    .sum::<f64>();
                let d = base + st.cost[t] + gain;
                let slot = if fits { &mut room } else { &mut over };
                if slot.is_none_or(|b| d < b.0) {
                    *slot = Some((d, t));
                }
            }
            if let Some((d, t)) = room {
                out.push(Cand {
                    k,
                    t,
                    delta: d,
                    freed,
                });
            }
            if depth + 1 < DEPTH
                && let Some((d, t)) = over
            {
                out.push(Cand {
                    k,
                    t,
                    delta: d,
                    freed,
                });
            }
        }
        out.sort_by(|a, b| {
            a.delta
                .total_cmp(&b.delta)
                .then(b.freed.total_cmp(&a.freed))
                .then(a.k.cmp(&b.k))
                .then(a.t.cmp(&b.t))
        });
        out.truncate(BRANCH);
        out
    }

    /// Extends the chain `moves` (whose pending activity changes are `deltas`) until no row it
    /// loaded is overloaded, or DEPTH ejections are made; judges each complete chain.
    fn expand(
        &mut self,
        moves: &mut Vec<(usize, u8)>,
        deltas: &[(usize, f64)],
        depth: usize,
    ) -> bool {
        let r = self.worst(deltas);
        if r == NONE {
            return depth > 0 && self.evaluate(moves);
        }
        if depth == DEPTH {
            // a hard row cannot stay overloaded; a soft one is paid for in the score
            return self.st.penalty && self.evaluate(moves);
        }
        if self.cells >= CELLS {
            self.capped = true;
            return false;
        }
        for c in self.candidates(r, moves, deltas, depth) {
            let mark = moves.len();
            let mut d2 = deltas.to_vec();
            add_col(self.st, &mut d2, c.k, 0);
            moves.push((c.k, 0));
            if c.t != NONE {
                add_col(self.st, &mut d2, c.t, 1);
                moves.push((c.t, 1));
            }
            if self.expand(moves, &d2, depth + 1) {
                return true;
            }
            moves.truncate(mark);
        }
        false
    }
}

/// Called from `State::improve(j)` when `mip_assign_ls_eject` is on and `j` has no improving
/// simple move. Applies an improving chain (logging `undo`) and returns true, or changes
/// nothing and returns false. Counts into `st.cnt.eject_tried` / `eject_applied`.
pub(super) fn chain(
    st: &mut State,
    j: usize,
    undo: &mut Vec<(usize, u8)>,
    mv: &mut Vec<(usize, u8)>,
) -> bool {
    if !st.free[j] || st.y[j] != 0 || st.item[j] == NONE {
        return false;
    }
    // head move: j in, the current member of its item out
    mv.clear();
    mv.push((j, 1));
    let ir = st.item[j];
    st.work += st.row(ir).len() as u64;
    if let Some(c) = st
        .row(ir)
        .map(|e| st.rindex[e])
        .find(|&c| c != j && st.free[c] && st.y[c] == 1)
    {
        mv.push((c, 0));
    }
    let mut deltas = Vec::new();
    for &(c, v) in mv.iter() {
        add_col(st, &mut deltas, c, v);
    }
    let mut ctx = Chain {
        obj_tol: 1e-9 * (1.0 + st.obj.abs()),
        act_tol: st.tol,
        st,
        undo,
        cells: 0,
        capped: false,
        built: false,
    };
    let found = ctx.worst(&deltas) != NONE && ctx.expand(mv, &deltas, 0);
    // the scans count against the work budget, so the search stays deterministic and bounded
    if ctx.capped {
        ctx.st.cnt.eject_capped += 1;
    }
    ctx.st.work += ctx.cells;
    found
}

#[cfg(test)]
mod tests {
    use super::super::state::State;
    use super::super::test_util::gap;
    use super::*;

    /// Column of item `i` on agent `a` in `gap` models with `agents` agents.
    fn col(i: usize, a: usize, agents: usize) -> usize {
        i * agents + a
    }

    /// A state with ejection chains on, starting from `at[i]` = agent of item i.
    fn state(cost: &[Vec<f64>], w: f64, cap: f64, agents: usize, at: &[usize]) -> State {
        let items = cost.len();
        let weight = vec![vec![w; agents]; items];
        let mut v = gap(cost, &weight, &vec![cap; agents]);
        v.inc = vec![0.0; items * agents];
        for (i, &a) in at.iter().enumerate() {
            v.inc[col(i, a, agents)] = 1.0;
        }
        let mut st = State::for_test(&v);
        st.eject = true;
        st
    }

    /// Items 0 and 1 fill agent 0, item 2 sits alone on agent 1 and wants agent 0.
    fn depth_one() -> State {
        let cost = vec![vec![1.0, 2.0], vec![1.0, 1.5], vec![0.0, 10.0]];
        state(&cost, 2.0, 4.0, 2, &[0, 0, 1])
    }

    /// Three agents of capacity two items each; item 4 wants agent 0, which is full, and the
    /// only profitable ejections push into a full agent again.
    fn depth_two() -> State {
        let mut cost = vec![vec![0.0; 3]; 6];
        cost[0] = vec![1.0, 2.0, 100.0];
        cost[1] = vec![1.0, 2.0, 100.0];
        cost[2] = vec![50.0, 1.0, 2.0];
        cost[3] = vec![50.0, 1.0, 2.0];
        cost[4] = vec![0.0, 50.0, 10.0];
        cost[5] = vec![100.0, 100.0, 1.0];
        state(&cost, 2.0, 4.0, 3, &[0, 0, 1, 1, 2, 2])
    }

    fn snapshot(st: &State) -> (Vec<u8>, Vec<f64>, usize, usize, Vec<u32>) {
        (
            st.y.clone(),
            st.act.clone(),
            st.nviol,
            st.unassigned,
            st.zeros.clone(),
        )
    }

    #[test]
    fn one_ejection_and_undo() {
        let mut st = depth_one();
        let j = col(2, 0, 2);
        let (mut undo, mut mv) = (Vec::new(), Vec::new());
        let before = snapshot(&st);
        let obj = st.obj;
        // no simple move of j is accepted: the overload has two repairs
        st.eject = false;
        assert!(!st.improve(j, &mut undo, &mut mv));
        assert_eq!(snapshot(&st), before);
        assert_eq!(st.cnt.eject_tried, 0);
        st.eject = true;
        assert!(st.improve(j, &mut undo, &mut mv));
        assert_eq!((st.cnt.eject_tried, st.cnt.eject_applied), (1, 1));
        // item 2 on agent 0, item 1 (the cheaper ejection) on agent 1
        assert_eq!(st.y[col(2, 0, 2)], 1);
        assert_eq!(st.y[col(2, 1, 2)], 0);
        assert_eq!(st.y[col(1, 1, 2)], 1);
        assert_eq!(st.y[col(0, 0, 2)], 1);
        assert!((st.obj - (obj - 9.5)).abs() < 1e-9, "{} {}", st.obj, obj);
        assert!(st.feasible());
        st.undo_to(&mut undo, 0);
        st.obj = obj;
        assert_eq!(snapshot(&st), before);
    }

    #[test]
    fn two_ejections() {
        let mut st = depth_two();
        let j = col(4, 0, 3);
        let (mut undo, mut mv) = (Vec::new(), Vec::new());
        let before = snapshot(&st);
        let obj = st.obj;
        assert!(st.improve(j, &mut undo, &mut mv));
        // item 4 in agent 0, item 0 to agent 1, item 2 to agent 2
        assert_eq!(st.y[col(4, 0, 3)], 1);
        assert_eq!(st.y[col(0, 1, 3)], 1);
        assert_eq!(st.y[col(2, 2, 3)], 1);
        assert_eq!(undo.len(), 6);
        assert!((st.obj - (obj - 8.0)).abs() < 1e-9, "{} {}", st.obj, obj);
        assert!(st.feasible());
        st.undo_to(&mut undo, 0);
        st.obj = obj;
        assert_eq!(snapshot(&st), before);
    }

    #[test]
    fn off_changes_nothing() {
        for mut st in [depth_one(), depth_two()] {
            st.eject = false;
            let before = snapshot(&st);
            let (mut undo, mut mv) = (Vec::new(), Vec::new());
            for j in 0..st.n {
                assert!(!st.improve(j, &mut undo, &mut mv), "column {j}");
            }
            assert_eq!(snapshot(&st), before);
            assert!(undo.is_empty());
            assert_eq!((st.cnt.eject_tried, st.cnt.eject_applied), (0, 0));
        }
    }

    #[test]
    fn the_share_of_the_budget_stops_the_chains() {
        let mut st = depth_one();
        let j = col(2, 0, 2);
        let (mut undo, mut mv) = (Vec::new(), Vec::new());
        // the chains of this call have used their share: no chain, nothing changes
        st.eject_cap = 0;
        st.eject_work = 1;
        let before = snapshot(&st);
        assert!(!st.improve(j, &mut undo, &mut mv));
        assert_eq!(snapshot(&st), before);
        assert_eq!(st.cnt.eject_tried, 0);
        // within the share the chain runs and its work is charged to it
        st.eject_cap = u64::MAX;
        st.eject_work = 0;
        assert!(st.improve(j, &mut undo, &mut mv));
        assert!(st.eject_work > 0 && st.eject_work <= st.work);
    }

    #[test]
    fn work_is_deterministic() {
        let run = || {
            let mut st = depth_two();
            let (mut undo, mut mv) = (Vec::new(), Vec::new());
            let w0 = st.work;
            assert!(st.improve(col(4, 0, 3), &mut undo, &mut mv));
            (st.work - w0, st.cnt.eject_tried, undo)
        };
        let (a, b) = (run(), run());
        assert!(a.0 > 0);
        assert_eq!(a, b);
    }

    #[test]
    fn no_overload_no_chain() {
        // a head move that fits is left to the simple moves
        let cost = vec![vec![0.0, 5.0], vec![0.0, 5.0]];
        let mut st = state(&cost, 2.0, 4.0, 2, &[1, 1]);
        let (mut undo, mut mv) = (Vec::new(), Vec::new());
        assert!(!chain(&mut st, col(0, 0, 2), &mut undo, &mut mv));
        assert_eq!(st.cnt.eject_tried, 0);
    }
}
