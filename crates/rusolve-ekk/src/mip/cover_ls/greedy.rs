//! The greedy start: Chvatal's ratio rule, then redundant-column removal.
//!
//! Source: V. Chvatal, "A greedy heuristic for the set-covering problem", Mathematics of
//! Operations Research 4(3) (1979) 233-235. At each step it picks the column with the smallest
//! cost per newly covered row, `c_j / k_j`, where `k_j` counts the rows of `j` that are not yet
//! covered; its cost is within `H(max_j |col j|)` of the optimum. Removing redundant columns
//! afterwards (a column whose rows stay covered without it) is the standard refinement; the
//! order here, most expensive first, is the one of Beasley's Lagrangian heuristic ("A
//! Lagrangian heuristic for set-covering problems", Naval Research Logistics 37 (1990)
//! 151-164).
//!
//! How the rule extends to the rows of this class:
//!
//! - **Multicover** (`sum >= b`): `k_j` counts the rows of `j` whose count is still below `b`;
//!   each pick lowers their shortfall by one.
//! - **Partition** (`sum = 1`) and **packing** (`sum <= 1`) rows: a column is never picked when
//!   it would push one of its rows above its upper bound, so the greedy never over-covers. A
//!   partition row with no chosen column counts towards `k_j` like an uncovered cover row. When
//!   the greedy ends with a row short (a partition row whose columns are all blocked by other
//!   rows, or a cover row whose columns are), it submits nothing: repairing partition feasibility
//!   is the weighting local search's job (`wls.rs`).
//! - The scores only grow as rows fill up (`k_j` only falls), so the selection is a lazy heap:
//!   a column popped with a stale ratio goes back with its new one; ties go to the lower column
//!   index, so the result is deterministic.
//!
//! Redundancy removal in one pass: the chosen free columns, most expensive first (ties by
//! index), each dropped when every row of it keeps its lower bound without it. Dropping a column
//! only lowers counts, so a column that cannot be dropped at its turn can never be dropped later,
//! and one pass gives the same result as repeatedly dropping the most expensive redundant column.

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

use super::{Run, Sink, State};

/// A heap entry: ratio, then column index (smaller first under `Reverse`).
#[derive(Clone, Copy, Debug)]
struct Key(f64, usize);

impl PartialEq for Key {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Key {}
impl PartialOrd for Key {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Key {
    fn cmp(&self, o: &Self) -> Ordering {
        self.0.total_cmp(&o.0).then(self.1.cmp(&o.1))
    }
}

/// `k_j` (the rows of `j` below their lower bound) and whether `j` can be added without pushing
/// a row above its upper bound. Charges one unit per entry.
fn score(r: &mut Run, st: &State, j: usize) -> (u32, bool) {
    let cv = r.cv;
    let rows = cv.col(j);
    r.spend(rows.len() as u64 + 1);
    let mut k = 0;
    for &i in rows {
        let c = st.cov[i];
        if c >= cv.up[i] {
            return (k, false);
        }
        if c < cv.lo[i] {
            k += 1;
        }
    }
    (k, true)
}

/// The greedy point from `st` (columns already chosen stay), or `None` when it ends with a row
/// short or the work runs out first. The point is not yet reduced.
pub(crate) fn construct(r: &mut Run, mut st: State) -> Option<State> {
    let cv = r.cv;
    if st.viol > 0 && (0..cv.m).any(|i| st.cov[i] > cv.up[i]) {
        // the fixings alone over-cover a row: no completion exists
        return None;
    }
    let mut heap = BinaryHeap::new();
    for j in 0..cv.n {
        if st.x[j] || cv.fixed[j].is_some() {
            continue;
        }
        let (k, ok) = score(r, &st, j);
        if ok && k > 0 {
            heap.push(Reverse(Key(cv.cost[j] / f64::from(k), j)));
        }
    }
    while st.viol > 0 {
        if r.exhausted() {
            return None;
        }
        let Reverse(Key(ratio, j)) = heap.pop()?;
        r.spend(1 + (heap.len() as u64).max(1).ilog2() as u64);
        if st.x[j] {
            continue;
        }
        let (k, ok) = score(r, &st, j);
        if !ok || k == 0 {
            continue;
        }
        let now = cv.cost[j] / f64::from(k);
        if now.total_cmp(&ratio) == Ordering::Greater {
            heap.push(Reverse(Key(now, j)));
            continue;
        }
        r.flip(&mut st, j);
    }
    Some(st)
}

/// Drops redundant free columns from a feasible `st`, most expensive first.
pub(crate) fn reduce(r: &mut Run, st: &mut State) {
    let cv = r.cv;
    let mut chosen: Vec<usize> = (0..cv.n)
        .filter(|&j| st.x[j] && cv.fixed[j].is_none())
        .collect();
    r.spend(cv.n as u64);
    chosen.sort_by(|&a, &b| cv.cost[b].total_cmp(&cv.cost[a]).then(a.cmp(&b)));
    r.spend(chosen.len() as u64 * (1 + (chosen.len() as u64).max(1).ilog2() as u64));
    for j in chosen {
        let rows = cv.col(j);
        r.spend(rows.len() as u64 + 1);
        if rows.iter().all(|&i| st.cov[i] > cv.lo[i]) {
            r.flip(st, j);
        }
    }
}

/// The greedy and its reduction from the domain fixings; offers the point when there is one.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    let st = State::new(r.cv);
    r.spend(r.cv.n as u64 + r.cv.nnz() as u64);
    match construct(r, st) {
        Some(mut st) => {
            reduce(r, &mut st);
            debug_assert!(st.feasible());
            r.greedy = Some(st.obj);
            r.offer(&st, sink);
            r.stop = "greedy";
        }
        None => {
            r.stop = if r.exhausted() {
                "greedy budget"
            } else {
                "greedy infeasible"
            };
        }
    }
}
