//! Lane `empty`, `mip_assign_ls_empty`: emptying the least-filled open bin, or opening a closed
//! facility, as one round of the perturbation schedule.
//!
//! In a model with activation binaries (bin open, facility open) the objective lives on the
//! activation column, and moving an item between bins costs nothing, so the simple descent has
//! no improving move: closing a bin is legal only when the bin is empty. A round therefore
//! makes the closing move itself.
//!
//! - EMPTY: take the open bin with the lowest fill, relocate each of its items, heaviest first,
//!   to the open bin of best fit (least remaining slack after the insertion, without overload),
//!   then close it. This is the bin-oriented view of the packing heuristics: Gupta and Ho, "A
//!   new heuristic algorithm for the one-dimensional bin-packing problem", Prod. Plan. Control
//!   10 (1999) 598-603 and Fleszar and Hindi, "New heuristics for one-dimensional bin-packing",
//!   Comput. Oper. Res. 29 (2002) 821-839 (minimum bin slack, best fit), and the consistent
//!   neighbourhood search of Buljubasic and Vasquez, Comput. Oper. Res. 76 (2016) 12-21 (keep
//!   every bin load-feasible while the number of bins goes down). When an item fits nowhere the
//!   penalised search may place it in the bin of least normalised excess and repair it in the
//!   descent; under hard capacity rows the round is abandoned.
//! - OPEN (facility models, activation columns with a positive cost): open the closed facility
//!   whose items would save most, net of its opening cost, and move the best subset of those
//!   items that fits; the descent then closes the facilities that became empty. The close and
//!   open neighbourhoods are those of Ahuja, Orlin, Pallottino, Scaparra and Scutella,
//!   "A multi-exchange heuristic for the single-source capacitated facility location problem",
//!   Management Sci. 50 (2004) 749-760.
//!
//! The rounds alternate by the parity of `empty_tried`. The driver undoes a round whose
//! descent does not end in a better feasible point. The operator only forces values, so every change is in `w.undo`.
//! Rows the search does not track (`RowKind::Hard`, for example the strong links x_ij <= y_i of
//! a facility model) are checked once at the end of a round, on the rows of the columns it
//! changed; a round that leaves one violated is undone.

use super::detect::{NONE, RowKind};
use super::search::Walk;
use super::state::State;
use crate::HighsInt;
use std::cell::RefCell;

/// Facilities remembered as tried by OPEN (the state does not change when a round is undone,
/// so the same best facility would be tried again).
const OPEN_TABU: usize = 4;

/// Bins remembered as tried by EMPTY, for the same reason.
const EMPTY_TABU: usize = 4;

/// What the operator remembers between two rounds of one call (reset when a call starts: its
/// `empty_tried` is 0). The foundation's driver passes no per-operator state, so it lives here.
struct Mem {
    /// Activation columns of the last EMPTY rounds.
    empty_tabu: Vec<usize>,
    /// Activation columns of the last OPEN rounds.
    open_tabu: Vec<usize>,
    /// The column a round changed, its new value, and `best` before that round: the next call
    /// finds out from them whether the driver kept the round.
    pending: Option<(usize, u8, f64)>,
}

thread_local! {
    static MEM: RefCell<Mem> = const {
        RefCell::new(Mem { empty_tabu: Vec::new(), open_tabu: Vec::new(), pending: None })
    };
}

/// One perturbation round (see `search.rs`): changes the state through `State::force`, logging
/// `w.undo`, queues the touched columns, and returns whether anything changed. The driver then
/// descends and keeps or undoes the round. Counts into `w.st.cnt.empty_tried` /
/// `empty_applied`; a round counts as applied when the next call finds its column at the new
/// value and `best` improved, so the last round of a call is not counted.
pub(super) fn perturb(w: &mut Walk) -> bool {
    MEM.with(|m| round(w, &mut m.borrow_mut()))
}

fn round(w: &mut Walk, m: &mut Mem) -> bool {
    if w.st.cnt.empty_tried == 0 {
        *m = Mem {
            empty_tabu: Vec::new(),
            open_tabu: Vec::new(),
            pending: None,
        };
    }
    if let Some((col, v, best_before)) = m.pending.take() {
        let better =
            best_before == f64::INFINITY || w.best < best_before - 1e-9 * (1.0 + best_before.abs());
        if w.st.y[col] == v && better {
            w.st.cnt.empty_applied += 1;
        }
    }
    let open_turn = w.st.cnt.empty_tried % 2 == 1;
    w.st.cnt.empty_tried += 1;
    let obj0 = w.st.obj;
    let mark = w.undo.len();
    let best = w.best;
    let mut done = false;
    if open_turn {
        done = open(w, m, best) && hard_rows_ok(&mut w.st, &w.undo[mark..]);
        if !done {
            m.pending = None;
            rollback(w, mark, obj0);
        }
    }
    if !done {
        done = empty(w, m, best) && hard_rows_ok(&mut w.st, &w.undo[mark..]);
        if !done {
            m.pending = None;
            rollback(w, mark, obj0);
        }
    }
    if done {
        w.queue_from(mark);
    }
    done
}

/// Undoes a round that found nothing to do or gave up half way.
fn rollback(w: &mut Walk, mark: usize, obj0: f64) {
    w.st.undo_to(&mut w.undo, mark);
    w.st.obj = obj0;
}

/// Every untracked (`Hard`) row of the columns changed by a round (`changed`, the tail of
/// `w.undo`) is within its bounds: `force` keeps their activity but does not count violations.
fn hard_rows_ok(st: &mut State, changed: &[(usize, u8)]) -> bool {
    for &(c, _) in changed {
        st.work += (st.cstart[c + 1] - st.cstart[c]) as u64;
        for k in st.cstart[c]..st.cstart[c + 1] {
            let i = st.crow[k];
            if st.kind[i] == RowKind::Hard && st.excess(i, st.act[i]) > 0.0 {
                return false;
            }
        }
    }
    true
}

/// Load and capacity (load when the activation column is 1 and the row is full) of capacity
/// row `i` that has an activation column, in the row normalised to `<=`.
fn load_cap(st: &State, i: usize) -> (f64, f64) {
    let a = st.act_col[i];
    let s = if st.rup[i].is_finite() { 1.0 } else { -1.0 };
    let b = if s > 0.0 { st.rup[i] } else { -st.rlo[i] };
    let mut coef = 0.0;
    for k in st.cstart[a]..st.cstart[a + 1] {
        if st.crow[k] == i {
            coef = s * st.cval[k];
        }
    }
    let size = -coef;
    (s * st.act[i] + size * st.y[a] as f64, b + size)
}

/// The best open bin for moving item option `c` (at 1) elsewhere in its choice row: among the
/// options that fit every capacity row they enter, the one with the least slack after the
/// insertion (best fit; ties: lower column); else, when `soft`, the option of least normalised
/// excess. Options in a closed bin or in the bin of `src` do not count.
fn destination(st: &mut State, c: usize, src: usize, soft: bool) -> Option<usize> {
    let mut fit: Option<(f64, usize)> = None;
    let mut over: Option<(f64, usize)> = None;
    for e in st.row(st.item[c]) {
        let cc = st.rindex[e];
        if cc == c || !st.free[cc] || st.y[cc] == 1 {
            continue;
        }
        st.work += (st.cstart[cc + 1] - st.cstart[cc]) as u64;
        let (mut ok, mut fits, mut slack, mut exc, mut first) =
            (true, true, f64::INFINITY, 0.0, true);
        for k in st.cstart[cc]..st.cstart[cc + 1] {
            let i = st.crow[k];
            match st.kind[i] {
                RowKind::Hard => {}
                RowKind::Choice => {}
                RowKind::Capacity => {
                    let a = st.act_col[i];
                    if i == src || (a != NONE && st.y[a] == 0) {
                        ok = false;
                    }
                    let after = st.act[i] + st.cval[k];
                    let ex = st.excess(i, after);
                    if ex > 0.0 {
                        fits = false;
                        exc += ex / st.norm[i];
                    }
                    if first {
                        first = false;
                        slack = if st.rup[i].is_finite() {
                            st.rup[i] - after
                        } else {
                            after - st.rlo[i]
                        };
                    }
                }
            }
        }
        if !ok {
            continue;
        }
        let slot = if fits { &mut fit } else { &mut over };
        let key = if fits { slack } else { exc };
        if slot.is_none_or(|(b, _)| key < b) {
            *slot = Some((key, cc));
        }
    }
    fit.or(if soft { over } else { None }).map(|t| t.1)
}

/// EMPTY: relocates the items of the open bin of lowest fill and closes it.
fn empty(w: &mut Walk, m: &mut Mem, best: f64) -> bool {
    let (mut cand, mut lo) = (Vec::new(), f64::INFINITY);
    let mut tabu_hit = false;
    for t in 0..w.st.cap_rows.len() {
        let st = &w.st;
        let i = st.cap_rows[t];
        let a = st.act_col[i];
        if a == NONE || !st.free[a] || st.y[a] == 0 {
            continue;
        }
        if m.empty_tabu.contains(&a) {
            tabu_hit = true;
            continue;
        }
        let (load, cap) = load_cap(st, i);
        let fill = if cap > 1e-12 {
            load / cap
        } else {
            f64::INFINITY
        };
        if fill < lo - 1e-12 {
            lo = fill;
            cand.clear();
            cand.push(i);
        } else if fill <= lo + 1e-12 {
            cand.push(i);
        }
    }
    w.st.work += w.st.cap_rows.len() as u64;
    if cand.is_empty() {
        if tabu_hit {
            m.empty_tabu.clear();
        }
        return false;
    }
    let i = cand[w.rng.integer_sup(cand.len() as HighsInt) as usize];
    let a = w.st.act_col[i];
    if m.empty_tabu.len() >= EMPTY_TABU {
        m.empty_tabu.remove(0);
    }
    m.empty_tabu.push(a);
    // heaviest first, ties by column
    let mut items: Vec<(f64, usize)> =
        w.st.row(i)
            .filter(|&e| {
                let c = w.st.rindex[e];
                w.st.free[c] && w.st.y[c] == 1 && w.st.item[c] != NONE
            })
            .map(|e| (w.st.rvalue[e].abs(), w.st.rindex[e]))
            .collect();
    items.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
    w.st.work += w.st.row(i).len() as u64;
    let soft = w.st.penalty;
    for &(_, c) in &items {
        let Some(cc) = destination(&mut w.st, c, i, soft) else {
            return false;
        };
        w.st.force(cc, 1, &mut w.undo);
        w.st.force(c, 0, &mut w.undo);
    }
    if load_cap(&w.st, i).0 > w.st.tol {
        return false;
    }
    w.st.force(a, 0, &mut w.undo);
    m.pending = Some((a, 0, best));
    true
}

/// The option of item column `c` that is at 1 in its choice row, with its cost.
fn current(st: &mut State, c: usize) -> Option<(usize, f64)> {
    let r = st.row(st.item[c]);
    st.work += r.len() as u64;
    r.map(|e| st.rindex[e])
        .find(|&j| st.free[j] && st.y[j] == 1)
        .map(|j| (j, st.cost[j]))
}

/// OPEN: opens the closed facility whose items save most (net of its opening cost) and moves
/// the best subset of them that fits.
fn open(w: &mut Walk, m: &mut Mem, best: f64) -> bool {
    let (mut cand, mut top) = (Vec::new(), f64::NEG_INFINITY);
    let mut tabu_hit = false;
    for t in 0..w.st.cap_rows.len() {
        let i = w.st.cap_rows[t];
        let a = w.st.act_col[i];
        if a == NONE || !w.st.free[a] || w.st.y[a] == 1 || w.st.cost[a] <= 0.0 {
            continue;
        }
        if m.open_tabu.contains(&a) {
            tabu_hit = true;
            continue;
        }
        let mut gain = -w.st.cost[a];
        for e in w.st.row(i) {
            let c = w.st.rindex[e];
            if w.st.free[c] && w.st.y[c] == 0 && w.st.item[c] != NONE {
                if let Some((_, cur)) = current(&mut w.st, c) {
                    gain += (cur - w.st.cost[c]).max(0.0);
                }
            }
        }
        if gain > top + 1e-12 {
            top = gain;
            cand.clear();
            cand.push(i);
        } else if gain >= top - 1e-12 {
            cand.push(i);
        }
    }
    if cand.is_empty() {
        if tabu_hit {
            m.open_tabu.clear();
        }
        return false;
    }
    let i = cand[w.rng.integer_sup(cand.len() as HighsInt) as usize];
    let a = w.st.act_col[i];
    if m.open_tabu.len() >= OPEN_TABU {
        m.open_tabu.remove(0);
    }
    m.open_tabu.push(a);
    // the items that gain, best gain first, ties by column
    let mut items: Vec<(f64, usize, usize)> = Vec::new();
    for e in w.st.row(i) {
        let c = w.st.rindex[e];
        if w.st.free[c] && w.st.y[c] == 0 && w.st.item[c] != NONE {
            if let Some((cur, cost)) = current(&mut w.st, c) {
                let g = cost - w.st.cost[c];
                if g > 0.0 {
                    items.push((g, c, cur));
                }
            }
        }
    }
    items.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
    w.st.force(a, 1, &mut w.undo);
    let mut moved = 0;
    for &(_, c, cur) in &items {
        if w.st.excess(i, w.st.activity_after(i, c, 1)) > 0.0 {
            continue;
        }
        w.st.force(c, 1, &mut w.undo);
        w.st.force(cur, 0, &mut w.undo);
        moved += 1;
    }
    if moved == 0 {
        return false;
    }
    m.pending = Some((a, 1, best));
    true
}

#[cfg(test)]
mod tests {
    use super::super::Cfg;
    use super::super::test_util::{Mb, binpack, gap};
    use super::*;

    fn reset() {
        MEM.with(|m| {
            *m.borrow_mut() = Mem {
                empty_tabu: Vec::new(),
                open_tabu: Vec::new(),
                pending: None,
            }
        });
    }

    fn cfg() -> Cfg {
        Cfg {
            assign_ls: true,
            penalty: true,
            empty: true,
            ..Cfg::default()
        }
    }

    /// Bin-packing incumbent: `bin_of[i]` is the bin of item i.
    fn packed(weights: &[f64], bins: usize, cap: f64, bin_of: &[usize]) -> Walk {
        let mut v = binpack(weights, bins, cap);
        let items = weights.len();
        let mut x = vec![0.0; v.n];
        for (i, &j) in bin_of.iter().enumerate() {
            x[i * bins + j] = 1.0;
            x[items * bins + j] = 1.0;
        }
        v.inc = x;
        Walk::for_test(&v, cfg(), 7)
    }

    #[test]
    fn one_empty_round_and_the_descent_reach_two_bins() {
        reset();
        // loads 8, 7, 5 in three bins of capacity 10; the optimum is 2 bins (4+4+2, 4+3+3)
        let mut w = packed(
            &[4.0, 4.0, 4.0, 3.0, 3.0, 2.0],
            3,
            10.0,
            &[0, 0, 1, 1, 2, 2],
        );
        assert!(w.st.feasible());
        assert_eq!(w.st.obj, 3.0);
        assert!(perturb(&mut w));
        w.descend();
        assert!(w.st.feasible());
        assert_eq!(w.st.obj, 2.0);
        assert_eq!(w.st.cnt.empty_tried, 1);
    }

    #[test]
    fn undo_after_a_rejected_round_restores_the_state() {
        reset();
        let mut w = packed(
            &[4.0, 4.0, 4.0, 3.0, 3.0, 2.0],
            3,
            10.0,
            &[0, 0, 1, 1, 2, 2],
        );
        let (y, act, obj) = (w.st.y.clone(), w.st.act.clone(), w.st.obj);
        let (nviol, unassigned) = (w.st.nviol, w.st.unassigned);
        assert!(perturb(&mut w));
        assert_ne!(w.st.y, y);
        w.st.undo_to(&mut w.undo, 0);
        w.st.obj = obj;
        assert_eq!(w.st.y, y);
        assert_eq!(w.st.act, act);
        assert_eq!(w.st.obj, obj);
        assert_eq!((w.st.nviol, w.st.unassigned), (nviol, unassigned));
    }

    #[test]
    fn a_round_that_cannot_place_an_item_gives_up_cleanly() {
        reset();
        // two bins of capacity 10 with loads 6 and 7: the lighter bin cannot be emptied, and
        // under hard capacity rows nothing may overflow
        let mut v = binpack(&[6.0, 7.0], 2, 10.0);
        v.inc = vec![1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let hard = Cfg {
            penalty: false,
            ..cfg()
        };
        let mut w = Walk::for_test(&v, hard, 1);
        let (y, obj) = (w.st.y.clone(), w.st.obj);
        assert!(!perturb(&mut w));
        assert_eq!(w.st.y, y);
        assert_eq!(w.st.obj, obj);
        assert!(w.undo.is_empty());
        assert_eq!(w.st.cnt.empty_tried, 1);
    }

    /// Single-source facility location: 3 items of demand 3, facilities of capacity 10; opening
    /// facility 0 costs 10 and serves an item at 1, facility 1 costs 1 and serves it at 5.
    fn sscfl() -> Walk {
        sscfl_links(false)
    }

    /// The same with the strong links x_if <= y_f (untracked rows) when `links`.
    fn sscfl_links(links: bool) -> Walk {
        let mut b = Mb::new();
        for _ in 0..3 {
            b.bin(1.0); // item at facility 0
            b.bin(5.0); // item at facility 1
        }
        b.bin(10.0); // y0
        b.bin(1.0); // y1
        for i in 0..3 {
            b.row(&[(2 * i, 1.0), (2 * i + 1, 1.0)], 1.0, 1.0);
        }
        for f in 0..2 {
            let mut e: Vec<_> = (0..3).map(|i| (2 * i + f, 3.0)).collect();
            e.push((6 + f, -10.0));
            b.row(&e, f64::NEG_INFINITY, 0.0);
        }
        if links {
            for i in 0..3 {
                for f in 0..2 {
                    b.row(&[(2 * i + f, 1.0), (6 + f, -1.0)], f64::NEG_INFINITY, 0.0);
                }
            }
        }
        let mut v = b.view();
        v.inc = vec![0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0];
        Walk::for_test(&v, cfg(), 3)
    }

    #[test]
    fn open_then_the_descent_lowers_the_cost_of_a_facility_model() {
        reset();
        let mut w = sscfl();
        assert_eq!(w.st.obj, 16.0);
        w.st.cnt.empty_tried = 1; // an OPEN turn
        assert!(perturb(&mut w));
        w.descend();
        assert!(w.st.feasible());
        // facility 0 opened and serves all three items, facility 1 closed again
        assert_eq!(w.st.obj, 13.0);
        assert_eq!(&w.st.y[6..], &[1, 0]);
    }

    #[test]
    fn link_rows_do_not_stop_open_or_empty() {
        reset();
        let mut w = sscfl_links(true);
        assert!(w.st.kind.contains(&RowKind::Hard));
        w.st.cnt.empty_tried = 1; // an OPEN turn
        assert!(perturb(&mut w));
        w.descend();
        assert!(w.st.feasible());
        assert_eq!(w.st.obj, 13.0);
        assert_eq!(&w.st.y[6..], &[1, 0]);
        // EMPTY: facility 0 open with one item, facility 1 with two
        reset();
        let mut w = sscfl_links(true);
        let mut u = Vec::new();
        w.st.force(6, 1, &mut u);
        w.st.force(1, 0, &mut u);
        w.st.force(0, 1, &mut u);
        assert!(perturb(&mut w));
        assert_eq!(w.st.y[6], 0);
        assert!(hard_rows_ok(&mut w.st, &w.undo));
    }

    #[test]
    fn a_state_that_violates_a_hard_row_is_detected() {
        reset();
        let mut w = sscfl_links(true);
        // an item at facility 0 whose facility is closed: x <= y violated
        let mut u = Vec::new();
        w.st.force(1, 0, &mut u);
        w.st.force(0, 1, &mut u);
        assert!(!hard_rows_ok(&mut w.st, &u));
    }

    #[test]
    fn successive_empty_rounds_try_different_bins() {
        reset();
        let mut w = packed(
            &[4.0, 4.0, 4.0, 3.0, 3.0, 2.0],
            3,
            10.0,
            &[0, 0, 1, 1, 2, 2],
        );
        let mut closed = Vec::new();
        for _ in 0..2 {
            let (y, obj) = (w.st.y.clone(), w.st.obj);
            w.st.cnt.empty_tried = 2; // an EMPTY turn
            assert!(perturb(&mut w));
            closed.push((6..9).find(|&a| w.st.y[a] == 0 && y[a] == 1));
            w.st.undo_to(&mut w.undo, 0);
            w.st.obj = obj;
        }
        assert_ne!(closed[0], closed[1]);
    }

    #[test]
    fn empty_alone_closes_a_facility_whose_items_fit_elsewhere() {
        reset();
        // facility 0 open with one item, facility 1 open with two: the first is emptied
        let mut w = sscfl();
        let st = &mut w.st;
        let mut u = Vec::new();
        st.force(6, 1, &mut u);
        st.force(1, 0, &mut u);
        st.force(0, 1, &mut u);
        assert_eq!(st.obj, 10.0 + 1.0 + 1.0 + 5.0 + 5.0);
        assert!(perturb(&mut w));
        assert_eq!(w.st.y[6], 0);
        assert!(w.st.feasible());
    }

    #[test]
    fn a_model_without_activation_binaries_is_left_alone_and_draws_nothing() {
        reset();
        let mut v = gap(
            &[vec![1.0, 2.0], vec![2.0, 1.0]],
            &[vec![3.0, 3.0], vec![3.0, 3.0]],
            &[10.0, 10.0],
        );
        v.inc = vec![1.0, 0.0, 0.0, 1.0];
        let mut w = Walk::for_test(&v, cfg(), 5);
        let mut twin = Walk::for_test(&v, cfg(), 5);
        let before = w.st.y.clone();
        assert!(!perturb(&mut w));
        assert_eq!(w.st.y, before);
        assert!(w.undo.is_empty());
        // the generator did not advance
        assert_eq!(w.rng.fraction(), twin.rng.fraction());
    }
}
