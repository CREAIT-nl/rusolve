//! Construction, `mip_assign_ls_construct`: a start point by regret greedy when there is no
//! incumbent.
//!
//! Each item (choice row) without a member at 1 is inserted at its best option, the item with
//! the largest regret (second best minus best score) first: the regret greedy of Martello and
//! Toth, "An algorithm for the generalized assignment problem" (1981) and Knapsack Problems
//! (Wiley 1990, section 7.4, MTHG), with the regret variants of Romeijn and Morales, "A class
//! of greedy algorithms for the generalized assignment problem", Discrete Appl. Math. 103
//! (2000) 209-235. The max-heap is lazy: a popped item is re-evaluated and inserted only if
//! its regret still tops the heap, and every item is rescored after a quarter of them were
//! inserted (insertions can raise the regret of the others). With a root LP solution the score is the move delta plus
//! `S * (1 - lp_x)`, `S = 1 + max |delta|` over the item's options: the LP decides and the
//! cost breaks ties. A blink (Christiaens and Vanden Berghe, "Slack induction by string
//! removals for vehicle routing problems", Transp. Sci. 54 (2020) 417-433) skips the best
//! option with a given probability; the ruin lane uses it as its recreate step.

use super::detect::{NONE, RowKind};
use super::search::Walk;
use super::state::State;
use crate::util::highs_random::HighsRandom;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// Fewest insertions between two rescores of the whole heap.
const RESCORE_MIN: usize = 8;

/// One option of an item: the score and the column (NONE: leave a packing row empty).
type Opt = (f64, usize);

#[derive(PartialEq)]
struct Key {
    regret: f64,
    row: usize,
}

impl Eq for Key {}

impl Ord for Key {
    /// Larger regret first; ties: lower row.
    fn cmp(&self, o: &Self) -> Ordering {
        self.regret
            .total_cmp(&o.regret)
            .then_with(|| o.row.cmp(&self.row))
    }
}

impl PartialOrd for Key {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

/// Scores every option of item `row`, best first (ties: lower column). `hard` evaluates as if
/// every row were hard, so the options are the feasible ones.
fn options(st: &mut State, row: usize, lp: &[f64], hard: bool, out: &mut Vec<Opt>) {
    out.clear();
    st.force_hard = hard;
    let packing = !st.partition[row];
    let mut sum_lp = 0.0;
    let mut deltas: Vec<(f64, usize)> = Vec::new();
    for e in st.row(row) {
        let c = st.rindex[e];
        if !lp.is_empty() {
            sum_lp += lp[c];
        }
        if st.y[c] == 1 {
            continue;
        }
        if let Some(d) = st.try_move(&[(c, 1)]) {
            let d = if st.penalty { d + st.dpen } else { d };
            deltas.push((d, c));
        }
    }
    st.force_hard = false;
    let s = 1.0 + deltas.iter().fold(0.0f64, |a, o| a.max(o.0.abs()));
    for &(d, c) in &deltas {
        out.push((
            if lp.is_empty() {
                d
            } else {
                d + s * (1.0 - lp[c])
            },
            c,
        ));
    }
    if packing {
        // leaving the row empty costs nothing; against the LP it costs what the LP put here
        out.push((if lp.is_empty() { 0.0 } else { s * sum_lp }, NONE));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
}

/// Options in feasible form, else (penalty mode) the soft ones. The flag says which.
fn best_options(st: &mut State, row: usize, lp: &[f64], out: &mut Vec<Opt>) -> bool {
    options(st, row, lp, true, out);
    if out.is_empty() && st.penalty {
        options(st, row, lp, false, out);
        return false;
    }
    true
}

/// Inserts the items (choice rows with no member at 1) one by one by regret, logging `undo`.
/// Returns whether every item got a member (a packing row may stay empty by choice). With
/// `blink == 0.0` no random number is drawn. An item with no option fails the insertion unless
/// the penalty mode lets it take its least-score option with capacity excess.
pub(super) fn regret_insert(
    st: &mut State,
    items: &[usize],
    lp: &[f64],
    rng: &mut HighsRandom,
    blink: f64,
    undo: &mut Vec<(usize, u8)>,
) -> bool {
    let mut heap = BinaryHeap::new();
    let mut opts: Vec<Opt> = Vec::new();
    let regret = |o: &[Opt]| {
        if o.len() >= 2 {
            o[1].0 - o[0].0
        } else {
            f64::INFINITY
        }
    };
    for &r in items {
        best_options(st, r, lp, &mut opts);
        if opts.is_empty() {
            return false;
        }
        heap.push(Key {
            regret: regret(&opts),
            row: r,
        });
    }
    let mut since = 0usize;
    while let Some(top) = heap.pop() {
        if st.work > st.work_cap {
            return false;
        }
        // an insertion can raise the regret of other items (their options disappear), which a
        // lazy heap cannot see: rescore every item when a quarter of them were inserted since
        if since >= RESCORE_MIN.max(heap.len() / 4) {
            since = 0;
            let mut rows: Vec<usize> = heap.drain().map(|k| k.row).collect();
            rows.push(top.row);
            for r in rows {
                best_options(st, r, lp, &mut opts);
                if opts.is_empty() {
                    return false;
                }
                heap.push(Key {
                    regret: regret(&opts),
                    row: r,
                });
            }
            continue;
        }
        let hard = best_options(st, top.row, lp, &mut opts);
        if opts.is_empty() {
            return false;
        }
        let key = Key {
            regret: regret(&opts),
            row: top.row,
        };
        if heap.peek().is_some_and(|next| key < *next) {
            heap.push(key);
            continue;
        }
        let pick = if blink > 0.0 && opts.len() > 1 && rng.fraction() < blink {
            1
        } else {
            0
        };
        let col = opts[pick].1;
        if col == NONE {
            continue;
        }
        st.force_hard = hard;
        let d = st.try_move(&[(col, 1)]);
        st.force_hard = false;
        let Some(d) = d else { return false };
        st.apply_last(d, undo);
        since += 1;
    }
    true
}

/// Builds a point from the all-zero start. True when every partition item has a member; the
/// caller descends from there (penalised under `mip_assign_ls_penalty`).
pub(super) fn construct(w: &mut Walk) -> bool {
    w.st.cnt.construct_calls += 1;
    let items: Vec<usize> =
        w.st.choice_rows
            .iter()
            .copied()
            .filter(|&r| w.st.kind[r] == RowKind::Choice && w.st.act[r] < 0.5)
            .collect();
    let ok = regret_insert(&mut w.st, &items, &w.lp, &mut w.rng, 0.0, &mut w.undo);
    w.undo.clear();
    ok && w.st.unassigned == 0
}

#[cfg(test)]
mod tests {
    use super::super::Cfg;
    use super::super::test_util;
    use super::*;

    fn walk(weights: &[f64], bins: usize, cap: f64, penalty: bool) -> Walk {
        let cfg = Cfg {
            assign_ls: true,
            construct: true,
            penalty,
            ..Cfg::default()
        };
        Walk::for_test(&test_util::binpack(weights, bins, cap), cfg, 7)
    }

    #[test]
    fn construction_packs_a_tiny_bin_packing_model() {
        let mut w = walk(&[5.0, 5.0, 4.0, 3.0, 3.0, 2.0, 2.0], 3, 10.0, false);
        assert!(construct(&mut w));
        assert!(w.st.feasible());
        assert_eq!(w.st.cnt.construct_calls, 1);
        // every item sits in exactly one bin and every loaded bin is open
        let (items, bins) = (7, 3);
        for i in 0..items {
            let s: u8 = (0..bins).map(|j| w.st.y[i * bins + j]).sum();
            assert_eq!(s, 1);
        }
        assert!(
            w.st.obj >= 3.0 && w.st.obj <= 3.0 + 1e-9,
            "26 units need 3 bins: {}",
            w.st.obj
        );
    }

    #[test]
    fn penalty_mode_completes_where_hard_mode_fails() {
        // two bins of 10, items 4 4 3 3 3 3: the greedy leaves the last 3 without a feasible bin
        let weights = [4.0, 4.0, 3.0, 3.0, 3.0, 3.0];
        let mut hard = walk(&weights, 2, 10.0, false);
        assert!(!construct(&mut hard));
        let mut soft = walk(&weights, 2, 10.0, true);
        assert!(construct(&mut soft));
        assert_eq!(soft.st.unassigned, 0);
        assert!(soft.st.nviol > 0, "completed with capacity excess");
        assert!(!soft.st.feasible());
    }

    #[test]
    fn regret_insert_without_blink_is_deterministic_and_draws_nothing() {
        let weights = [5.0, 5.0, 4.0, 3.0, 3.0, 2.0, 2.0];
        let run = |seed: u32| {
            let mut w = walk(&weights, 3, 10.0, false);
            let mut rng = HighsRandom::new(seed);
            let items: Vec<usize> = w.st.choice_rows.clone();
            assert!(regret_insert(
                &mut w.st,
                &items,
                &[],
                &mut rng,
                0.0,
                &mut w.undo
            ));
            (w.st.y.clone(), rng.fraction())
        };
        let (a, ra) = run(1);
        let (b, rb) = run(2);
        assert_eq!(a, b);
        // the generator was not advanced: its next draw is the first draw of a fresh one
        assert_eq!(ra, HighsRandom::new(1).fraction());
        assert_eq!(rb, HighsRandom::new(2).fraction());
        assert!(a.contains(&1));
    }

    #[test]
    fn the_root_lp_decides_between_equal_costs() {
        // two identical items, two bins: the LP puts item 0 in bin 1
        let v = test_util::binpack(&[2.0, 2.0], 2, 10.0);
        let cfg = Cfg {
            assign_ls: true,
            construct: true,
            ..Cfg::default()
        };
        let mut w = Walk::for_test(&v, cfg, 3);
        w.lp = vec![0.0, 1.0, 1.0, 0.0, 0.5, 0.5];
        assert!(construct(&mut w));
        assert_eq!(w.st.y[1], 1);
        assert_eq!(w.st.y[0], 0);
    }
}
