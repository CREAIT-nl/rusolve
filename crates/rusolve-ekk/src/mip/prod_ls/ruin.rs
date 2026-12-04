//! Lane `ruin`, `mip_assign_ls_ruin`: ruin a block of related items and recreate it.
//!
//! One perturbation round of the iterated local search. A block of items that interact is
//! chosen (breadth-first over the relatedness graph from a random seed item), every member of
//! the block is set to 0, and the block is rebuilt by the regret insertion of the construction
//! with blinks; the penalised descent of the driver then repairs. Blocks of binaries tied by
//! pair rewards only improve together, so the block is ruined as a whole: a flip or a swap sees
//! only a loss.
//!
//! Two items are related when a product column links a member of one to a member of the other
//! (a pair reward), or when their current members sit in the same capacity row (they compete
//! for the same capacity). The product side is the product CSR the state already holds
//! (`child` and `pparent`), the capacity side is read from the current point, so no graph is
//! stored.
//!
//! Sources: ruin and recreate, Schrimpf, Schneider, Stamm-Wilbrandt and Dueck, "Record
//! breaking optimization results using the ruin and recreate principle", J. Comput. Phys. 159
//! (2000) 139-171; slack induction by string removals (adjacent strings are removed together,
//! the recreate step blinks), Christiaens and Vanden Berghe, Transp. Sci. 54 (2020) 417-433.

use super::construct::regret_insert;
use super::detect::RowKind;
use super::search::Walk;
use super::state::State;
use crate::HighsInt;
use std::collections::{HashSet, VecDeque};

/// Fewest items in a block. Below four items a ruin is a plain kick that the single-item moves
/// of the descent already cover.
const MIN_BLOCK: usize = 4;

/// Largest block. The blocks of pair-reward binaries that improve only together have 64-74
/// binaries, i.e. roughly 20-40 items; a larger block makes the recreate step re-solve much of
/// the model per round, and the round is almost never an improvement.
const MAX_BLOCK_CAP: usize = 40;

/// Probability that the recreate step skips the best option of an item (SISR's blink rate,
/// Christiaens and Vanden Berghe 2020, section 3.3: 0.01), so that two rounds on the same
/// block need not rebuild it identically.
const BLINK: f64 = 0.01;

/// Items whose choice row has a member at 1 (the items a ruin can remove).
fn assigned_items(w: &Walk) -> Vec<usize> {
    w.st.choice_rows
        .iter()
        .copied()
        .filter(|&r| w.st.kind[r] == RowKind::Choice && w.st.act[r] > 0.5)
        .collect()
}

/// Items linked to `r` by a product column: the items of the other parents of every product of
/// every option of `r`. Appends to `out` (duplicates allowed).
fn product_neighbours(w: &mut Walk, r: usize, out: &mut Vec<usize>) {
    let st = &mut w.st;
    for e in st.row(r) {
        let c = st.rindex[e];
        for t in st.chstart[c]..st.chstart[c + 1] {
            let p = st.child[t];
            for &q in &st.pparent[st.pstart[p]..st.pstart[p + 1]] {
                let it = st.item[q];
                if it != super::detect::NONE && it != r {
                    out.push(it);
                }
            }
            st.work += (st.pstart[p + 1] - st.pstart[p]) as u64;
        }
        st.work += (st.chstart[c + 1] - st.chstart[c]) as u64;
    }
}

/// Items whose current member sits in a capacity row of the current member of `r`. Appends to
/// `out` (duplicates allowed).
fn capacity_neighbours(w: &mut Walk, r: usize, out: &mut Vec<usize>) {
    let st = &mut w.st;
    for e in st.row(r) {
        let c = st.rindex[e];
        if st.y[c] != 1 || !st.free[c] {
            continue;
        }
        for k in st.cstart[c]..st.cstart[c + 1] {
            let i = st.crow[k];
            if st.kind[i] != RowKind::Capacity {
                continue;
            }
            for e2 in st.row(i) {
                let c2 = st.rindex[e2];
                let it = st.item[c2];
                if st.y[c2] == 1 && it != super::detect::NONE && it != r {
                    out.push(it);
                }
            }
            st.work += st.row(i).len() as u64;
        }
    }
}

/// Breadth-first block of `len` assigned items from `seed` (SISR's adjacent strings, adapted to
/// a graph): neighbours are taken in a random order; when the component is exhausted the block
/// continues from a random assigned item outside it.
fn grow_block(w: &mut Walk, assigned: &[usize], seed: usize, len: usize) -> Vec<usize> {
    let is_assigned: HashSet<usize> = assigned.iter().copied().collect();
    let mut in_block: HashSet<usize> = HashSet::new();
    let mut block = vec![seed];
    in_block.insert(seed);
    let mut frontier = VecDeque::from([seed]);
    let mut nb: Vec<usize> = Vec::new();
    while block.len() < len {
        let Some(r) = frontier.pop_front() else {
            // component exhausted: reseed from an assigned item outside the block
            let rest: Vec<usize> = assigned
                .iter()
                .copied()
                .filter(|a| !in_block.contains(a))
                .collect();
            if rest.is_empty() {
                break;
            }
            let s = rest[w.rng.integer_sup(rest.len() as HighsInt) as usize];
            in_block.insert(s);
            block.push(s);
            frontier.push_back(s);
            continue;
        };
        nb.clear();
        product_neighbours(w, r, &mut nb);
        capacity_neighbours(w, r, &mut nb);
        nb.retain(|i| is_assigned.contains(i) && !in_block.contains(i));
        nb.sort_unstable();
        nb.dedup();
        let n = nb.len();
        w.rng.shuffle(&mut nb, n as HighsInt);
        for &i in &nb {
            if block.len() >= len {
                break;
            }
            in_block.insert(i);
            block.push(i);
            frontier.push_back(i);
        }
    }
    block
}

/// Every Hard row of a column of the block's rows is within its bounds.
fn hard_rows_hold(st: &State, block: &[usize]) -> bool {
    for &r in block {
        for e in st.row(r) {
            let c = st.rindex[e];
            for k in st.cstart[c]..st.cstart[c + 1] {
                let i = st.crow[k];
                if st.kind[i] == RowKind::Hard && st.excess(i, st.act[i]) > 0.0 {
                    return false;
                }
            }
        }
    }
    true
}

/// One perturbation round (see `search.rs`): ruins a block of related items by
/// `State::force(col, 0, ..)`, recreates it with `regret_insert` (root LP guide when there is
/// one, blinks), queues the touched columns, and returns whether anything changed. The driver
/// then descends and keeps or undoes the round. Counts into `w.st.cnt.ruin_tried`; the driver
/// counts `ruin_applied` when it keeps the round. A recreate that fails (an item with no option,
/// or the work budget) is undone here and reported as no change, which the driver would do too.
pub(super) fn perturb(w: &mut Walk) -> bool {
    if !w.cfg.ruin {
        return false;
    }
    let assigned = assigned_items(w);
    if assigned.is_empty() {
        return false;
    }
    w.st.cnt.ruin_tried += 1;
    let max_block = MAX_BLOCK_CAP.min(assigned.len().div_ceil(4)).max(MIN_BLOCK);
    let min_block = MIN_BLOCK.min(assigned.len());
    let span = max_block.saturating_sub(min_block) + 1;
    let len = (min_block + w.rng.integer_sup(span as HighsInt) as usize).min(assigned.len());
    let seed = assigned[w.rng.integer_sup(assigned.len() as HighsInt) as usize];
    let block = grow_block(w, &assigned, seed, len);

    let mark = w.undo.len();
    let obj0 = w.st.obj;
    for &r in &block {
        for e in w.st.row(r) {
            let c = w.st.rindex[e];
            if w.st.y[c] == 1 {
                w.st.force(c, 0, &mut w.undo);
            }
        }
        w.st.work += w.st.row(r).len() as u64;
    }
    let ok = regret_insert(&mut w.st, &block, &w.lp, &mut w.rng, BLINK, &mut w.undo);
    // `force` checks no row and `feasible()` ignores Hard rows, so a Hard row with a lower bound
    // (cover, demand, ranged) may be left violated by the rebuild: reject the round then.
    let ok = ok && hard_rows_hold(&w.st, &block);
    if !ok {
        w.st.undo_to(&mut w.undo, mark);
        w.st.obj = obj0;
        return false;
    }
    w.queue_from(mark);
    w.undo.len() > mark
}

#[cfg(test)]
mod tests {
    use super::super::construct;
    use super::super::test_util::{self, qmkp};
    use super::super::{Cfg, view::ModelView};
    use super::*;

    fn cfg(ruin: bool) -> Cfg {
        Cfg {
            assign_ls: true,
            construct: true,
            penalty: true,
            ruin,
            ..Cfg::default()
        }
    }

    /// Two items, two slots; the pair (A@1, B@1) earns 5 through a product, each choice costs
    /// 1, so the point A@0, B@0 (objective 0) has no improving flip or swap but A@1, B@1 has
    /// objective -3.
    fn pair_model(lp: bool) -> ModelView {
        let cost = vec![vec![0.0, 1.0], vec![0.0, 1.0]];
        let mut v = qmkp(&cost, &[1.0, 1.0], 2.0, &[(0, 1, 1, 1, 5.0)]);
        v.inc = vec![1.0, 0.0, 1.0, 0.0, 0.0];
        if lp {
            v.lp = vec![0.0, 1.0, 0.0, 1.0, 1.0];
        }
        v
    }

    /// Six items, each alone in its own slot; products link 0-1 and 1-2 only.
    fn chain_model() -> ModelView {
        let cost = vec![vec![1.0; 6]; 6];
        let mut v = qmkp(
            &cost,
            &[1.0; 6],
            10.0,
            &[(0, 0, 1, 1, 2.0), (1, 1, 2, 2, 2.0)],
        );
        let mut inc = vec![0.0; 38];
        for i in 0..6 {
            inc[i * 6 + i] = 1.0;
        }
        inc[36] = 1.0;
        inc[37] = 1.0;
        v.inc = inc;
        v
    }

    #[test]
    fn a_ruined_pair_is_recreated_better_where_no_flip_or_swap_improves() {
        let mut w = Walk::for_test(&pair_model(true), cfg(true), 5);
        assert_eq!(w.st.obj, 0.0);
        // the plain descent finds nothing
        w.undo.clear();
        w.descend();
        assert_eq!(w.st.obj, 0.0);
        assert_eq!(w.st.y[..4], [1, 0, 1, 0]);
        w.undo.clear();
        assert!(perturb(&mut w));
        w.descend();
        assert!(w.st.feasible());
        assert_eq!(w.st.y[..4], [0, 1, 0, 1]);
        assert!((w.st.obj + 3.0).abs() < 1e-9, "{}", w.st.obj);
        assert_eq!(w.st.cnt.ruin_tried, 1);
    }

    #[test]
    fn the_block_grows_along_product_adjacency() {
        let mut w = Walk::for_test(&chain_model(), cfg(true), 3);
        let assigned = assigned_items(&w);
        assert_eq!(assigned.len(), 6);
        let mut nb = vec![];
        product_neighbours(&mut w, assigned[1], &mut nb);
        nb.sort_unstable();
        nb.dedup();
        assert_eq!(nb, vec![assigned[0], assigned[2]]);
        let mut cap = vec![];
        capacity_neighbours(&mut w, assigned[1], &mut cap);
        assert!(cap.is_empty(), "every item sits alone in its slot");
        for s in 0..4 {
            let mut w = Walk::for_test(&chain_model(), cfg(true), s);
            let mut b = grow_block(&mut w, &assigned, assigned[0], 3);
            b.sort_unstable();
            assert_eq!(b, vec![assigned[0], assigned[1], assigned[2]]);
        }
        // a component of 3 items, a block of 4: the fourth comes from a reseed
        let mut w = Walk::for_test(&chain_model(), cfg(true), 1);
        let b = grow_block(&mut w, &assigned, assigned[0], 4);
        assert_eq!(b.len(), 4);
        assert_eq!(b[..3].iter().filter(|&&i| i < assigned[3]).count(), 3);
    }

    #[test]
    fn capacity_neighbours_are_the_items_sharing_a_row() {
        // three items in slot 0 of two, capacity 10: all share its row
        let cost = vec![vec![1.0; 2]; 3];
        let mut v = qmkp(&cost, &[1.0; 3], 10.0, &[]);
        v.inc = vec![1.0, 0.0, 1.0, 0.0, 1.0, 0.0];
        let mut w = Walk::for_test(&v, cfg(true), 2);
        let a = assigned_items(&w);
        let mut nb = vec![];
        capacity_neighbours(&mut w, a[0], &mut nb);
        nb.sort_unstable();
        assert_eq!(nb, vec![a[1], a[2]]);
    }

    /// A Hard cover row `x00 + x10 >= 1` that the ruin may break by moving item 0 or 1 away.
    #[test]
    fn a_ruin_never_leaves_a_hard_row_violated() {
        use super::super::test_util::Mb;
        for seed in 0..8 {
            for penalty in [false, true] {
                let mut b = Mb::new();
                let cost = [5.0, 1.0];
                for _ in 0..4 {
                    for s in 0..2 {
                        b.bin(cost[s]);
                    }
                }
                for i in 0..4 {
                    b.row(&[(i * 2, 1.0), (i * 2 + 1, 1.0)], 1.0, 1.0);
                }
                for s in 0..2 {
                    let e: Vec<_> = (0..4).map(|i| (i * 2 + s, 1.0)).collect();
                    b.row(&e, f64::NEG_INFINITY, 10.0);
                }
                b.row(&[(0, 1.0), (2, 1.0)], 1.0, f64::INFINITY);
                let mut v = b.view();
                v.inc = vec![1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0];
                let c = Cfg {
                    penalty,
                    ..cfg(true)
                };
                let mut w = Walk::for_test(&v, c, seed);
                for _ in 0..10 {
                    w.undo.clear();
                    let obj0 = w.st.obj;
                    let changed = perturb(&mut w);
                    let cover = *w.st.act.last().unwrap();
                    if changed {
                        assert!(cover >= 1.0 - 1e-9, "seed {seed}: cover {cover}");
                    } else {
                        assert_eq!(w.st.obj, obj0);
                    }
                    w.st.undo_to(&mut w.undo, 0);
                    w.st.obj = obj0;
                }
            }
        }
    }

    fn snapshot(w: &Walk) -> (Vec<u8>, Vec<f64>, f64, Vec<u32>, usize, usize) {
        (
            w.st.y.clone(),
            w.st.act.clone(),
            w.st.obj,
            w.st.zeros.clone(),
            w.st.unassigned,
            w.st.nviol,
        )
    }

    #[test]
    fn undo_after_a_rejected_round_restores_the_state() {
        let mut w = Walk::for_test(&test_util::pair_rewards(), cfg(true), 11);
        assert!(construct::construct(&mut w));
        w.undo.clear();
        let before = snapshot(&w);
        for _ in 0..20 {
            let obj0 = w.st.obj;
            w.undo.clear();
            perturb(&mut w);
            w.st.undo_to(&mut w.undo, 0);
            w.st.obj = obj0;
            assert_eq!(snapshot(&w), before);
        }
        assert_eq!(w.st.cnt.ruin_tried, 20);
    }

    #[test]
    fn the_same_seed_gives_the_same_block_and_result() {
        let run = |seed: u32| {
            let mut w = Walk::for_test(&test_util::pair_rewards(), cfg(true), seed);
            assert!(construct::construct(&mut w));
            w.undo.clear();
            let a = assigned_items(&w);
            let block = grow_block(&mut w, &a, a[2], 4);
            let changed = perturb(&mut w);
            (block, changed, snapshot(&w), w.rng.fraction())
        };
        assert_eq!(run(4), run(4));
        assert_eq!(run(9), run(9));
    }

    #[test]
    fn with_ruin_off_the_operator_does_nothing_and_draws_nothing() {
        let mut a = Walk::for_test(&test_util::pair_rewards(), cfg(false), 6);
        let mut b = Walk::for_test(&test_util::pair_rewards(), cfg(false), 6);
        assert!(construct::construct(&mut a));
        assert!(construct::construct(&mut b));
        let before = snapshot(&a);
        assert!(!perturb(&mut a));
        assert_eq!(snapshot(&a), before);
        assert_eq!(a.st.cnt.ruin_tried, 0);
        assert_eq!(a.rng.fraction(), b.rng.fraction());
    }
}
