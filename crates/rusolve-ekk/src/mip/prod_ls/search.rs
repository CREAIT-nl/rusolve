//! The per-call search context `Walk` and the iterated local search: initial descent, path
//! relinking toward the root LP, rounds, and the perturbation schedule.
//!
//! Round protocol: an operator only perturbs. It changes the state through `State::force` or
//! `try_move` + `apply_last` (which log `w.undo`), queues the touched columns, and returns true
//! if anything changed. The driver then descends (penalised under `mip_assign_ls_penalty`) and
//! keeps the round if the point is feasible and better than the best one, or undoes it.
//! Iterated local search: Lourenco, Martin and Stuetzle, "Iterated local search", Handbook of
//! Metaheuristics (2003); path relinking: Glover, Laguna and Marti, "Fundamentals of scatter
//! search and path relinking", Control and Cybernetics 29 (2000).

use super::construct;
use super::state::State;
use super::{Cfg, KICK_MOVES, LP_KICK_SHARE, RELINK_PASSES, STALL_KICKS, empty, ruin};
use crate::HighsInt;
use crate::mip::HighsMipSolver;
use crate::mip::mip_solver_data::kSolutionSourceProdLs;
use crate::util::highs_random::HighsRandom;
use std::collections::VecDeque;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Op {
    Kick,
    Empty,
    Ruin,
}

pub(super) struct Walk {
    pub st: State,
    pub rng: HighsRandom,
    /// Root LP solution, empty when there is none.
    pub lp: Vec<f64>,
    pub undo: Vec<(usize, u8)>,
    pub q: VecDeque<usize>,
    pub inq: Vec<bool>,
    pub mv: Vec<(usize, u8)>,
    /// Objective of the best feasible point so far (infinity before the first).
    pub best: f64,
    pub budget: u64,
    pub cfg: Cfg,
    /// Free columns, shuffled once.
    pub order: Vec<usize>,
    pub nfree: usize,
    disagree: Vec<usize>,
    ops: Vec<Op>,
}

/// `obj` improves on `best` by more than the tolerance (any feasible point beats infinity).
fn improves(obj: f64, best: f64) -> bool {
    best == f64::INFINITY || obj < best - 1e-9 * (1.0 + best.abs())
}

impl Walk {
    pub(super) fn new(
        mut st: State,
        cfg: Cfg,
        mut rng: HighsRandom,
        lp: Vec<f64>,
        budget: u64,
    ) -> Walk {
        let n = st.n;
        let mut order: Vec<usize> = (0..n).filter(|&j| st.free[j]).collect();
        let nfree = order.len();
        rng.shuffle(&mut order, nfree as HighsInt);
        let mut inq = vec![false; n];
        let q: VecDeque<usize> = order.iter().copied().collect();
        order.iter().for_each(|&j| inq[j] = true);
        let mut ops = vec![Op::Kick];
        if cfg.empty && st.n_act > 0 {
            ops.push(Op::Empty);
        }
        if cfg.ruin {
            ops.push(Op::Ruin);
        }
        st.work_cap = budget;
        Walk {
            st,
            rng,
            lp,
            undo: Vec::new(),
            q,
            inq,
            mv: Vec::new(),
            best: f64::INFINITY,
            budget,
            cfg,
            order,
            nfree,
            disagree: Vec::new(),
            ops,
        }
    }

    /// Descent on the score of the mode: penalised when capacity rows are soft.
    pub(super) fn descend(&mut self) {
        if self.st.penalty {
            self.st
                .descend_penalised(&mut self.q, &mut self.inq, &mut self.undo, self.budget);
        } else {
            self.st
                .descend(&mut self.q, &mut self.inq, &mut self.undo, self.budget);
        }
    }

    /// Queues the columns the undo entries from `mark` touched and their neighbours.
    #[allow(dead_code)] // extension point for the lanes
    pub(super) fn queue_from(&mut self, mark: usize) {
        for t in mark..self.undo.len() {
            self.st
                .push_neighbours(self.undo[t].0, &mut self.inq, &mut self.q);
        }
    }

    /// The prod_ls kick: `KICK_MOVES` random feasible moves, part of them toward the root LP.
    fn kick(&mut self) -> bool {
        let lp_on = !self.lp.is_empty();
        let mut kicked = 0;
        let mut tries = 0;
        if lp_on {
            self.disagree.clear();
            let (st, lp) = (&self.st, &self.lp);
            self.disagree.extend(
                self.order
                    .iter()
                    .copied()
                    .filter(|&j| (lp[j] - st.y[j] as f64).abs() > 0.5),
            );
        }
        while kicked < KICK_MOVES && tries < 20 * KICK_MOVES {
            tries += 1;
            let pair = if !self.disagree.is_empty() && self.rng.fraction() < LP_KICK_SHARE {
                // toward the root LP: a column the incumbent rounds the other way
                let j =
                    self.disagree[self.rng.integer_sup(self.disagree.len() as HighsInt) as usize];
                self.st.toward(j, &self.lp, &mut self.mv)
            } else {
                let j = self.order[self.rng.integer_sup(self.nfree as HighsInt) as usize];
                self.st.moves_of(j, &mut self.mv);
                if self.mv.is_empty() {
                    continue;
                }
                let m = self.mv[self.rng.integer_sup(self.mv.len() as HighsInt) as usize];
                if m.0 == j { [m, m] } else { [(j, 0), m] }
            };
            if let Some(d) = self.st.try_move(&pair) {
                let s = self.undo.len();
                self.st.apply_last(d, &mut self.undo);
                self.queue_from(s);
                kicked += 1;
            }
        }
        kicked > 0
    }
}

fn submit(ms: &mut HighsMipSolver, w: &Walk, base: &[f64]) {
    let x = w.st.solution(base);
    ms.try_solution(&x, kSolutionSourceProdLs);
}

/// Runs the whole search of one call from the state in `w` and submits every improvement.
/// `base` holds the value of every column the search does not move.
pub(super) fn run(ms: &mut HighsMipSolver, w: &mut Walk, base: &[f64]) {
    // no incumbent: construct a start point; the call counts as found once it submits a point
    let mut constructing = w.st.unassigned > 0;
    if constructing && !construct::construct(w) {
        return;
    }
    // Under penalty a descent from a feasible incumbent may end with capacity excess: the
    // incumbent stays the reference point (best), and the descent is undone unless it improves
    let anchored = w.cfg.penalty && !constructing && w.st.feasible();
    let start_obj = w.st.obj;
    if anchored {
        w.best = start_obj;
        w.undo.clear();
    }
    w.descend();
    if anchored {
        if w.st.feasible() && improves(w.st.obj, w.best) {
            w.best = w.st.obj;
            submit(ms, w, base);
        } else {
            w.st.undo_to(&mut w.undo, 0);
            w.st.obj = start_obj;
        }
    } else if w.st.feasible() {
        w.best = w.st.obj;
        submit(ms, w, base);
        w.st.cnt.construct_found += constructing as u64;
        constructing = false;
    }

    // iterated local search; after the root, part of the kicks follow the root LP solution
    if !w.lp.is_empty() && !ms.terminate() && !w.st.timed_out {
        // path relinking toward the rounded root LP (Glover, Laguna & Marti 2000, "Fundamentals
        // of scatter search and path relinking"): take every feasible step toward it, whatever
        // its cost, then descend from where the walk ends
        w.undo.clear();
        let obj0 = w.st.obj;
        let order = std::mem::take(&mut w.order);
        for _ in 0..RELINK_PASSES {
            let mut moved = false;
            for &j in &order {
                if w.st.work > w.budget || (w.lp[j] - w.st.y[j] as f64).abs() <= 0.5 {
                    continue;
                }
                let pair = w.st.toward(j, &w.lp, &mut w.mv);
                if let Some(d) = w.st.try_move(&pair) {
                    let s = w.undo.len();
                    w.st.apply_last(d, &mut w.undo);
                    w.queue_from(s);
                    moved = true;
                }
            }
            if !moved {
                break;
            }
        }
        w.order = order;
        w.descend();
        if w.st.feasible() && improves(w.st.obj, w.best) {
            w.best = w.st.obj;
            submit(ms, w, base);
            w.st.cnt.construct_found += constructing as u64;
            constructing = false;
        } else {
            w.st.undo_to(&mut w.undo, 0);
            w.st.obj = obj0;
        }
    }
    let mut stall = 0;
    let mut round = 0usize;
    while stall < STALL_KICKS && w.st.work <= w.budget && !ms.terminate() && !w.st.timed_out {
        w.undo.clear();
        let obj0 = w.st.obj;
        let op = w.ops[round % w.ops.len()];
        round += 1;
        let changed = match op {
            Op::Kick => w.kick(),
            Op::Empty => empty::perturb(w),
            Op::Ruin => ruin::perturb(w),
        };
        w.descend();
        if w.st.feasible() && improves(w.st.obj, w.best) {
            w.best = w.st.obj;
            w.st.cnt.ruin_applied += (op == Op::Ruin && changed) as u64;
            stall = 0;
            submit(ms, w, base);
            w.st.cnt.construct_found += constructing as u64;
            constructing = false;
        } else {
            w.st.undo_to(&mut w.undo, 0);
            w.st.obj = obj0;
            stall += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::test_util::Mb;
    use super::*;

    #[test]
    fn a_penalised_descent_that_ends_infeasible_is_undone() {
        // 2 items, 2 agents with capacities 10 and 9, weights 6 and 5: incumbent A@0, B@1
        // (feasible, cost 2); B@0 earns 101 but then A@0 and B@0 overload agent 0 (11 > 10)
        let mut m = Mb::new();
        m.bin(1.0); // A@0
        m.bin(5.0); // A@1
        m.bin(-100.0); // B@0
        m.bin(1.0); // B@1
        m.row(&[(0, 1.0), (1, 1.0)], 1.0, 1.0);
        m.row(&[(2, 1.0), (3, 1.0)], 1.0, 1.0);
        m.row(&[(0, 6.0), (2, 5.0)], f64::NEG_INFINITY, 10.0);
        m.row(&[(1, 6.0), (3, 5.0)], f64::NEG_INFINITY, 9.0);
        let mut v = m.view();
        v.inc = vec![1.0, 0.0, 0.0, 1.0];
        let cfg = Cfg {
            assign_ls: true,
            penalty: true,
            ..Cfg::default()
        };
        let mut w = Walk::for_test(&v, cfg, 3);
        assert!(w.st.feasible());
        let obj0 = w.st.obj;
        let y0 = w.st.y.clone();
        // the guard run() applies: best is the incumbent, an infeasible descent is undone
        w.best = obj0;
        w.undo.clear();
        w.descend();
        if !(w.st.feasible() && improves(w.st.obj, w.best)) {
            w.st.undo_to(&mut w.undo, 0);
            w.st.obj = obj0;
        }
        assert!(w.st.feasible());
        assert!(w.st.obj <= obj0);
        if w.st.obj == obj0 {
            assert_eq!(w.st.y, y0);
        }
    }
}
