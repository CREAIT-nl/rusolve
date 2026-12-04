//! Penalty mode, `mip_assign_ls_penalty`: capacity rows are soft and the search crosses the
//! capacity boundary under an adaptive penalty.
//!
//! Score = objective + sum over violated capacity rows of `w_r * excess_r / norm_r`; hard rows
//! stay hard. Sources: Yagiura, Ibaraki and Glover, "An ejection chain approach for the
//! generalized assignment problem", INFORMS J. Computing 16 (2004) 133-151 (adaptive capacity
//! weights), and Garcia-Martinez, Rodriguez, Lozano, "Strategic oscillation for the quadratic
//! multiple knapsack problem", Comput. Optim. Appl. 58 (2014) 161-185. The weight of a violated
//! row grows by one unit `w0` at a local minimum of the score (Feasibility Jump, Luteberget and
//! Sartor, Math. Prog. Comp. 15 (2023); PAWS, Thornton, Pullan and Terry 2004) and decays
//! toward `w0` once a descent ends feasible. The violation is normalised by the row's largest
//! coefficient as in NuPBO (Chu, Cai and Luo, CP 2023).

use super::state::State;
use std::collections::VecDeque;

/// Weight bumps in one descent.
pub(super) const MAX_BUMPS: usize = 30;
/// Decay of a weight toward `w0` after a feasible descent.
pub(super) const DECAY: f64 = 0.5;

impl State {
    /// Raises the weight of every violated capacity row by `w0` and queues its members.
    /// Returns whether a row was bumped.
    pub(super) fn bump(&mut self, q: &mut VecDeque<usize>, inq: &mut [bool]) -> bool {
        let mut any = false;
        for t in 0..self.cap_rows.len() {
            let i = self.cap_rows[t];
            if self.excess(i, self.act[i]) > 0.0 {
                self.w[i] += self.w0;
                any = true;
                for e in self.row(i) {
                    let c = self.rindex[e];
                    if self.free[c] && !inq[c] {
                        inq[c] = true;
                        q.push_back(c);
                    }
                }
            }
        }
        if any {
            self.cnt.bumps += 1;
        }
        any
    }

    /// Every weight decays toward `w0`.
    pub(super) fn decay(&mut self) {
        for t in 0..self.cap_rows.len() {
            let i = self.cap_rows[t];
            self.w[i] = (DECAY * self.w[i]).max(self.w0);
        }
    }

    /// Descends on the penalised score; at a local minimum that still has capacity excess,
    /// bumps the violated rows and descends again (at most `MAX_BUMPS` times). When the
    /// descent ends with no excess the weights decay.
    pub(super) fn descend_penalised(
        &mut self,
        q: &mut VecDeque<usize>,
        inq: &mut [bool],
        undo: &mut Vec<(usize, u8)>,
        budget: u64,
    ) {
        let mut bumps = 0;
        loop {
            self.descend(q, inq, undo, budget);
            if self.nviol == 0 {
                self.decay();
                return;
            }
            if bumps >= MAX_BUMPS || self.work > budget || self.timed_out {
                return;
            }
            bumps += 1;
            if !self.bump(q, inq) {
                return;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::test_util;

    #[test]
    fn score_and_weights() {
        // two items of weight 6 and 7, two bins of capacity 10: both in bin 0 is excess 3 once open
        let mut st = test_util::tiny_binpack_state(&[6.0, 7.0], 2, 10.0, true);
        let cap = st.cap_rows[0];
        assert_eq!(st.nviol, 0);
        let mut undo = Vec::new();
        st.force(0, 1, &mut undo); // bin 0 is closed: the row reads 6 > 0
        assert!(st.nviol > 0);
        st.force(2, 1, &mut undo);
        let a = st.act[cap];
        assert!(st.pen(cap, a) > 0.0);
        // the penalty is weight * excess / norm
        let expect = st.w[cap] * st.excess(cap, a) / st.norm[cap];
        assert_eq!(st.pen(cap, a), expect);
        // bump adds w0 to the violated row, decay brings it back to w0
        let mut q = std::collections::VecDeque::new();
        let mut inq = vec![false; st.n];
        let w_before = st.w[cap];
        assert!(st.bump(&mut q, &mut inq));
        assert_eq!(st.w[cap], w_before + st.w0);
        assert_eq!(st.cnt.bumps, 1);
        assert!(!q.is_empty());
        st.decay();
        assert_eq!(st.w[cap], (0.5 * (w_before + st.w0)).max(st.w0));
        for _ in 0..10 {
            st.decay();
        }
        assert_eq!(st.w[cap], st.w0);
    }
}
