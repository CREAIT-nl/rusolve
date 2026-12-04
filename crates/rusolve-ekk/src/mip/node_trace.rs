//! Per-node search trace (`mip_node_trace_file`): a research harness that writes one line per
//! node of the main search, so that the proof tree can be taken apart offline: how each node
//! ended, its LP bound and iterations, the time of its components, and the scores of its
//! branching. Off by default: with the option empty nothing here runs.
//!
//! This file is rusolve's own (not a HiGHS translation). Reporting only: the search never reads
//! what is recorded here, so the node counts and LP iterations are the same with the trace on
//! and off (`tools/bench/identity.sh`).
//!
//! Format: tab-separated text through a buffered writer; `#` lines name the columns.
//!
//! - `N` one record per node, written when the node is done with (branched or pruned) or put
//!   back on the queue (fate `q`, the same id comes back later). Ids count from 1 in the order
//!   nodes are first touched; parent 0 is "none" (the root, or a sibling whose parent is not
//!   known). A node can have more than one record (requeued); sum its costs over its records and
//!   take the fate of the last.
//!
//! The last eleven `N` columns (`lp1_inv_us` ...) split the node's first LP solve into exclusive
//! buckets (INVERT, dual steepest-edge weights from scratch, basis setup, accuracy test,
//! row-wise matrix, primal and dual recompute) and count INVERTs whose exact input was inverted
//! before; see `work.rs` (split). The rest of `lp1_us` is pivots, the Highs layer and scaling.
//!
//! - `S` one record per node-separation round: node id, round, LP objective before and after,
//!   time, LP iterations, cuts added.
//! - `E` the end of the solve.
//!
//! Fates: `b` branched; `pp` infeasible by propagation before the LP; `pa` infeasible by
//! propagation after the LP (reduced-cost and dual fixing); `pi` LP infeasible; `po` LP stopped
//! at the objective limit; `pl` LP bound above the cutoff; `in` / `io` LP solution integral,
//! a new incumbent / not; `pf` every integer fixed and the node given up; `q` back on the queue;
//! `qb` / `qp` pruned when put on the queue (bound / propagation); `sb` / `sp` a sibling pruned
//! by bound / propagation before it was evaluated.
//!
//! Times are wall-clock microseconds per component (`lp` node LP solves, `prop` propagation,
//! symmetry and reduced-cost fixing, `conf` conflict analysis, `eval` the whole node evaluation,
//! `sepa` node separation, `heur` heuristics at the node, `br` branching-candidate selection
//! including strong branching). `path` is the order-independent hash of the node's branching
//! bound changes in original columns, the key of `mip/branch_oracle.rs`, so nodes of two runs
//! can be matched.

use crate::mip::branch_oracle::elem_hash;
use crate::mip::domain::HighsDomain;
use crate::mip::search::HighsSearch;
use crate::prelude::*;
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicI64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// Component slots of [`NodeAcc::ns`].
pub(crate) const C_LP: usize = 0;
pub(crate) const C_PROP: usize = 1;
pub(crate) const C_CONF: usize = 2;
pub(crate) const C_EVAL: usize = 3;
pub(crate) const C_SEPA: usize = 4;
pub(crate) const C_HEUR: usize = 5;
pub(crate) const C_BR: usize = 6;
pub(crate) const NCOMP: usize = 7;

/// The start of a timed section when the trace is on.
#[inline]
pub(crate) fn tr_t0(on: bool) -> Option<Instant> {
    if on { Some(Instant::now()) } else { None }
}

/// One node-separation round.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SepaRound {
    pub obj_before: f64,
    pub obj_after: f64,
    pub ns: u64,
    pub iters: i64,
    pub ncuts: i64,
}

/// Scores of one branching (fractional candidates of the final selection).
#[derive(Clone, Copy, Debug)]
pub(crate) struct BranchInfo {
    pub ncand: u32,
    pub best: f64,
    pub second: f64,
    /// Other candidates within the selection's own tie window (`score > best - feastol`).
    pub n_eq: u32,
    /// Other candidates with a score of at least 99 % / 90 % of the best.
    pub n1: u32,
    pub n10: u32,
    /// Whether the best / second-best candidate was scored by pseudocosts reliable before any
    /// strong branching at this node (-1: no second candidate).
    pub rel_best: i8,
    pub rel_second: i8,
}

/// What a node collects while it is processed; kept on its stack entry.
#[derive(Clone, Debug)]
pub(crate) struct NodeAcc {
    pub id: i64,
    pub parent: i64,
    started: bool,
    done: bool,
    origin: u8,
    evals: u32,
    lb_in: f64,
    lp1: f64,
    lp_solves: u32,
    lp_iters: i64,
    lp1_iters: i64,
    lp1_ns: u64,
    /// split of the first solve (`work.rs` split): delta of the thread-local slots
    lp1_split: crate::work::SplitSnap,
    pub ns: [u64; NCOMP],
    sepa_rounds: u32,
    sb_iters: i64,
    /// the last node LP stopped at the objective limit
    objbound: bool,
    /// 0 none, 1 integral LP that improved the incumbent, 2 integral LP that did not
    integral: u8,
    br: Option<BranchInfo>,
}

impl NodeAcc {
    pub(crate) fn new(id: i64, parent: i64) -> Self {
        NodeAcc {
            id,
            parent,
            started: false,
            done: false,
            origin: 0,
            evals: 0,
            lb_in: f64::NAN,
            lp1: f64::NAN,
            lp_solves: 0,
            lp_iters: 0,
            lp1_iters: 0,
            lp1_ns: 0,
            lp1_split: [0; crate::work::SPLIT_LEN],
            ns: [0; NCOMP],
            sepa_rounds: 0,
            sb_iters: 0,
            objbound: false,
            integral: 0,
            br: None,
        }
    }

    /// Records one node LP solve.
    pub(crate) fn lp_solve(
        &mut self,
        iters: i64,
        ns: u64,
        obj: f64,
        objbound: bool,
        split: crate::work::SplitSnap,
    ) {
        self.objbound = objbound;
        if self.lp_solves == 0 {
            self.lp1_iters = iters;
            self.lp1_ns = ns;
            self.lp1_split = split;
            self.lp1 = obj;
        }
        self.lp_solves += 1;
        self.lp_iters += iters;
        self.ns[C_LP] += ns;
    }

    pub(crate) fn set_integral(&mut self, improved: bool) {
        self.integral = if improved { 1 } else { 2 };
    }

    pub(crate) fn add_sb_iters(&mut self, iters: i64) {
        self.sb_iters += iters;
    }

    pub(crate) fn set_branch(&mut self, b: BranchInfo) {
        self.br = Some(b);
    }

    pub(crate) fn has_lp(&self) -> bool {
        self.lp_solves > 0
    }

    pub(crate) fn integral(&self) -> u8 {
        self.integral
    }
}

/// The trace file of one solve (`HighsMipSolver::stats_`); `None` when the option is empty.
pub(crate) struct NodeTrace {
    out: Mutex<BufWriter<std::fs::File>>,
    next_id: AtomicI64,
    start: Instant,
    rounds: Mutex<Vec<SepaRound>>,
}

impl std::fmt::Debug for NodeTrace {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("NodeTrace")
    }
}

const HEADER: &str = "# N id parent depth fate inbr origin evals restart t_ms lb_in lp1 lp lb cutoff \
lp_solves lp_iters lp1_iters lp1_us lp_us prop_us conf_us eval_us sepa_us sepa_rounds heur_us br_us \
sb_iters ncand col first best second n_eq n1 n10 rel_best rel_second path \
lp1_inv_us lp1_inv_n lp1_inv_hit_any lp1_inv_hit_prev lp1_dse_us lp1_dse_n lp1_devex lp1_setup_us \
lp1_fse_us lp1_ar_us lp1_pd_us\n\
# S node round obj_before obj_after us iters ncuts\n\
# E nodes t_ms\n";

/// Microseconds of `ns` nanoseconds, rounded down.
fn us(ns: u64) -> u64 {
    ns / 1000
}

impl NodeTrace {
    /// Opens (truncates) the trace file; a failure is reported once on stderr and the solve runs
    /// without a trace.
    pub(crate) fn open(path: &str) -> Option<Arc<NodeTrace>> {
        match std::fs::File::create(path) {
            Ok(f) => {
                let mut w = BufWriter::with_capacity(1 << 20, f);
                let _ = w.write_all(HEADER.as_bytes());
                Some(Arc::new(NodeTrace {
                    out: Mutex::new(w),
                    next_id: AtomicI64::new(1),
                    start: Instant::now(),
                    rounds: Mutex::new(Vec::new()),
                }))
            }
            Err(e) => {
                eprintln!("mip_node_trace_file {path}: {e}; node trace off");
                None
            }
        }
    }

    pub(crate) fn new_id(&self) -> i64 {
        self.next_id.fetch_add(1, Ordering::Relaxed)
    }

    fn t_ms(&self) -> f64 {
        self.start.elapsed().as_secs_f64() * 1e3
    }

    pub(crate) fn push_round(&self, r: SepaRound) {
        self.rounds
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .push(r);
    }

    pub(crate) fn take_rounds(&self) -> Vec<SepaRound> {
        std::mem::take(&mut *self.rounds.lock().unwrap_or_else(|e| e.into_inner()))
    }

    pub(crate) fn write_rounds(&self, node: i64, rounds: &[SepaRound]) {
        let mut w = self.out.lock().unwrap_or_else(|e| e.into_inner());
        for (i, r) in rounds.iter().enumerate() {
            let _ = writeln!(
                w,
                "S\t{node}\t{i}\t{}\t{}\t{}\t{}\t{}",
                r.obj_before,
                r.obj_after,
                us(r.ns),
                r.iters,
                r.ncuts
            );
        }
    }

    /// The node record. `branch` is the branched column (presolved index) and whether the down
    /// child is visited first.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn node(
        &self,
        ms: &HighsMipSolver,
        acc: &NodeAcc,
        fate: &str,
        inbr: bool,
        depth: HighsInt,
        lp: f64,
        lb: f64,
        dom: &HighsDomain,
        branch: Option<(HighsInt, bool)>,
    ) {
        let ncol = ms.num_col() as usize;
        let idx = ms.mipdata_.post_solve_stack.get_orig_cols_index();
        let orig = |j: HighsInt| -> HighsInt {
            if idx.len() >= ncol && j >= 0 && (j as usize) < ncol {
                idx[j as usize]
            } else {
                j
            }
        };
        let stack = dom.get_domain_change_stack();
        let path = dom.get_branching_positions().iter().fold(0u64, |k, &p| {
            let chg = &stack[p as usize];
            k.wrapping_add(elem_hash(
                orig(chg.column),
                chg.boundtype == HighsBoundType::kLower,
                chg.boundval,
            ))
        });
        let (col, first) = match branch {
            Some((j, down)) => (orig(j), if down { "D" } else { "U" }),
            None => (-1, "-"),
        };
        let mut w = self.out.lock().unwrap_or_else(|e| e.into_inner());
        let _ = write!(
            w,
            "N\t{}\t{}\t{depth}\t{fate}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{lp}\t{lb}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
            acc.id,
            acc.parent,
            inbr as u8,
            acc.origin,
            acc.evals,
            ms.mipdata_.num_restarts,
            self.t_ms(),
            acc.lb_in,
            acc.lp1,
            ms.mipdata_.upper_limit,
            acc.lp_solves,
            acc.lp_iters,
            acc.lp1_iters,
            us(acc.lp1_ns),
            us(acc.ns[C_LP]),
            us(acc.ns[C_PROP]),
            us(acc.ns[C_CONF]),
            us(acc.ns[C_EVAL]),
            us(acc.ns[C_SEPA]),
            acc.sepa_rounds,
            us(acc.ns[C_HEUR]),
            us(acc.ns[C_BR]),
            acc.sb_iters,
        );
        let sp = &acc.lp1_split;
        let nt = crate::work::SPLIT_NT;
        use crate::work::{SPLIT_AR, SPLIT_DSE, SPLIT_FSE, SPLIT_INV, SPLIT_PD, SPLIT_SETUP};
        let split_cols = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            us(sp[SPLIT_INV]),
            sp[nt + SPLIT_INV],
            sp[2 * nt + crate::work::SPLIT_EV_HIT_ANY],
            sp[2 * nt + crate::work::SPLIT_EV_HIT_PREV],
            us(sp[SPLIT_DSE]),
            sp[nt + SPLIT_DSE],
            sp[2 * nt + crate::work::SPLIT_EV_DEVEX],
            us(sp[SPLIT_SETUP]),
            us(sp[SPLIT_FSE]),
            us(sp[SPLIT_AR]),
            us(sp[SPLIT_PD]),
        );
        let _ = match &acc.br {
            Some(b) => writeln!(
                w,
                "{}\t{col}\t{first}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{path:x}\t{}",
                b.ncand,
                b.best,
                b.second,
                b.n_eq,
                b.n1,
                b.n10,
                b.rel_best,
                b.rel_second,
                split_cols
            ),
            None => writeln!(
                w,
                "0\t{col}\t{first}\tnan\tnan\t0\t0\t0\t-1\t-1\t{path:x}\t{split_cols}"
            ),
        };
    }

    /// The end of the solve: one `E` line, then flush.
    pub(crate) fn finish(&self, ms: &HighsMipSolver) {
        let mut w = self.out.lock().unwrap_or_else(|e| e.into_inner());
        let _ = writeln!(w, "E\t{}\t{:.3}", ms.mipdata_.num_nodes, self.t_ms());
        let _ = w.flush();
    }
}

impl HighsSearch {
    /// Whether this search writes the node trace: the main search of a solve with the trace on.
    #[inline]
    pub(crate) fn tr_on(&self, ms: &HighsMipSolver) -> bool {
        !self.inheuristic && ms.stats_.node_trace.is_some()
    }

    /// When strong branching closes one side of a candidate, the node continues on a new stack
    /// entry with that column fixed (`select_branching_candidate`, which marks the entry below with
    /// `skip_depth_count`). It is the same tree node, so its record moves to the new entry; the
    /// entry below keeps a finished copy of the ids, so that a later child of it names this node
    /// as its parent.
    fn tr_adopt(&mut self) {
        let n = self.nodestack.len() - 1;
        if n == 0 || self.nodestack[n].tr.is_some() || self.nodestack[n - 1].skip_depth_count != 1 {
            return;
        }
        let acc = match self.nodestack[n - 1].tr.as_mut() {
            Some(below) if below.started && !below.done => {
                let mut stub = NodeAcc::new(below.id, below.parent);
                stub.started = true;
                stub.done = true;
                std::mem::replace(&mut **below, stub)
            }
            _ => return,
        };
        self.nodestack[n].tr = Some(Box::new(acc));
    }

    /// The accumulator of the current node; created, and given an id, at the first touch.
    pub(crate) fn tr_acc(&mut self, ms: &HighsMipSolver) -> &mut NodeAcc {
        self.tr_adopt();
        let n = self.nodestack.len() - 1;
        let fresh = match &self.nodestack[n].tr {
            None => true,
            Some(a) => a.done,
        };
        if fresh {
            let (id, parent) = match &self.nodestack[n].tr {
                Some(a) => (a.id, a.parent),
                None => (0, self.tr_parent_id(n)),
            };
            self.nodestack[n].tr = Some(Box::new(NodeAcc::new(id, parent)));
        }
        let lb = self.nodestack[n].lower_bound;
        let origin = self.eval_origin;
        let acc = self.nodestack[n].tr.as_mut().unwrap();
        if !acc.started {
            acc.started = true;
            if acc.id == 0 {
                acc.id = ms.stats_.node_trace.as_ref().map_or(0, |t| t.new_id());
            }
            acc.origin = origin;
            acc.lb_in = lb;
        }
        acc
    }

    /// The id of the stack entry below entry `n` (its parent), 0 when none.
    fn tr_parent_id(&self, n: usize) -> i64 {
        if n == 0 {
            return 0;
        }
        self.nodestack[n - 1].tr.as_ref().map_or(0, |a| a.id)
    }

    /// Counts one evaluation of the current node and adds its components.
    pub(crate) fn tr_eval(&mut self, ms: &HighsMipSolver, tm: &[u64; NCOMP], t0: Instant) {
        let acc = self.tr_acc(ms);
        acc.evals += 1;
        for (a, t) in acc.ns.iter_mut().zip(tm.iter()) {
            *a += *t;
        }
        acc.ns[C_EVAL] += t0.elapsed().as_nanos() as u64;
    }

    /// Writes the record of the current node and marks it done.
    pub(crate) fn tr_emit(
        &mut self,
        ms: &HighsMipSolver,
        fate: &str,
        branch: Option<(HighsInt, bool)>,
    ) {
        let Some(trace) = ms.stats_.node_trace.clone() else {
            return;
        };
        let depth = self.get_current_depth();
        let inbr = self.inbranching;
        self.tr_acc(ms);
        let n = self.nodestack.len() - 1;
        let (lp, lb) = (
            self.nodestack[n].lp_objective,
            self.nodestack[n].lower_bound,
        );
        let acc = self.nodestack[n].tr.as_mut().unwrap();
        trace.node(ms, acc, fate, inbr, depth, lp, lb, &self.localdom, branch);
        acc.done = true;
    }

    /// The fate of a node `evaluate_node` closed (`result` is not open or suboptimal).
    pub(crate) fn tr_pruned(&mut self, ms: &HighsMipSolver, result: HighsSearch_NodeResult) {
        let n = self.nodestack.len() - 1;
        let (had_lp, integral, objbound) = match &self.nodestack[n].tr {
            Some(a) => (a.has_lp(), a.integral(), a.objbound),
            None => (false, 0, false),
        };
        let fate = match result {
            HighsSearch_NodeResult::kDomainInfeasible => {
                if had_lp {
                    "pa"
                } else {
                    "pp"
                }
            }
            HighsSearch_NodeResult::kLpInfeasible => "pi",
            _ if integral == 1 => "in",
            _ if integral == 2 => "io",
            _ if objbound => "po",
            _ => "pl",
        };
        self.tr_emit(ms, fate, None);
    }

    /// A child that is pruned before it is evaluated or pushed (`backtrack`, `backtrackPlunge`,
    /// `currentNodeToQueue`): its own record, child of the stack entry `parent`.
    pub(crate) fn tr_unpushed(
        &self,
        ms: &HighsMipSolver,
        parent: usize,
        bound: bool,
        depth: HighsInt,
    ) {
        let Some(trace) = ms.stats_.node_trace.as_ref() else {
            return;
        };
        let pid = self.nodestack[parent].tr.as_ref().map_or(0, |a| a.id);
        let mut acc = NodeAcc::new(trace.new_id(), pid);
        acc.started = true;
        acc.lb_in = self.nodestack[parent].lower_bound;
        let fate = if bound { "sb" } else { "sp" };
        trace.node(
            ms,
            &acc,
            fate,
            false,
            depth,
            f64::NAN,
            f64::NAN,
            &self.localdom,
            None,
        );
    }

    /// Whether the current node has been evaluated (has a record in progress).
    pub(crate) fn tr_started(&self) -> bool {
        self.nodestack
            .last()
            .and_then(|d| d.tr.as_ref())
            .is_some_and(|a| a.started && !a.done)
    }

    /// The ids a node put on the queue carries: its own (0 when it was never evaluated) and its
    /// parent's.
    pub(crate) fn tr_queue_ids(&mut self) -> [i64; 2] {
        self.tr_adopt();
        let n = self.nodestack.len() - 1;
        match &self.nodestack[n].tr {
            Some(a) => [a.id, a.parent],
            None => [0, self.tr_parent_id(n)],
        }
    }

    /// Summarises the scores of the final candidate selection (`self.tr_scores`, filled by
    /// `select_branching_candidate`) for the chosen candidate `k`.
    pub(crate) fn tr_branch_info(
        &mut self,
        ms: &HighsMipSolver,
        k: HighsInt,
        ncand: usize,
        feastol: f64,
    ) {
        let scores = std::mem::take(&mut self.tr_scores);
        let rel = |j: HighsInt| -> i8 { self.tr_init_rel.get(j as usize).map_or(-1, |&r| r as i8) };
        let best = scores
            .iter()
            .find(|&&(j, _)| j == k)
            .map_or(f64::NAN, |&(_, s)| s);
        let mut second = f64::NAN;
        let mut ksecond = -1;
        let (mut n_eq, mut n1, mut n10) = (0u32, 0u32, 0u32);
        for &(j, s) in scores.iter() {
            if j == k {
                continue;
            }
            if second.is_nan() || s > second {
                second = s;
                ksecond = j;
            }
            n_eq += (s > best - feastol) as u32;
            n1 += (s >= 0.99 * best) as u32;
            n10 += (s >= 0.9 * best) as u32;
        }
        let info = BranchInfo {
            ncand: ncand as u32,
            best,
            second,
            n_eq,
            n1,
            n10,
            rel_best: rel(k),
            rel_second: if ksecond >= 0 { rel(ksecond) } else { -1 },
        };
        self.tr_scores = scores;
        self.tr_acc(ms).set_branch(info);
    }

    /// Adds the time since `t` to component `slot` of the evaluation in progress.
    #[inline]
    pub(crate) fn tr_lap(&mut self, t: Option<Instant>, slot: usize) {
        if let Some(t) = t {
            self.tr_tm[slot] += t.elapsed().as_nanos() as u64;
        }
    }

    /// Adds the time since `t0` to component `slot` of the current node.
    pub(crate) fn tr_add(&mut self, ms: &HighsMipSolver, slot: usize, t0: Instant) {
        if self.nodestack.is_empty() {
            return;
        }
        let acc = self.tr_acc(ms);
        acc.ns[slot] += t0.elapsed().as_nanos() as u64;
    }

    /// After a node-separation call: its time, and its rounds as `S` records.
    pub(crate) fn tr_sepa(&mut self, ms: &HighsMipSolver, t0: Instant) {
        let Some(trace) = ms.stats_.node_trace.clone() else {
            return;
        };
        let rounds = trace.take_rounds();
        if self.nodestack.is_empty() {
            return;
        }
        let acc = self.tr_acc(ms);
        acc.ns[C_SEPA] += t0.elapsed().as_nanos() as u64;
        acc.sepa_rounds += rounds.len() as u32;
        let id = acc.id;
        trace.write_rounds(id, &rounds);
    }
}
