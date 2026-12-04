//! `mip_cp_sched_start`: a schedule heuristic whose result becomes the MIP start of a CP model
//! that the linearization solves (`cp_solve.rs`).
//!
//! The class of a model cannot be read off its matrix, so the model declares it: intervals with
//! constant sizes, no-overlap and cumulative sets, and precedence rows between interval columns.
//! This module reads exactly that, builds a schedule, maps it to the user's columns and checks it
//! on the user's objects and rows. The caller extends it to the derived columns of the
//! linearization (`rusolve_io::cp_lin::complete_aux`) and installs it with the ported
//! `Highs::set_solution`; the MIP adopts it only if its own feasibility check passes, then improves
//! and proves it. Anything the reader does not understand is a decline with a reason, never a
//! guess.
//!
//! Sources of the algorithm:
//! - Serial schedule generation scheme with priority rules (latest finish time, most total
//!   successors): R. Kolisch, "Serial and parallel resource-constrained project scheduling
//!   methods revisited: Theory and computation", European Journal of Operational Research 90
//!   (1996) 320-333.
//! - Regret-based biased random sampling: A. Drexl, "Scheduling of project networks by job
//!   assignment", Management Science 37 (1991) 1590-1602 (the selection weights are the regrets
//!   of the priority values, as in Kolisch 1996).
//! - Forward-backward improvement (double justification): V. Valls, F. Ballestin and S.
//!   Quintanilla, "Justification and RCPSP: A technique that pays", European Journal of
//!   Operational Research 165 (2005) 375-386. The backward pass is the forward scheme on the
//!   time-reversed problem.
//! - Tabu search on the critical path with the N5 neighbourhood (swaps at the borders of critical
//!   blocks) when every resource has capacity 1: E. Nowicki and C. Smutnicki, "A fast taboo search
//!   algorithm for the job shop problem", Management Science 42 (1996) 797-813.
//!
//! The objective is regular when every cost is nonnegative and sits on an interval start or end
//! column, or on a column that is only ever bounded below by interval times (`mk - end >= c`, the
//! makespan form). Anything else is searched through the makespan as a proxy and reported as such.
//! The run is deterministic for a given `random_seed`: the passes and tabu iterations are counted
//! in work units derived from the budget option (not from the clock), and the clock only stops a
//! run that is several times slower than the work units assume, which can change the result.

use rusolve_ekk::lp_data::hconst::{HighsVarType, MatrixFormat, ObjSense};
use rusolve_ekk::lp_data::highs_lp::HighsLp;
use rusolve_ekk::lp_data::highs_options::HighsOptions;
use rusolve_io::{CpModel, CpTerm, CpTol};
use serde_json::{Value, json};
use std::collections::HashMap;
use std::time::Instant;

/// Caps on the work of one run (the time budget is only a safety stop on top of these).
const SAMPLE_CAP: usize = 3000;
/// Work per budget second on a disjunctive model: sampling passes and tabu iterations. The clock
/// stops a run at `SAFETY_FACTOR` times the budget, so these decide the result on normal machines.
const SAMPLES_PER_S: f64 = 300.0;
const TABU_ITERS_PER_S: f64 = 20_000.0;
const SAFETY_FACTOR: f64 = 4.0;
const TABU_ITER_CAP: usize = 200_000;
/// Stop the tabu search after this many iterations without a new best.
const TABU_STALE_CAP: usize = 30_000;
const HORIZON_CAP: i64 = 2_000_000;
const ACTIVITY_CAP: usize = 4000;
const NONE: i64 = i64::MAX / 4;

// ---------------------------------------------------------------------------------------------
// the scheduling problem

/// One resource: a no-overlap set (capacity 1, demand 1) or a cumulative with constant demands.
#[derive(Debug, Clone)]
struct Resource {
    cap: i64,
    users: Vec<(usize, i64)>,
}

/// `s_to >= s_from + lag` for every edge; release and latest are bounds on the start.
#[derive(Debug, Clone)]
struct Prob {
    dur: Vec<i64>,
    release: Vec<i64>,
    latest: Vec<i64>,
    res: Vec<Resource>,
    act_res: Vec<Vec<(usize, i64)>>,
    edges: Vec<(usize, usize, i64)>,
    preds: Vec<Vec<(usize, i64)>>,
    succs: Vec<Vec<(usize, i64)>>,
    horizon: i64,
}

impl Prob {
    fn new(
        dur: Vec<i64>,
        release: Vec<i64>,
        latest: Vec<i64>,
        res: Vec<Resource>,
        edges: Vec<(usize, usize, i64)>,
    ) -> Result<Self, String> {
        let n = dur.len();
        let mut act_res = vec![Vec::new(); n];
        for (r, rs) in res.iter().enumerate() {
            for &(a, d) in &rs.users {
                act_res[a].push((r, d));
            }
        }
        let mut preds = vec![Vec::new(); n];
        let mut succs = vec![Vec::new(); n];
        for &(i, j, l) in &edges {
            preds[j].push((i, l));
            succs[i].push((j, l));
        }
        // every placement fits before this time even without deadlines: the serial scheme starts
        // an activity at the latest at the end of everything else
        let pos_lag: i64 = edges.iter().fold(0i64, |a, e| a.saturating_add(e.2.max(0)));
        let horizon = dur
            .iter()
            .try_fold(0i64, |a, &d| a.checked_add(d))
            .and_then(|a| a.checked_add(release.iter().copied().max().unwrap_or(0)))
            .and_then(|a| a.checked_add(pos_lag))
            .and_then(|a| a.checked_add(1))
            .unwrap_or(i64::MAX);
        if horizon > HORIZON_CAP {
            return Err(format!(
                "the time horizon ({horizon} time points) is above {HORIZON_CAP}"
            ));
        }
        let p = Prob {
            dur,
            release,
            latest,
            res,
            act_res,
            edges,
            preds,
            succs,
            horizon,
        };
        p.topo().ok_or_else(|| {
            "the precedence rows between interval columns contain a cycle (an equality or a maximum \
             time lag between two intervals counts as one)".to_string()
        })?;
        Ok(p)
    }

    fn n(&self) -> usize {
        self.dur.len()
    }

    /// A topological order of the precedence graph, `None` on a cycle.
    fn topo(&self) -> Option<Vec<usize>> {
        let n = self.n();
        let mut indeg: Vec<usize> = self.preds.iter().map(|p| p.len()).collect();
        let mut order: Vec<usize> = (0..n).filter(|&i| indeg[i] == 0).collect();
        let mut k = 0;
        while k < order.len() {
            let i = order[k];
            k += 1;
            for &(j, _) in &self.succs[i] {
                indeg[j] -= 1;
                if indeg[j] == 0 {
                    order.push(j);
                }
            }
        }
        (order.len() == n).then_some(order)
    }

    /// The problem with time reversed around `t`: `s'_i = t - s_i - d_i`. An edge `i -> j` of
    /// lag `l` becomes `j -> i` with lag `l + d_j - d_i`.
    fn reversed(&self, t: i64) -> Prob {
        let n = self.n();
        let release = (0..n)
            .map(|i| {
                if self.latest[i] >= NONE {
                    0
                } else {
                    (t - self.latest[i] - self.dur[i]).max(0)
                }
            })
            .collect();
        let latest = (0..n).map(|i| t - self.release[i] - self.dur[i]).collect();
        let edges: Vec<(usize, usize, i64)> = self
            .edges
            .iter()
            .map(|&(i, j, l)| (j, i, l + self.dur[j] - self.dur[i]))
            .collect();
        let mut preds = vec![Vec::new(); n];
        let mut succs = vec![Vec::new(); n];
        for &(i, j, l) in &edges {
            preds[j].push((i, l));
            succs[i].push((j, l));
        }
        Prob {
            dur: self.dur.clone(),
            release,
            latest,
            res: self.res.clone(),
            act_res: self.act_res.clone(),
            edges,
            preds,
            succs,
            horizon: self.horizon + t.max(0),
        }
    }

    /// Longest path from the start of `i` to the end of the project, counting `i`'s duration.
    fn tails(&self) -> Vec<i64> {
        let order = self.topo().expect("checked acyclic");
        let mut q = self.dur.clone();
        for &i in order.iter().rev() {
            for &(j, l) in &self.succs[i] {
                q[i] = q[i].max(l + q[j]);
            }
        }
        q
    }

    /// Number of transitive successors of each activity.
    fn total_successors(&self) -> Vec<i64> {
        let n = self.n();
        let words = n.div_ceil(64);
        let order = self.topo().expect("checked acyclic");
        let mut reach = vec![vec![0u64; words]; n];
        for &i in order.iter().rev() {
            let mut row = vec![0u64; words];
            for &(j, _) in &self.succs[i] {
                row[j / 64] |= 1 << (j % 64);
                for w in 0..words {
                    row[w] |= reach[j][w];
                }
            }
            reach[i] = row;
        }
        reach
            .iter()
            .map(|r| r.iter().map(|w| w.count_ones() as i64).sum())
            .collect()
    }
}

fn makespan(p: &Prob, s: &[i64]) -> i64 {
    (0..p.n()).map(|i| s[i] + p.dur[i]).max().unwrap_or(0)
}

// ---------------------------------------------------------------------------------------------
// serial schedule generation

/// Serial schedule generation scheme: repeatedly take an activity whose predecessors are placed
/// (`pick` chooses among the eligible ones, by index into the slice) and start it at the earliest
/// time that respects its predecessors, its release and the resource profiles (Kolisch 1996).
/// Latest starts are not enforced here (a priority rule can end past them); the search ranks a
/// schedule by how far it passes them first, see [`Search::score`].
fn serial_sgs(p: &Prob, pick: &mut dyn FnMut(&[usize]) -> usize) -> Option<Vec<i64>> {
    let n = p.n();
    let h = p.horizon as usize + 2;
    let mut usage: Vec<Vec<i64>> = p.res.iter().map(|_| vec![0i64; h]).collect();
    let mut indeg: Vec<usize> = p.preds.iter().map(|x| x.len()).collect();
    let mut eligible: Vec<usize> = (0..n).filter(|&i| indeg[i] == 0).collect();
    let mut s = vec![0i64; n];
    while !eligible.is_empty() {
        let k = pick(&eligible);
        let i = eligible.swap_remove(k);
        let d = p.dur[i];
        let mut t = p.release[i].max(0);
        for &(q, l) in &p.preds[i] {
            t = t.max(s[q] + l);
        }
        if d > 0 {
            loop {
                if (t + d) as usize >= h {
                    return None;
                }
                let mut last_bad: Option<usize> = None;
                for &(r, dem) in &p.act_res[i] {
                    let cap = p.res[r].cap;
                    let u = &usage[r];
                    for x in (t as usize..(t + d) as usize).rev() {
                        if u[x] + dem > cap {
                            last_bad = Some(last_bad.map_or(x, |b| b.max(x)));
                            break;
                        }
                    }
                }
                match last_bad {
                    Some(x) => t = x as i64 + 1,
                    None => break,
                }
            }
            for &(r, dem) in &p.act_res[i] {
                for u in &mut usage[r][t as usize..(t + d) as usize] {
                    *u += dem;
                }
            }
        }
        s[i] = t;
        for &(j, _) in &p.succs[i] {
            indeg[j] -= 1;
            if indeg[j] == 0 {
                eligible.push(j);
            }
        }
    }
    (eligible.is_empty() && indeg.iter().all(|&x| x == 0)).then_some(s)
}

/// Picks the eligible activity with the smallest key (ties by index).
fn pick_min(key: &[i64]) -> impl FnMut(&[usize]) -> usize + '_ {
    move |el: &[usize]| {
        (0..el.len())
            .min_by_key(|&k| (key[el[k]], el[k]))
            .expect("nonempty")
    }
}

/// Forward-backward improvement (Valls, Ballestin and Quintanilla 2005): right-justify the
/// schedule in order of decreasing finish time (forward scheme on the reversed problem), then
/// left-justify in order of increasing start.
fn justify(p: &Prob, s: &[i64]) -> Option<Vec<i64>> {
    let t = makespan(p, s);
    let rp = p.reversed(t);
    let key: Vec<i64> = (0..p.n()).map(|i| t - (s[i] + p.dur[i])).collect();
    let sr = serial_sgs(&rp, &mut pick_min(&key))?;
    let rj: Vec<i64> = (0..p.n()).map(|i| t - sr[i] - p.dur[i]).collect();
    serial_sgs(p, &mut pick_min(&rj))
}

// ---------------------------------------------------------------------------------------------
// objective

/// A makespan-form column: `value = max(lower, max_k (s_act + off + c))`.
#[derive(Debug, Clone)]
struct MkCol {
    col: usize,
    cost: f64,
    lower: f64,
    terms: Vec<(usize, i64, f64)>,
}

#[derive(Debug, Clone)]
struct Objective {
    /// Coefficient of each activity's start time, and the part of the objective that does not
    /// move (end columns contribute `cost * duration`, plus the model's offset).
    coef: Vec<f64>,
    constant: f64,
    mks: Vec<MkCol>,
    /// The search minimizes the makespan because the objective has terms it cannot follow.
    proxy: bool,
    /// `1` to minimize, `-1` to maximize (a regular maximization has nonpositive costs).
    sense: f64,
    /// A lower bound on the search value when one is known (the makespan bound, for a makespan
    /// search): the search stops when it reaches it.
    lb: Option<f64>,
}

impl Objective {
    fn mk_value(m: &MkCol, s: &[i64]) -> f64 {
        m.terms
            .iter()
            .fold(m.lower, |v, &(a, off, c)| v.max((s[a] + off) as f64 + c))
    }

    /// The user's objective on the schedule (offset included), as the solver reports it.
    fn value(&self, s: &[i64]) -> f64 {
        let mut v = self.constant;
        for (i, &c) in self.coef.iter().enumerate() {
            v += c * s[i] as f64;
        }
        for m in &self.mks {
            v += m.cost * Self::mk_value(m, s);
        }
        v
    }

    /// What the search minimizes.
    fn search(&self, p: &Prob, s: &[i64]) -> f64 {
        if self.proxy {
            makespan(p, s) as f64
        } else {
            self.sense * self.value(s)
        }
    }
}

// ---------------------------------------------------------------------------------------------
// random numbers

/// splitmix64 (Steele, Lea and Flood, OOPSLA 2014); no dependency, deterministic.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

// ---------------------------------------------------------------------------------------------
// search

/// What a run found.
#[derive(Debug, Clone)]
struct Found {
    starts: Vec<i64>,
    search_value: f64,
    passes: usize,
    justified: usize,
    tabu_iters: usize,
    used_tabu: bool,
}

struct Search<'a> {
    p: &'a Prob,
    obj: &'a Objective,
    /// Best schedule so far with its score.
    best: Option<((f64, f64), Vec<i64>)>,
    passes: usize,
    justified: usize,
}

impl Search<'_> {
    /// (how far the schedule passes the latest starts, the search value): smaller is better in
    /// that order.
    fn score(&self, s: &[i64]) -> (f64, f64) {
        let viol: i64 = (0..self.p.n())
            .map(|i| (s[i] - self.p.latest[i]).max(0))
            .sum();
        (viol as f64, self.obj.search(self.p, s))
    }

    fn less(a: (f64, f64), b: (f64, f64)) -> bool {
        a.0 < b.0 - 1e-9 || (a.0 <= b.0 + 1e-9 && a.1 < b.1 - 1e-9)
    }

    fn consider(&mut self, s: Vec<i64>) {
        let sc = self.score(&s);
        if self.best.as_ref().is_none_or(|(b, _)| Self::less(sc, *b)) {
            self.best = Some((sc, s));
        }
    }

    /// Whether the best schedule is feasible and reaches the objective's lower bound.
    fn at_bound(&self) -> bool {
        match (&self.best, self.obj.lb) {
            (Some(((v, f), _)), Some(lb)) => *v <= 1e-9 && *f <= lb + 1e-9,
            _ => false,
        }
    }

    /// Forward-backward improvement until the score stops improving.
    fn improve(&mut self, mut s: Vec<i64>) -> Vec<i64> {
        let mut sc = self.score(&s);
        for _ in 0..4 {
            self.justified += 1;
            match justify(self.p, &s) {
                Some(s2) => {
                    let sc2 = self.score(&s2);
                    if Self::less(sc2, sc) {
                        s = s2;
                        sc = sc2;
                    } else {
                        break;
                    }
                }
                None => break,
            }
        }
        s
    }
}

/// Whether the tabu search applies: every resource has capacity 1 with unit demands, and every
/// activity is on at most one resource (a job shop).
fn is_disjunctive(p: &Prob) -> bool {
    !p.res.is_empty()
        && p.res
            .iter()
            .all(|r| r.cap == 1 && r.users.iter().all(|&(_, d)| d == 1))
        && p.act_res.iter().all(|r| r.len() <= 1)
}

fn run_search(
    p: &Prob,
    obj: &Objective,
    seed: u64,
    budget_s: f64,
    started: Instant,
) -> Option<Found> {
    let mut rng = Rng(seed ^ 0xC9_5C_ED_57);
    let n = p.n();
    let tails = p.tails();
    let succ_count = p.total_successors();
    let tub = p.horizon;
    // latest finish time: the latest start from the end of the longest chain, or the column's own
    let lft: Vec<i64> = (0..n)
        .map(|i| {
            let by_tail = tub - tails[i] + p.dur[i];
            if p.latest[i] >= NONE {
                by_tail
            } else {
                by_tail.min(p.latest[i] + p.dur[i])
            }
        })
        .collect();
    // most total successors first, ties by latest finish time
    let mts: Vec<i64> = (0..n)
        .map(|i| (-succ_count[i]) * (tub + 1) + lft[i])
        .collect();
    let disjunctive = is_disjunctive(p);
    // work caps decide the result; the clock is only a safety stop
    let safety_s = SAFETY_FACTOR * budget_s;
    let sample_cap = if disjunctive {
        ((SAMPLES_PER_S * budget_s) as usize).min(SAMPLE_CAP)
    } else {
        SAMPLE_CAP
    };
    let over = |lim: f64| started.elapsed().as_secs_f64() >= lim;
    let mut st = Search {
        p,
        obj,
        best: None,
        passes: 0,
        justified: 0,
    };
    // the order of the intervals in the model, then the two priority rules
    let by_index: Vec<i64> = (0..n as i64).collect();
    for key in [&by_index, &lft, &mts] {
        st.passes += 1;
        if let Some(s) = serial_sgs(p, &mut pick_min(key)) {
            st.consider(s.clone());
            let s = st.improve(s);
            st.consider(s);
        }
    }
    // regret-based biased random sampling (Drexl 1991; Kolisch 1996): weight = regret + 1
    let mut sample = 0usize;
    while sample < sample_cap && !over(safety_s) && !st.at_bound() {
        let key: &Vec<i64> = if sample.is_multiple_of(2) { &lft } else { &mts };
        let mut pick = |el: &[usize]| -> usize {
            let vmax = el.iter().map(|&i| key[i]).max().expect("nonempty");
            let total: i64 = el.iter().map(|&i| vmax - key[i] + 1).sum();
            let mut x = (rng.next() % total.max(1) as u64) as i64;
            for (k, &i) in el.iter().enumerate() {
                let w = vmax - key[i] + 1;
                if x < w {
                    return k;
                }
                x -= w;
            }
            el.len() - 1
        };
        st.passes += 1;
        if let Some(s) = serial_sgs(p, &mut pick) {
            let s = st.improve(s);
            st.consider(s);
        }
        sample += 1;
    }
    let (_, best_s) = st.best.clone()?;
    let mut tabu_iters = 0;
    if disjunctive && !st.at_bound() {
        let (s, it) = tabu(p, obj, &best_s, &mut rng, budget_s, started);
        tabu_iters = it;
        st.consider(s);
    }
    let ((viol, f), s) = st.best.take()?;
    if viol > 0.0 {
        return None;
    }
    Some(Found {
        starts: s,
        search_value: f,
        passes: st.passes,
        justified: st.justified,
        tabu_iters,
        used_tabu: disjunctive,
    })
}

// ---------------------------------------------------------------------------------------------
// tabu search on the critical path, N5 neighbourhood (Nowicki and Smutnicki 1996)

struct Net<'a> {
    p: &'a Prob,
    /// Machine sequences: the activities of each resource in processing order.
    seq: Vec<Vec<usize>>,
    mpred: Vec<Option<usize>>,
    msucc: Vec<Option<usize>>,
    pos: Vec<usize>,
}

impl<'a> Net<'a> {
    fn new(p: &'a Prob, s: &[i64]) -> Self {
        let n = p.n();
        let mut seq = Vec::new();
        for r in &p.res {
            let mut v: Vec<usize> = r
                .users
                .iter()
                .map(|u| u.0)
                .filter(|&a| p.dur[a] > 0)
                .collect();
            v.sort_by_key(|&a| (s[a], s[a] + p.dur[a], a));
            seq.push(v);
        }
        let mut net = Net {
            p,
            seq,
            mpred: vec![None; n],
            msucc: vec![None; n],
            pos: vec![0; n],
        };
        for r in 0..net.seq.len() {
            net.relink(r);
        }
        net
    }

    fn relink(&mut self, r: usize) {
        let len = self.seq[r].len();
        for k in 0..len {
            let a = self.seq[r][k];
            self.pos[a] = k;
            self.mpred[a] = (k > 0).then(|| self.seq[r][k - 1]);
            self.msucc[a] = (k + 1 < len).then(|| self.seq[r][k + 1]);
        }
    }

    fn res_of(&self, a: usize) -> usize {
        self.p.act_res[a][0].0
    }

    /// Earliest starts of the network (job arcs plus machine arcs); `None` on a cycle or when a
    /// start passes its latest start.
    fn heads(&self) -> Option<Vec<i64>> {
        let p = self.p;
        let n = p.n();
        let mut indeg: Vec<usize> = (0..n)
            .map(|i| p.preds[i].len() + usize::from(self.mpred[i].is_some()))
            .collect();
        let mut order: Vec<usize> = (0..n).filter(|&i| indeg[i] == 0).collect();
        let mut head = vec![0i64; n];
        let mut k = 0;
        while k < order.len() {
            let i = order[k];
            k += 1;
            let mut t = p.release[i].max(0);
            for &(q, l) in &p.preds[i] {
                t = t.max(head[q] + l);
            }
            if let Some(q) = self.mpred[i] {
                t = t.max(head[q] + p.dur[q]);
            }
            if t > p.latest[i] {
                return None;
            }
            head[i] = t;
            for &(j, _) in &p.succs[i] {
                indeg[j] -= 1;
                if indeg[j] == 0 {
                    order.push(j);
                }
            }
            if let Some(j) = self.msucc[i] {
                indeg[j] -= 1;
                if indeg[j] == 0 {
                    order.push(j);
                }
            }
        }
        (order.len() == n).then_some(head)
    }

    /// One critical path as `(activity, reached through a machine arc)`, in time order.
    fn critical_path(&self, head: &[i64]) -> Vec<(usize, bool)> {
        let p = self.p;
        let Some(mut i) = (0..p.n()).max_by_key(|&i| (head[i] + p.dur[i], std::cmp::Reverse(i)))
        else {
            return Vec::new();
        };
        let mut rev: Vec<(usize, bool)> = Vec::new();
        loop {
            let mut via: Option<(usize, bool)> = None;
            if let Some(q) = self.mpred[i]
                && head[q] + p.dur[q] == head[i]
            {
                via = Some((q, true));
            }
            if via.is_none() {
                for &(q, l) in &p.preds[i] {
                    if head[q] + l == head[i] {
                        via = Some((q, false));
                        break;
                    }
                }
            }
            match via {
                Some((q, m)) => {
                    rev.push((i, m));
                    i = q;
                }
                None => {
                    rev.push((i, false));
                    break;
                }
            }
        }
        rev.reverse();
        rev
    }

    /// N5: in each block of consecutive machine-arc activities on the critical path, swap the
    /// first two and the last two (not the first two of the first block, nor the last two of the
    /// last block). Returns the pairs `(u, v)` with `u` immediately before `v` on its machine.
    fn n5(&self, path: &[(usize, bool)]) -> Vec<(usize, usize)> {
        let mut blocks: Vec<(usize, usize)> = Vec::new(); // inclusive index ranges into path
        let mut k = 0;
        while k < path.len() {
            let mut e = k;
            while e + 1 < path.len() && path[e + 1].1 {
                e += 1;
            }
            if e > k {
                blocks.push((k, e));
            }
            k = e + 1;
        }
        let mut out = Vec::new();
        let nb = blocks.len();
        for (b, &(lo, hi)) in blocks.iter().enumerate() {
            let first_pair = (path[lo].0, path[lo + 1].0);
            let last_pair = (path[hi - 1].0, path[hi].0);
            let skip_first = b == 0 && lo == 0;
            let skip_last = b + 1 == nb && hi + 1 == path.len();
            if hi == lo + 1 {
                if !(skip_first && skip_last) {
                    out.push(first_pair);
                }
                continue;
            }
            if !skip_first {
                out.push(first_pair);
            }
            if !skip_last {
                out.push(last_pair);
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    fn swap(&mut self, u: usize, v: usize) {
        let r = self.res_of(u);
        let k = self.pos[u];
        debug_assert_eq!(self.seq[r][k + 1], v);
        self.seq[r].swap(k, k + 1);
        self.relink(r);
    }
}

/// Differences from the published method (the move set is the paper's N5): a random tenure of 8 to
/// 13 instead of a fixed list length, the best tabu move when every move is tabu, and a restart
/// from the best sequence with a few random critical swaps after 3000 iterations without
/// improvement instead of the paper's back-jump tracking.
fn tabu(
    p: &Prob,
    obj: &Objective,
    start: &[i64],
    rng: &mut Rng,
    budget_s: f64,
    started: Instant,
) -> (Vec<i64>, usize) {
    let iter_cap = ((TABU_ITERS_PER_S * budget_s) as usize).min(TABU_ITER_CAP);
    let safety_s = SAFETY_FACTOR * budget_s;
    let mut net = Net::new(p, start);
    let Some(h0) = net.heads() else {
        return (start.to_vec(), 0);
    };
    let mut best_f = obj.search(p, &h0);
    let mut best_s = h0;
    let mut best_seq = net.seq.clone();
    let mut tabu_until: HashMap<(usize, usize), usize> = HashMap::new();
    let mut since = 0usize;
    let mut stale = 0usize;
    let mut it = 0usize;
    while it < iter_cap
        && started.elapsed().as_secs_f64() < safety_s
        && stale < TABU_STALE_CAP
        && obj.lb.is_none_or(|lb| best_f > lb + 1e-9)
    {
        it += 1;
        let Some(head) = net.heads() else { break };
        let path = net.critical_path(&head);
        let moves = net.n5(&path);
        let mut chosen: Option<(f64, usize, usize, Vec<i64>)> = None;
        let mut tabu_move: Option<(f64, usize, usize, Vec<i64>)> = None;
        for &(u, v) in &moves {
            net.swap(u, v);
            let ev = net.heads();
            net.swap(v, u);
            let Some(h) = ev else { continue };
            let f = obj.search(p, &h);
            // the swap makes v precede u: tabu when that order is forbidden, unless it beats the
            // best (aspiration)
            let is_tabu = tabu_until.get(&(v, u)).is_some_and(|&t| t > it);
            if is_tabu && f >= best_f - 1e-9 {
                if tabu_move.as_ref().is_none_or(|c| f < c.0) {
                    tabu_move = Some((f, u, v, h));
                }
                continue;
            }
            if chosen.as_ref().is_none_or(|c| f < c.0) {
                chosen = Some((f, u, v, h));
            }
        }
        // every move tabu: take the best of them; none at all: a local dead end
        let Some((f, u, v, h)) = chosen.or(tabu_move) else {
            break;
        };
        net.swap(u, v);
        tabu_until.insert((u, v), it + 8 + rng.below(6));
        if f < best_f - 1e-9 {
            best_f = f;
            best_s = h;
            best_seq = net.seq.clone();
            since = 0;
            stale = 0;
        } else {
            since += 1;
            stale += 1;
        }
        if since > 3000 {
            // restart from the best sequence with a few random critical swaps
            net.seq = best_seq.clone();
            for r in 0..net.seq.len() {
                net.relink(r);
            }
            tabu_until.clear();
            since = 0;
            if let Some(head) = net.heads() {
                let path = net.critical_path(&head);
                let moves = net.n5(&path);
                for _ in 0..3 {
                    if moves.is_empty() {
                        break;
                    }
                    let (u, v) = moves[rng.below(moves.len())];
                    if net.pos[u] + 1 == net.pos[v] {
                        net.swap(u, v);
                        if net.heads().is_none() {
                            net.swap(v, u);
                        }
                    }
                }
            }
        }
    }
    (best_s, it)
}

// ---------------------------------------------------------------------------------------------
// reading the model

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Role {
    Start(usize),
    End(usize),
}

/// A user row as `(terms, lower, upper)`.
type UserRow = (Vec<(usize, f64)>, f64, f64);

/// What the reader understood of a model.
struct Read {
    prob: Prob,
    obj: Objective,
    /// Columns that the schedule determines besides the interval columns: presence columns
    /// (value 1) and makespan columns.
    presence: Vec<usize>,
    /// User rows as `(terms, lower, upper)`.
    rows: Vec<UserRow>,
    origin: i64,
    resources: usize,
}

/// A lower bound on the makespan (in shifted time): the longest chain from a release, and for each
/// resource its energy `sum d * q / cap` after the earliest release of its users.
fn makespan_lb(p: &Prob) -> i64 {
    let q = p.tails();
    let mut lb = (0..p.n()).map(|i| p.release[i] + q[i]).max().unwrap_or(0);
    for r in &p.res {
        let energy: i64 = r.users.iter().map(|&(a, d)| p.dur[a] * d).sum();
        let first = r
            .users
            .iter()
            .map(|&(a, _)| p.release[a])
            .min()
            .unwrap_or(0);
        lb = lb.max(first + (energy + r.cap - 1) / r.cap);
    }
    lb
}

/// The lower bound of the search value: the makespan bound when the search follows the makespan,
/// or when the objective is one column `mk` of cost 1 that is at least every end time (the end
/// columns it names, and by precedence the ones before them).
fn lower_bound(p: &Prob, o: &Objective, origin: i64) -> Option<f64> {
    let lb = makespan_lb(p) as f64;
    if o.proxy {
        return Some(lb);
    }
    let pure = o.sense == 1.0
        && o.mks.len() == 1
        && o.mks[0].cost == 1.0
        && o.coef.iter().all(|&c| c == 0.0)
        && o.constant == 0.0;
    if !pure {
        return None;
    }
    let m = &o.mks[0];
    let mut covered = vec![false; p.n()];
    for &(a, off, c) in &m.terms {
        // the term reads `mk >= s_a + off + c` with `off` shifted by the origin
        if off - origin == p.dur[a] && c >= 0.0 {
            covered[a] = true;
        }
    }
    let order = p.topo()?;
    for &i in order.iter().rev() {
        if !covered[i] && p.succs[i].iter().any(|&(j, l)| covered[j] && l >= p.dur[i]) {
            covered[i] = true;
        }
    }
    (0..p.n()).all(|i| covered[i]).then_some(lb + origin as f64)
}

fn ceil_i(v: f64) -> i64 {
    (v - 1e-9).ceil() as i64
}

fn floor_i(v: f64) -> i64 {
    (v + 1e-9).floor() as i64
}

fn rows_of(lp: &HighsLp) -> Vec<Vec<(usize, f64)>> {
    let m = lp.num_row_ as usize;
    let a = &lp.a_matrix_;
    let mut rows = vec![Vec::new(); m];
    let (outer, colwise) = if a.format_ == MatrixFormat::kColwise {
        (lp.num_col_ as usize, true)
    } else {
        (m, false)
    };
    for k in 0..outer {
        for e in a.start_[k] as usize..a.start_[k + 1] as usize {
            let (r, c) = if colwise {
                (a.index_[e] as usize, k)
            } else {
                (k, a.index_[e] as usize)
            };
            rows[r].push((c, a.value_[e]));
        }
    }
    rows
}

fn read_model(lp: &HighsLp, cp: &CpModel) -> Result<Read, String> {
    if !cp.all_different.is_empty() || !cp.element.is_empty() || !cp.table.is_empty() {
        return Err("the model has all-different, element or table objects".into());
    }
    let ni = cp.intervals.len();
    if ni == 0 {
        return Err("the model has no intervals".into());
    }
    if ni > ACTIVITY_CAP {
        return Err(format!(
            "{ni} intervals (the heuristic takes up to {ACTIVITY_CAP})"
        ));
    }
    if cp.no_overlap.is_empty() && cp.cumulative.is_empty() {
        return Err("the model has no no-overlap or cumulative resource".into());
    }
    let lb = |j: usize| ceil_i(lp.col_lower_[j]);
    let ub = |j: usize| floor_i(lp.col_upper_[j]);
    let mut dur = vec![0i64; ni];
    let mut roles: HashMap<usize, Role> = HashMap::new();
    let mut presence = Vec::new();
    for (i, it) in cp.intervals.iter().enumerate() {
        match it.size {
            CpTerm::Const(c) => dur[i] = c,
            CpTerm::Col(_) => {
                return Err(format!("interval '{}' has a variable size", it.name));
            }
        }
        if let Some(p) = it.presence {
            if lb(p) < 1 {
                return Err(format!(
                    "interval '{}' has a presence column that is not fixed to 1",
                    it.name
                ));
            }
            presence.push(p);
        }
        for (col, role) in [(it.start, Role::Start(i)), (it.end, Role::End(i))] {
            if roles.insert(col, role).is_some() {
                return Err(format!(
                    "column {col} is the start or end of more than one interval"
                ));
            }
        }
    }
    let origin = (0..ni)
        .map(|i| {
            let it = &cp.intervals[i];
            lb(it.start).max(lb(it.end) - dur[i])
        })
        .min()
        .unwrap_or(0);
    let mut release = vec![0i64; ni];
    let mut latest = vec![NONE; ni];
    for (i, it) in cp.intervals.iter().enumerate() {
        let r = lb(it.start).max(lb(it.end) - dur[i]);
        let l = ub(it.start).min(ub(it.end) - dur[i]);
        if l < r {
            return Err(format!(
                "interval '{}' has no feasible start within its column bounds",
                it.name
            ));
        }
        release[i] = r - origin;
        latest[i] = l - origin;
    }
    // resources
    let mut res: Vec<Resource> = Vec::new();
    for o in &cp.no_overlap {
        let users: Vec<(usize, i64)> = o
            .intervals
            .iter()
            .filter(|&&i| dur[i] > 0)
            .map(|&i| (i, 1))
            .collect();
        if users.len() >= 2 {
            res.push(Resource { cap: 1, users });
        }
    }
    for o in &cp.cumulative {
        let CpTerm::Const(cap) = o.capacity else {
            return Err(format!("cumulative '{}' has a variable capacity", o.name));
        };
        let mut users = Vec::new();
        for (k, &i) in o.intervals.iter().enumerate() {
            let CpTerm::Const(d) = o.demands[k] else {
                return Err(format!("cumulative '{}' has a variable demand", o.name));
            };
            if d > cap && dur[i] > 0 {
                return Err(format!(
                    "cumulative '{}': a demand above the capacity",
                    o.name
                ));
            }
            if d > 0 && dur[i] > 0 {
                users.push((i, d));
            }
        }
        if !users.is_empty() {
            res.push(Resource { cap, users });
        }
    }
    let resources = res.len();
    // rows
    let rows = rows_of(lp);
    let mut edges: Vec<(usize, usize, i64)> = Vec::new();
    let off = |role: Role| -> (usize, i64) {
        match role {
            Role::Start(i) => (i, 0),
            Role::End(i) => (i, dur[i]),
        }
    };
    let mut col_rows: HashMap<usize, Vec<usize>> = HashMap::new();
    for (r, row) in rows.iter().enumerate() {
        for &(c, _) in row {
            col_rows.entry(c).or_default().push(r);
        }
    }
    for (r, row) in rows.iter().enumerate() {
        let (lo, up) = (lp.row_lower_[r], lp.row_upper_[r]);
        let lo_f = lo.is_finite() && lo > -1e20;
        let up_f = up.is_finite() && up < 1e20;
        match row.as_slice() {
            [(c, a)] if roles.contains_key(c) && a.abs() > 1e-12 => {
                // a bound on a start or end column
                let (i, o) = off(roles[c]);
                let (mut lo_x, mut up_x) = (NONE, -NONE);
                let (l2, u2) = if *a > 0.0 {
                    (lo / a, up / a)
                } else {
                    (up / a, lo / a)
                };
                if (if *a > 0.0 { lo_f } else { up_f }) && l2.is_finite() {
                    lo_x = ceil_i(l2);
                }
                if (if *a > 0.0 { up_f } else { lo_f }) && u2.is_finite() {
                    up_x = floor_i(u2);
                }
                if lo_x != NONE {
                    release[i] = release[i].max(lo_x - o - origin);
                }
                if up_x != -NONE {
                    latest[i] = latest[i].min(up_x - o - origin);
                }
            }
            [(c1, a1), (c2, a2)]
                if roles.contains_key(c1)
                    && roles.contains_key(c2)
                    && ((a1 - 1.0).abs() < 1e-12 && (a2 + 1.0).abs() < 1e-12
                        || (a1 + 1.0).abs() < 1e-12 && (a2 - 1.0).abs() < 1e-12) =>
            {
                let (cb, ca) = if row[0].1 > 0.0 {
                    (row[0].0, row[1].0)
                } else {
                    (row[1].0, row[0].0)
                };
                let (ib, ob) = off(roles[&cb]);
                let (ia, oa) = off(roles[&ca]);
                if ib == ia {
                    continue; // checked below with the rows
                }
                // x_b - x_a in [lo, up], x = s + offset
                if lo_f {
                    edges.push((ia, ib, ceil_i(lo) + oa - ob));
                }
                if up_f {
                    edges.push((ib, ia, ob - oa - floor_i(up)));
                }
            }
            _ => {}
        }
    }
    // the objective
    let sense = if lp.sense_ == ObjSense::kMaximize {
        -1.0
    } else {
        1.0
    };
    let mut coef = vec![0.0f64; ni];
    let mut constant = lp.offset_;
    let mut proxy = false;
    let mut mks: Vec<MkCol> = Vec::new();
    for j in 0..lp.num_col_ as usize {
        let c = lp.col_cost_[j];
        if let Some(&role) = roles.get(&j) {
            let (i, o) = off(role);
            coef[i] += c;
            // an end column is s + d: the cost acts on the start, the duration is a constant
            constant += c * o as f64;
            if sense * c < 0.0 {
                proxy = true;
            }
            continue;
        }
        // a makespan-form column: every row it is in reads `x_j - x_end >= c`
        let rs = col_rows.get(&j);
        let mk_terms: Option<Vec<(usize, i64, f64)>> = rs.and_then(|rs| {
            rs.iter()
                .map(|&r| {
                    let row = &rows[r];
                    let lo = lp.row_lower_[r];
                    let ok =
                        row.len() == 2 && lo.is_finite() && lo > -1e20 && lp.row_upper_[r] >= 1e20;
                    if !ok {
                        return None;
                    }
                    let (me, other) = if row[0].0 == j {
                        (row[0], row[1])
                    } else {
                        (row[1], row[0])
                    };
                    if me.0 != j || (me.1 - 1.0).abs() > 1e-12 || (other.1 + 1.0).abs() > 1e-12 {
                        return None;
                    }
                    let role = *roles.get(&other.0)?;
                    let (i, o) = off(role);
                    Some((i, o + origin, lo))
                })
                .collect()
        });
        match mk_terms {
            Some(terms) => {
                if sense * c < 0.0 {
                    proxy = true;
                }
                mks.push(MkCol {
                    col: j,
                    cost: c,
                    lower: lp.col_lower_[j],
                    terms,
                });
            }
            None => {
                if c != 0.0 {
                    proxy = true;
                }
            }
        }
    }
    if !proxy && !mks.iter().any(|m| m.cost != 0.0) && coef.iter().all(|&c| c == 0.0) {
        // no objective to follow: the makespan is the best guide
        proxy = true;
    }
    // the search works on times shifted by `origin`: fold the shift into the constant (the
    // makespan-form terms carry it in their offsets)
    let mut obj = Objective {
        coef,
        constant,
        mks,
        proxy,
        sense,
        lb: None,
    };
    for i in 0..ni {
        obj.constant += obj.coef[i] * origin as f64;
    }
    let prob = Prob::new(dur, release, latest, res, edges)?;
    obj.lb = lower_bound(&prob, &obj, origin);
    Ok(Read {
        prob,
        obj,
        presence,
        rows: rows
            .into_iter()
            .enumerate()
            .map(|(r, row)| (row, lp.row_lower_[r], lp.row_upper_[r]))
            .collect(),
        origin,
        resources,
    })
}

// ---------------------------------------------------------------------------------------------
// the entry point

/// A schedule on the user's columns.
pub struct SchedStart {
    /// The value of each user column the schedule determines, `None` for the others.
    pub values: Vec<Option<f64>>,
    /// The report entry (`start` of the CP report), without the install outcome.
    pub report: Value,
    /// Log lines to print.
    pub log: Vec<String>,
}

/// Why the heuristic did nothing.
pub struct Declined {
    pub report: Value,
    pub log: Vec<String>,
}

fn decline(reason: String, t0: Instant) -> Declined {
    Declined {
        log: vec![format!("cp_sched start: declined, {reason}")],
        report: json!({
            "source": "cp_sched",
            "installed": false,
            "reason": reason,
            "time_s": t0.elapsed().as_secs_f64(),
        }),
    }
}

/// The seconds the heuristic may run: its own option, at most a tenth of the time limit.
pub fn budget(options: &HighsOptions) -> f64 {
    let mut b = options.mip_cp_sched_start_time.max(0.0);
    if options.time_limit.is_finite() && options.time_limit < 1e20 {
        b = b.min(0.1 * options.time_limit.max(0.0));
    }
    b
}

/// Builds a schedule for `cp` on the user's model `lp`. `Err` is a decline with its report.
pub fn build_start(
    lp: &HighsLp,
    cp: &CpModel,
    options: &HighsOptions,
) -> Result<SchedStart, Declined> {
    let t0 = Instant::now();
    let rd = read_model(lp, cp).map_err(|e| decline(e, t0))?;
    let budget_s = budget(options);
    let seed = options.random_seed.max(0) as u64;
    let found = run_search(&rd.prob, &rd.obj, seed, budget_s, t0)
        .ok_or_else(|| decline("no schedule fits the column bounds".into(), t0))?;
    let n = lp.num_col_ as usize;
    let mut values: Vec<Option<f64>> = vec![None; n];
    let s = &found.starts;
    for (i, it) in cp.intervals.iter().enumerate() {
        let st = (s[i] + rd.origin) as f64;
        values[it.start] = Some(st);
        values[it.end] = Some(st + rd.prob.dur[i] as f64);
    }
    for &p in &rd.presence {
        values[p] = Some(1.0);
    }
    // the makespan-form columns take their smallest feasible value
    let shifted: Vec<i64> = s.to_vec();
    for m in &rd.obj.mks {
        let v = Objective::mk_value(m, &shifted);
        values[m.col] = Some(
            if lp
                .integrality_
                .get(m.col)
                .is_some_and(|t| *t == HighsVarType::kInteger)
            {
                v.ceil()
            } else {
                v
            },
        );
    }
    // check on the user's objects and rows
    let names = &lp.col_names_;
    let x: Vec<f64> = (0..n)
        .map(|j| values[j].unwrap_or_else(|| 0.0f64.clamp(lp.col_lower_[j], lp.col_upper_[j])))
        .collect();
    let viol = cp.check(&x, names, CpTol::default());
    if let Some(v) = viol.first() {
        return Err(decline(
            format!(
                "the schedule violates {} '{}' ({})",
                v.kind, v.name, v.detail
            ),
            t0,
        ));
    }
    for j in 0..n {
        if let Some(v) = values[j]
            && (v < lp.col_lower_[j] - 1e-6 || v > lp.col_upper_[j] + 1e-6)
        {
            return Err(decline(
                format!(
                    "the schedule puts column {} at {v}, outside its bounds",
                    names.get(j).map_or("?", |s| s.as_str())
                ),
                t0,
            ));
        }
    }
    for (r, (row, lo, up)) in rd.rows.iter().enumerate() {
        if row.iter().any(|&(c, _)| values[c].is_none()) {
            continue;
        }
        let act: f64 = row.iter().map(|&(c, a)| a * x[c]).sum();
        if act < lo - 1e-6 || act > up + 1e-6 {
            return Err(decline(
                format!(
                    "the schedule violates row {}",
                    lp.row_names_
                        .get(r)
                        .map_or_else(|| r.to_string(), |s| s.clone())
                ),
                t0,
            ));
        }
    }
    let full = values.iter().all(|v| v.is_some());
    let objective = rd.obj.value(&shifted);
    let time_s = t0.elapsed().as_secs_f64();
    let mut log = Vec::new();
    if rd.obj.proxy {
        log.push(
            "cp_sched start: the objective has terms the heuristic does not follow (or none); \
             the makespan guides the search"
                .to_string(),
        );
    }
    log.push(format!(
        "cp_sched start: {} activities, {} resources, objective {:.6} in {:.3}s ({} passes, {} \
         justifications{})",
        rd.prob.n(),
        rd.resources,
        objective,
        time_s,
        found.passes,
        found.justified,
        if found.used_tabu {
            format!(", {} tabu iterations", found.tabu_iters)
        } else {
            String::new()
        },
    ));
    let report = json!({
        "source": "cp_sched",
        // the proxy search value is not the user's objective: report none then
        "objective": if rd.obj.proxy { Value::Null } else { json!(objective) },
        "makespan": makespan(&rd.prob, s) + rd.origin,
        "search_value": found.search_value,
        "proxy_objective": rd.obj.proxy,
        "activities": rd.prob.n(),
        "resources": rd.resources,
        "passes": found.passes,
        "justifications": found.justified,
        "tabu_iterations": found.tabu_iters,
        "complete": full,
        "time_s": time_s,
    });
    Ok(SchedStart {
        values,
        report,
        log,
    })
}

/// Models shared with the tests of `cp_solve.rs`.
#[cfg(test)]
pub(crate) mod fixtures {
    use super::*;
    use rusolve_io::{Cumulative, Interval, NoOverlap};

    /// ft06 (Fisher and Thompson 1963), optimum 55: `(machine, duration)` per operation.
    pub const FT06: [[(usize, i64); 6]; 6] = [
        [(2, 1), (0, 3), (1, 6), (3, 7), (5, 3), (4, 6)],
        [(1, 8), (2, 5), (4, 10), (5, 10), (0, 10), (3, 4)],
        [(2, 5), (3, 4), (5, 8), (0, 9), (1, 1), (4, 7)],
        [(1, 5), (0, 5), (2, 5), (3, 3), (4, 8), (5, 9)],
        [(2, 9), (1, 3), (4, 5), (5, 4), (0, 3), (3, 1)],
        [(1, 3), (3, 3), (5, 9), (0, 10), (4, 4), (2, 1)],
    ];

    pub fn lp_of(text: &str) -> HighsLp {
        let dir = std::env::temp_dir().join(format!("rusolve-cp-sched-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let path = dir.join(format!("m{n}.lp"));
        std::fs::write(&path, text).unwrap();
        crate::mip_highs::read_mip_full(path.to_str().unwrap())
            .unwrap()
            .0
    }

    /// A job shop as a model and its `CpModel`: jobs of `(machine, duration)` operations,
    /// minimize the makespan `mk`.
    pub fn job_shop<const N: usize, const M: usize>(
        jobs: &[[(usize, i64); M]; N],
    ) -> (HighsLp, CpModel) {
        let horizon: i64 = jobs.iter().flatten().map(|o| o.1).sum();
        let mut t = String::from("Minimize\n obj: mk\nSubject To\n");
        for j in 0..N {
            t += &format!(" m{j}: mk - e{j}_{} >= 0\n", M - 1);
            for k in 0..M - 1 {
                t += &format!(" p{j}_{k}: s{j}_{} - e{j}_{k} >= 0\n", k + 1);
            }
        }
        t += "Bounds\n";
        let mut g = String::from("General\n mk\n");
        for j in 0..N {
            for k in 0..M {
                t += &format!(" 0 <= s{j}_{k} <= {horizon}\n 0 <= e{j}_{k} <= {horizon}\n");
                g += &format!(" s{j}_{k} e{j}_{k}\n");
            }
        }
        t += &format!(" 0 <= mk <= {horizon}\n{g}End\n");
        let lp = lp_of(&t);
        let col = |n: &str| lp.col_names_.iter().position(|x| x == n).unwrap();
        let mut cp = CpModel::default();
        let mut mach: Vec<Vec<usize>> = vec![Vec::new(); M];
        for (j, job) in jobs.iter().enumerate() {
            for (k, &(m, d)) in job.iter().enumerate() {
                mach[m].push(cp.intervals.len());
                cp.intervals.push(Interval {
                    name: format!("o{j}_{k}"),
                    start: col(&format!("s{j}_{k}")),
                    size: CpTerm::Const(d),
                    end: col(&format!("e{j}_{k}")),
                    presence: None,
                });
            }
        }
        for (m, v) in mach.into_iter().enumerate() {
            cp.no_overlap.push(NoOverlap {
                name: format!("mach{m}"),
                intervals: v,
            });
        }
        (lp, cp)
    }

    /// Six tasks on one resource of capacity 3, precedences 0->2, 1->3, 2->4, 3->5, minimize the
    /// makespan; the energy bound is 10.
    pub fn rcpsp_small() -> (HighsLp, CpModel) {
        // 6 tasks on one resource of capacity 3; precedences 0->2, 1->3, 2->4, 3->5
        let d = [3i64, 2, 4, 3, 2, 2];
        let q = [2i64, 1, 2, 2, 1, 3];
        let mut t = String::from("Minimize\n obj: mk\nSubject To\n");
        for i in 0..6 {
            t += &format!(" m{i}: mk - e{i} >= 0\n");
        }
        for (a, b) in [(0, 2), (1, 3), (2, 4), (3, 5)] {
            t += &format!(" p{a}_{b}: s{b} - e{a} >= 0\n");
        }
        t += "Bounds\n";
        let mut g = String::from("General\n mk\n");
        for i in 0..6 {
            t += &format!(" 0 <= s{i} <= 30\n 0 <= e{i} <= 30\n");
            g += &format!(" s{i} e{i}\n");
        }
        t += &format!(" 0 <= mk <= 30\n{g}End\n");
        let lp = lp_of(&t);
        let col = |n: &str| lp.col_names_.iter().position(|x| x == n).unwrap();
        let mut cp = CpModel::default();
        for (i, &di) in d.iter().enumerate() {
            cp.intervals.push(Interval {
                name: format!("a{i}"),
                start: col(&format!("s{i}")),
                size: CpTerm::Const(di),
                end: col(&format!("e{i}")),
                presence: None,
            });
        }
        cp.cumulative.push(Cumulative {
            name: "r".into(),
            intervals: (0..6).collect(),
            demands: q.iter().map(|&v| CpTerm::Const(v)).collect(),
            capacity: CpTerm::Const(3),
        });
        (lp, cp)
    }
}

#[cfg(test)]
mod tests {
    use super::fixtures::*;
    use super::*;

    fn options() -> HighsOptions {
        HighsOptions {
            output_flag: false,
            threads: 1,
            mip_cp_sched_start_time: 1.0,
            ..HighsOptions::default()
        }
    }

    #[test]
    fn ft06_is_within_a_few_percent_of_the_optimum() {
        let (lp, cp) = job_shop(&FT06);
        let st = build_start(&lp, &cp, &options()).unwrap_or_else(|d| panic!("{}", d.report));
        let obj = st.report["objective"].as_f64().unwrap();
        // ft06 optimum 55 (Fisher and Thompson 1963; JSPLIB)
        assert!(obj >= 55.0, "{obj} below the optimum");
        assert!(obj <= 55.0 * 1.05, "{obj} is more than 5% above 55");
        assert_eq!(st.report["complete"], true);
        assert_eq!(st.report["proxy_objective"], false);
    }

    #[test]
    fn deterministic_for_a_seed() {
        let (lp, cp) = job_shop(&FT06);
        let mut o = options();
        o.random_seed = 7;
        // the work units, not the clock, decide the run
        o.mip_cp_sched_start_time = 1.0;
        let a = build_start(&lp, &cp, &o).ok().unwrap();
        let b = build_start(&lp, &cp, &o).ok().unwrap();
        assert_eq!(a.values, b.values);
    }

    #[test]
    fn rcpsp_small_is_feasible_and_tight() {
        let (lp, cp) = rcpsp_small();
        let st = build_start(&lp, &cp, &options()).unwrap_or_else(|d| panic!("{}", d.report));
        let obj = st.report["objective"].as_f64().unwrap();
        // energy bound: sum d*q / 3 = (6+2+8+6+2+6)/3 = 10; chain bound 3+4+2 = 9 and 2+3+2 = 7
        assert!((10.0..=13.0).contains(&obj), "objective {obj}");
    }

    #[test]
    fn declines_on_a_variable_size_interval() {
        let (lp, mut cp) = job_shop(&[[(0, 2), (1, 3)], [(1, 2), (0, 2)]]);
        let sz = lp.col_names_.iter().position(|n| n == "mk").unwrap();
        cp.intervals[0].size = CpTerm::Col(sz);
        let e = build_start(&lp, &cp, &options()).err().expect("declined");
        assert!(
            e.report["reason"]
                .as_str()
                .unwrap()
                .contains("variable size"),
            "{}",
            e.report
        );
        assert_eq!(e.report["installed"], false);
    }

    #[test]
    fn budget_is_a_fraction_of_the_time_limit() {
        let mut o = options();
        o.mip_cp_sched_start_time = 5.0;
        o.time_limit = 20.0;
        assert!((budget(&o) - 2.0).abs() < 1e-12);
        o.time_limit = 1e30;
        assert!((budget(&o) - 5.0).abs() < 1e-12);
    }
}
