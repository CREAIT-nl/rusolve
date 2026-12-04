//! `mip_cover_ls_lagr` (default off): the Lagrangian heuristic of Caprara, Fischetti and Toth,
//! "A heuristic method for the set covering problem", Operations Research 47(5) (1999) 730-743
//! (CFT). Beasley's Lagrangian heuristic ("A Lagrangian heuristic for set-covering problems",
//! Naval Research Logistics 37(1) (1990) 151-164) is its precursor; the removal of redundant
//! columns, most expensive first, follows it (`greedy::reduce`).
//!
//! The pieces, and where this file follows the paper and where it extends or adapts it:
//!
//! - **Lagrangian relaxation.** Relax every row with a multiplier `u_i`; the Lagrangian cost of
//!   a column is `c_j(u) = c_j - sum_i u_i`, the bound `L(u) = sum_i rhs_i u_i + sum_j
//!   min(0, c_j(u))`. Cover rows (`sum >= b`) take `u_i >= 0` and `rhs = b` (CFT's case, with
//!   `b > 1` as our multicover extension). A partition row (`sum = 1`) takes a free-sign
//!   multiplier, a packing row (`sum <= 1`) one with `u_i <= 0`; both have `rhs = 1`. For every
//!   sign the bound is valid, so `L(u)` is an internal lower bound (unit-tested against
//!   enumeration). It is never given to the solver as a bound.
//! - **Initial multipliers** (CFT): `u_i = min_j c_j / |I_j|` over the columns of the row, `I_j`
//!   the rows of the column; zero for packing rows.
//! - **Core problem and pricing** (CFT): the subgradient runs on a core made of the columns with
//!   `c_j(u) < 0.1` (at most `5 m`, the cheapest), the five cheapest columns by `c_j(u)` of each
//!   row (a multicover row takes `max(5, 2b)`, our extension) and the columns of the incumbent.
//!   Every `PRICE_EVERY` iterations all columns are priced: the full bound `L(u)` is evaluated,
//!   the best multipliers by the full bound are kept, and the core is rebuilt. CFT adapt the
//!   pricing period to the gap between the core and the full bound; our rule: the period
//!   doubles up to `PRICE_MAX` when the two agree to 0.1 % and resets when they differ by more
//!   than 1 %.
//! - **Subgradient and step control** (CFT): `u_i <- u_i + lambda s_i`, `s_i = rhs_i - sum_j a_ij
//!   x_j(u)`, `lambda = f (UB - L(u)) / |s|^2`, `f` starting at 0.1; every `STEP_WINDOW` = 20
//!   iterations `f` is halved when the spread of the core bound over the window exceeds 1 %
//!   and multiplied by 1.5 (at most 2) when it is below 0.1 %. A component at its sign bound
//!   with a subgradient pointing out is zeroed. CFT stop the subgradient phase when the bound
//!   stops progressing; here it stops at a fixed iteration cap (`MAX_ITER0` on the full
//!   problem, `MAX_ITER` on a residual one), when `f` falls below `1e-5`, when the Lagrangian
//!   solution satisfies every row exactly, or when the bound proves the incumbent optimal
//!   (costs integral: `ceil(LB) >= UB`). CFT's separate heuristic phase (a subgradient run with
//!   the heuristic at every iteration) is folded in: the heuristic runs at every pricing and at
//!   the best multipliers at the end. With `mip_cover_ls_stall` (ours, not CFT's) a phase also
//!   stops after `STALL_PRICINGS` pricings in a row at which the full bound rose by less than
//!   `STALL_REL` of itself, and the refinement after `STALL_ROUNDS` rounds in a row without an
//!   improvement of the incumbent.
//! - **Heuristic** (CFT's greedy): from the empty residual solution, repeatedly add the column
//!   of smallest score `sigma_j = gamma_j / mu_j` when `gamma_j > 0` and `gamma_j mu_j`
//!   otherwise, where `mu_j` counts the rows of `j` still short and `gamma_j = c_j - sum u_i`
//!   over those rows. Our extension to the other rows: a column that would push a row above
//!   its upper bound is never added, and the multiplier of an open packing row stays in
//!   `gamma_j` (a full one blocks the column). As rows fill, `gamma_j` only rises (a cover
//!   row's `u_i >= 0` leaves the sum; a partition row that fills blocks its columns) and
//!   `mu_j` only falls, so `sigma_j` only rises and a lazy heap is exact. When the core cannot
//!   finish the cover, the greedy of `greedy.rs` (Chvatal 1979, true costs, all columns)
//!   finishes it (our addition). Then redundant columns are removed (`greedy::reduce`) and the
//!   point is offered.
//! - **Column fixing** (CFT's three phases): after a subgradient phase, the first
//!   `max(1, m / 200)` columns the greedy picks at the best multipliers are fixed at one, the
//!   rows they satisfy leave the problem, and the subgradient and heuristic run again on the
//!   residual problem (warm start: step factor 0.05, `MAX_ITER` iterations), until no row is
//!   left.
//! - **Refinement** (CFT): with `u*` the best multipliers of the full problem and `S*` the best
//!   solution, each free column of `S*` gets `delta_j = max(c_j(u*), 0) + sum_{i in I_j} u*_i
//!   (s_i - b_i) / s_i`, `s_i` the columns of `S*` on row `i` and `b_i` its demand (CFT have
//!   `b_i = 1`). The columns of smallest `delta_j` are fixed until they satisfy a share `pi` of
//!   the demand rows, and the three phases run on the residual problem. `pi` starts at 0.3, goes
//!   back to 0.3 after an improvement and is multiplied by 1.1 otherwise; the loop ends when
//!   `pi` exceeds one, after `MAX_ROUNDS` rounds (our cap) or when the work is spent.
//! - **Models with partition rows.** They are not skipped: the multipliers are free-sign and
//!   the greedy respects the rows as `greedy.rs` does. A partition model on which no greedy
//!   completion exists simply yields no point here; repairing feasibility is the job of the
//!   weighting local search.
//!
//! No root LP exists when the heuristic runs, so the lane computes its own multipliers.
//!
//! Not checked against the text: the paper itself (and a technical report version) could not be
//! obtained when the stall rule was added; no open copy was found and the publisher's is
//! paywalled. The step rule, the pricing and the stop rule above follow the published abstract
//! and the descriptions of other papers, so the exact subgradient termination test of CFT, the
//! initial step factor, the pricing period rule and the core size stay to be compared with the
//! text. Nothing here was changed on that account.

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

use super::detect::Cover;
use super::gate::Kind;
use super::{Run, Sink, State, greedy};

/// Columns kept in the core per row (CFT).
const CORE_PER_ROW: usize = 5;
/// Columns with a Lagrangian cost below this enter the core (CFT), at most `CORE_SMALL_PER_ROW`
/// per demand row.
const CORE_SMALL: f64 = 0.1;
const CORE_SMALL_PER_ROW: usize = 5;
/// Subgradient iterations between two pricings at first (CFT), and the longest period.
const PRICE_EVERY: usize = 10;
const PRICE_MAX: usize = 80;
/// Iterations per step-size control window (CFT) and the initial step factor `f`.
const STEP_WINDOW: usize = 20;
const STEP_F0: f64 = 0.1;
/// Iteration caps of the first subgradient phase and of one on a residual problem.
const MAX_ITER0: usize = 300;
const MAX_ITER: usize = 150;
/// Step factor on a residual problem (warm start).
const STEP_F_REFINE: f64 = 0.05;
/// Column fixing (CFT): `max(1, demand rows / FIX_PER)` greedy columns per step.
const FIX_PER: usize = 200;
/// Refinement (CFT): the share of rows the fixed columns satisfy starts at `PI_MIN` and grows
/// by `PI_ALPHA` after a round without improvement.
const PI_MIN: f64 = 0.3;
const PI_ALPHA: f64 = 1.1;
/// Refinement rounds at most (ours).
const MAX_ROUNDS: usize = 40;
/// With `Run::stall` (`mip_cover_ls_stall`, ours): a subgradient phase stops after
/// `STALL_PRICINGS` consecutive pricings at which the full bound rose by less than
/// `STALL_REL` of itself, and the refinement stops after `STALL_ROUNDS` rounds in a row that
/// did not improve the incumbent.
const STALL_PRICINGS: usize = 3;
const STALL_REL: f64 = 1e-3;
const STALL_ROUNDS: usize = 3;

/// What a run learned, for the tests.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Info {
    /// The best Lagrangian bound of the full problem (`-inf` when none was computed).
    pub lb: f64,
    /// Rounds run (the first one included).
    pub rounds: usize,
    /// Column-fixing steps of the three phases.
    pub fixings: usize,
}

/// The (residual) problem of one subgradient phase: the columns fixed at one, the rows still
/// to satisfy.
struct Phase {
    /// The columns fixed at one (the domain's and the fixing's) chosen.
    base: State,
    /// Residual right-hand side of each active row, 0 for the others.
    rhs: Vec<f64>,
    active: Vec<bool>,
    /// The active rows.
    rows: Vec<usize>,
    /// Active cover and partition rows.
    demand: usize,
    /// Multiplier sign: `1` (`u >= 0`, cover), `0` (free, partition), `-1` (`u <= 0`, packing).
    sign: Vec<i8>,
    /// The column may still be chosen.
    cand: Vec<bool>,
    /// Costs are all integers: the bound can be rounded up.
    int_costs: bool,
}

impl Phase {
    /// The residual problem after fixing the columns chosen in `base`; `None` when it has no
    /// completion (a row over-covered, or an active row with too few candidate columns).
    fn new(r: &mut Run, base: State) -> Option<Phase> {
        let cv = r.cv;
        r.spend((cv.n + cv.m + cv.nnz()) as u64);
        let mut rhs = vec![0.0; cv.m];
        let mut active = vec![false; cv.m];
        let mut sign = vec![0i8; cv.m];
        let mut cand: Vec<bool> = (0..cv.n)
            .map(|j| cv.fixed[j].is_none() && !base.x[j])
            .collect();
        let mut rows = vec![];
        let mut demand = 0;
        for i in 0..cv.m {
            let c = base.cov[i];
            if c > cv.up[i] {
                return None;
            }
            sign[i] = match cv.kind[i] {
                Kind::Cover(_) => 1,
                Kind::Partition => 0,
                _ => -1,
            };
            let res = match cv.kind[i] {
                Kind::Cover(b) => i64::from(b) - i64::from(c),
                _ => 1 - i64::from(c),
            };
            if res > 0 {
                active[i] = true;
                rhs[i] = res as f64;
                rows.push(i);
                if sign[i] >= 0 {
                    demand += 1;
                }
            }
            if c >= cv.up[i] {
                for &j in cv.row(i) {
                    cand[j] = false;
                }
            }
        }
        for &i in &rows {
            if sign[i] >= 0 {
                let have = cv.row(i).iter().filter(|&&j| cand[j]).count();
                if (have as f64) < rhs[i] {
                    return None;
                }
            }
        }
        let int_costs = cv.cost.iter().all(|c| c.fract() == 0.0);
        Some(Phase {
            base,
            rhs,
            active,
            rows,
            demand,
            sign,
            cand,
            int_costs,
        })
    }

    fn clamp(&self, i: usize, u: f64) -> f64 {
        match self.sign[i] {
            1 => u.max(0.0),
            -1 => u.min(0.0),
            _ => u,
        }
    }

    /// `u` on the active rows (clamped to their signs), zero elsewhere.
    fn restrict(&self, r: &mut Run, u: &[f64]) -> Vec<f64> {
        r.spend(u.len() as u64);
        (0..u.len())
            .map(|i| {
                if self.active[i] {
                    self.clamp(i, u[i])
                } else {
                    0.0
                }
            })
            .collect()
    }
}

/// CFT's start: `u_i = min_j c_j / |I_j|` over the candidate columns of each active row (`I_j`
/// the active rows of the column); packing rows start at zero.
fn initial_u(r: &mut Run, ph: &Phase) -> Vec<f64> {
    let cv = r.cv;
    let mut u = vec![0.0; cv.m];
    let mut share = vec![0.0; cv.n];
    r.spend((cv.n + cv.m) as u64);
    for j in (0..cv.n).filter(|&j| ph.cand[j]) {
        let k = cv.col(j).iter().filter(|&&i| ph.active[i]).count();
        share[j] = if k > 0 {
            cv.cost[j] / k as f64
        } else {
            f64::INFINITY
        };
        r.spend(cv.col(j).len() as u64 + 1);
    }
    for &i in &ph.rows {
        if ph.sign[i] < 0 {
            continue;
        }
        let m = cv
            .row(i)
            .iter()
            .filter(|&&j| ph.cand[j])
            .map(|&j| share[j])
            .fold(f64::INFINITY, f64::min);
        r.spend(cv.row(i).len() as u64 + 1);
        u[i] = if m.is_finite() { m } else { 0.0 };
    }
    u
}

/// A heap entry: score, then column index.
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

/// CFT's score of column `j` at `st` and multipliers `u`: `None` when `j` would push a row
/// above its upper bound or has no row still short.
fn sigma(r: &mut Run, st: &State, u: &[f64], j: usize) -> Option<f64> {
    let cv = r.cv;
    let rows = cv.col(j);
    r.spend(rows.len() as u64 + 1);
    let mut gamma = cv.cost[j];
    let mut mu = 0u32;
    for &i in rows {
        let c = st.cov[i];
        if c >= cv.up[i] {
            return None;
        }
        if c < cv.lo[i] {
            mu += 1;
            gamma -= u[i];
        } else if cv.kind[i] == Kind::Packing {
            gamma -= u[i];
        }
    }
    if mu == 0 {
        return None;
    }
    Some(if gamma > 0.0 {
        gamma / f64::from(mu)
    } else {
        gamma * f64::from(mu)
    })
}

/// CFT's greedy over the columns `cols` from `st`: adds the column of smallest `sigma` until
/// no row is short, no column is left or the work runs out. Returns the columns added, in
/// order.
fn pick(r: &mut Run, st: &mut State, cols: &[usize], u: &[f64]) -> Vec<usize> {
    let mut heap = BinaryHeap::new();
    for &j in cols {
        if st.x[j] {
            continue;
        }
        if let Some(s) = sigma(r, st, u, j) {
            heap.push(Reverse(Key(s, j)));
        }
    }
    let mut picked = vec![];
    while st.viol > 0 {
        if r.exhausted() {
            break;
        }
        let Some(Reverse(Key(score, j))) = heap.pop() else {
            break;
        };
        r.spend(1 + (heap.len() as u64).max(1).ilog2() as u64);
        if st.x[j] {
            continue;
        }
        let Some(now) = sigma(r, st, u, j) else {
            continue;
        };
        if now.total_cmp(&score) == Ordering::Greater {
            heap.push(Reverse(Key(now, j)));
            continue;
        }
        r.flip(st, j);
        picked.push(j);
    }
    picked
}

/// The state recounted from scratch agrees with the incremental one (debug builds).
fn debug_check(r: &Run, st: &State) {
    if cfg!(debug_assertions) {
        let full = State::from_x(r.cv, st.x.clone());
        debug_assert_eq!(full.cov, st.cov, "row counts drifted");
        debug_assert_eq!(full.viol, st.viol, "violation drifted");
        debug_assert!((full.obj - st.obj).abs() <= 1e-9 * full.obj.abs().max(1.0));
        debug_assert!(
            (0..r.cv.n).all(|j| r.cv.fixed[j].is_none_or(|v| v == st.x[j])),
            "a fixed column moved"
        );
    }
}

/// Reduces a feasible state and offers it.
fn finish(r: &mut Run, sink: &mut Sink, mut st: State) {
    greedy::reduce(r, &mut st);
    debug_assert!(st.feasible());
    debug_check(r, &st);
    r.offer(&st, sink);
}

/// The heuristic at the multipliers `u`: CFT's greedy over the core from the residual problem's
/// fixed columns, Chvatal's greedy over every column when the core cannot finish, redundancy
/// removal, offer. Returns the columns the core greedy picked, in order.
fn heur(r: &mut Run, sink: &mut Sink, ph: &Phase, core: &[usize], u: &[f64]) -> Vec<usize> {
    let cv = r.cv;
    r.spend((cv.n + cv.m) as u64);
    let mut st = ph.base.clone();
    let picked = pick(r, &mut st, core, u);
    let done = if st.viol > 0 {
        greedy::construct(r, st)
    } else {
        Some(st)
    };
    if let Some(st) = done {
        finish(r, sink, st);
    }
    picked
}

/// Prices every candidate column at `u`: fills `cj` (`+inf` for the others), returns the full
/// bound `L(u)` of the residual problem and the core (the columns with `c_j(u) < 0.1`, at
/// most `5 m`; the cheapest columns per row; the incumbent's).
fn price(r: &mut Run, ph: &Phase, u: &[f64], cj: &mut [f64]) -> (f64, Vec<usize>) {
    let cv = r.cv;
    let mut lb: f64 = ph.rows.iter().map(|&i| ph.rhs[i] * u[i]).sum();
    r.spend(ph.rows.len() as u64 + 3 * cv.n as u64);
    for j in 0..cv.n {
        if !ph.cand[j] {
            cj[j] = f64::INFINITY;
            continue;
        }
        let rows = cv.col(j);
        let c = cv.cost[j] - rows.iter().map(|&i| u[i]).sum::<f64>();
        cj[j] = c;
        if c < 0.0 {
            lb += c;
        }
        r.spend(rows.len() as u64 + 1);
    }
    let by = |a: &(f64, usize), b: &(f64, usize)| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1));
    let mut mark = vec![false; cv.n];
    let mut buf: Vec<(f64, usize)> = (0..cv.n)
        .filter(|&j| cj[j] < CORE_SMALL)
        .map(|j| (cj[j], j))
        .collect();
    let cap = CORE_SMALL_PER_ROW * ph.demand;
    if buf.len() > cap {
        if cap == 0 {
            buf.clear();
        } else {
            buf.select_nth_unstable_by(cap - 1, by);
            buf.truncate(cap);
        }
    }
    for &(_, j) in &buf {
        mark[j] = true;
    }
    for &i in &ph.rows {
        if ph.sign[i] < 0 {
            continue;
        }
        let k = CORE_PER_ROW.max(2 * ph.rhs[i] as usize);
        buf.clear();
        buf.extend(
            cv.row(i)
                .iter()
                .filter(|&&j| ph.cand[j])
                .map(|&j| (cj[j], j)),
        );
        r.spend(buf.len() as u64 + 1);
        if buf.len() > k {
            buf.select_nth_unstable_by(k - 1, by);
            buf.truncate(k);
        }
        for &(_, j) in &buf {
            mark[j] = true;
        }
    }
    if let Some(best) = &r.best {
        for j in (0..cv.n).filter(|&j| best.x[j] && ph.cand[j]) {
            mark[j] = true;
        }
    }
    let core: Vec<usize> = (0..cv.n).filter(|&j| mark[j]).collect();
    (lb, core)
}

/// The bound of the incumbent is met: `ceil(LB) >= UB` for integral costs, else equal to the
/// relative tolerance.
fn closed(int_costs: bool, lb_total: f64, ub: f64) -> bool {
    if !ub.is_finite() {
        return false;
    }
    if int_costs {
        (lb_total - 1e-6).ceil() >= ub - 1e-9
    } else {
        ub - lb_total <= 1e-9 * ub.abs().max(1.0)
    }
}

/// What a subgradient phase returns: the best multipliers by the full bound, that bound (of the
/// residual problem), and the columns the greedy picked at those multipliers.
struct Phased {
    u: Vec<f64>,
    lb: f64,
    picked: Vec<usize>,
}

/// Subgradient optimisation with the heuristic along the way.
fn optimise(
    r: &mut Run,
    sink: &mut Sink,
    ph: &Phase,
    u0: Vec<f64>,
    max_iter: usize,
    f0: f64,
) -> Phased {
    let cv = r.cv;
    let obj0 = ph.base.obj;
    let mut u = u0;
    let mut cj = vec![f64::INFINITY; cv.n];
    r.spend(cv.n as u64);
    let (mut best_l, mut core) = price(r, ph, &u, &mut cj);
    let mut best_u = u.clone();
    let mut picked = heur(r, sink, ph, &core, &u);
    let mut f = f0;
    let mut window: Vec<f64> = Vec::with_capacity(STEP_WINDOW);
    let mut period = PRICE_EVERY;
    let mut since = 0usize;
    let mut slow = 0usize;
    let mut g = vec![0u32; cv.m];
    let mut s: Vec<f64> = Vec::with_capacity(ph.rows.len());
    let mut sel: Vec<usize> = vec![];
    r.spend(cv.m as u64);
    for _ in 0..max_iter {
        if r.exhausted() || closed(ph.int_costs, best_l + obj0, r.best_obj()) {
            break;
        }
        // the Lagrangian solution on the core
        let mut l: f64 = ph.rows.iter().map(|&i| ph.rhs[i] * u[i]).sum();
        sel.clear();
        for &j in &core {
            let rows = cv.col(j);
            let c = cv.cost[j] - rows.iter().map(|&i| u[i]).sum::<f64>();
            cj[j] = c;
            r.spend(rows.len() as u64 + 1);
            if c < 0.0 {
                l += c;
                sel.push(j);
            }
        }
        window.push(l);
        for &j in &sel {
            for &i in cv.col(j) {
                g[i] += 1;
            }
            r.spend(2 * cv.col(j).len() as u64 + 1);
        }
        s.clear();
        let mut norm2 = 0.0;
        for &i in &ph.rows {
            let mut si = ph.rhs[i] - f64::from(g[i]);
            match ph.sign[i] {
                1 if u[i] <= 0.0 && si < 0.0 => si = 0.0,
                -1 if u[i] >= 0.0 && si > 0.0 => si = 0.0,
                _ => {}
            }
            norm2 += si * si;
            s.push(si);
        }
        r.spend(3 * ph.rows.len() as u64 + 1);
        for &j in &sel {
            for &i in cv.col(j) {
                g[i] = 0;
            }
        }
        if norm2 == 0.0 {
            // the Lagrangian solution meets every row with no direction left to move in
            picked = heur(r, sink, ph, &core, &u);
            break;
        }
        let ub_inc = r.best_obj() - obj0;
        let ub = if ub_inc.is_finite() {
            ub_inc
        } else {
            best_l + 0.1 * best_l.abs() + 1.0
        };
        let gap = (ub - l).max(1e-3 * ub.abs().max(1.0));
        let lambda = f * gap / norm2;
        for (k, &i) in ph.rows.iter().enumerate() {
            u[i] = ph.clamp(i, u[i] + lambda * s[k]);
        }
        if window.len() == STEP_WINDOW {
            let hi = window.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let lo = window.iter().copied().fold(f64::INFINITY, f64::min);
            let rel = (hi - lo) / hi.abs().max(1e-9);
            if rel > 0.01 {
                f *= 0.5;
            } else if rel < 0.001 {
                f = (f * 1.5).min(2.0);
            }
            window.clear();
            if f < 1e-5 {
                break;
            }
        }
        since += 1;
        if since >= period {
            since = 0;
            let (lf, new_core) = price(r, ph, &u, &mut cj);
            let core_l = l;
            slow = if lf > best_l + STALL_REL * best_l.abs().max(1e-9) {
                0
            } else {
                slow + 1
            };
            if lf > best_l {
                best_l = lf;
                best_u.clone_from(&u);
                r.spend(cv.m as u64);
            }
            let diff = (core_l - lf).abs() / lf.abs().max(1.0);
            if diff < 1e-3 {
                period = (period * 2).min(PRICE_MAX);
            } else if diff > 1e-2 {
                period = PRICE_EVERY;
            }
            core = new_core;
            heur(r, sink, ph, &core, &u);
            if r.stall && slow >= STALL_PRICINGS {
                break;
            }
        }
    }
    // the heuristic at the best multipliers; its picks drive the column fixing
    if !r.exhausted() {
        let (lf, new_core) = price(r, ph, &best_u, &mut cj);
        best_l = best_l.max(lf);
        picked = heur(r, sink, ph, &new_core, &best_u);
    }
    Phased {
        u: best_u,
        lb: best_l,
        picked,
    }
}

/// CFT's three phases on `ph` from `u0`: a subgradient phase with the heuristic, then the
/// first `max(1, rows / 200)` columns the greedy picked at the best multipliers are fixed at
/// one, and the phases repeat on the residual problem until no demand row is left. Returns the
/// best multipliers and bound of the first subgradient phase (on `ph` itself).
fn three_phase(
    r: &mut Run,
    sink: &mut Sink,
    ph: Phase,
    u0: Vec<f64>,
    max_iter: usize,
    f0: f64,
    info: &mut Info,
) -> (Vec<f64>, f64) {
    let cv = r.cv;
    let Phased { u, lb, mut picked } = optimise(r, sink, &ph, u0, max_iter, f0);
    let first = (u.clone(), lb);
    let mut ph = ph;
    let mut u = u;
    r.spend(cv.m as u64);
    while !r.exhausted() {
        let k = (ph.demand / FIX_PER).max(1).min(picked.len());
        if k == 0 {
            break;
        }
        let mut base = ph.base.clone();
        r.spend((cv.n + cv.m) as u64);
        for &j in &picked[..k] {
            r.flip(&mut base, j);
        }
        info.fixings += 1;
        let Some(next) = Phase::new(r, base) else {
            break;
        };
        if next.demand == 0 {
            // the fixed columns satisfy every row
            if next.base.feasible() {
                finish(r, sink, next.base);
            }
            break;
        }
        let u0 = next.restrict(r, &u);
        let res = optimise(r, sink, &next, u0, MAX_ITER, STEP_F_REFINE);
        ph = next;
        u = res.u;
        picked = res.picked;
    }
    first
}

/// CFT's refinement fixing: the free columns of the best solution `best` by increasing
/// `delta_j` (ties by index), as many as it takes to satisfy a share `pi` of the demand rows
/// (counting the columns the domain fixes at one first).
fn refine_fix(r: &mut Run, best: &State, u: &[f64], pi: f64) -> Vec<usize> {
    let cv = r.cv;
    let mut d: Vec<(f64, usize)> = vec![];
    r.spend((cv.n + cv.m) as u64);
    for j in (0..cv.n).filter(|&j| best.x[j] && cv.fixed[j].is_none()) {
        let rows = cv.col(j);
        r.spend(2 * rows.len() as u64 + 1);
        let cju = cv.cost[j] - rows.iter().map(|&i| u[i]).sum::<f64>();
        let mut dj = cju.max(0.0);
        for &i in rows {
            let s = f64::from(best.cov[i]);
            let extra = (s - f64::from(cv.lo[i])).max(0.0);
            dj += u[i] * extra / s;
        }
        d.push((dj, j));
    }
    d.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    r.spend(d.len() as u64 * (1 + (d.len() as u64).max(1).ilog2() as u64));
    let demand = (0..cv.m).filter(|&i| cv.lo[i] > 0).count();
    let target = pi * demand as f64;
    let mut cov = vec![0u32; cv.m];
    // the demand rows the column brings to their demand
    let add = |j: usize, cov: &mut [u32]| -> usize {
        let mut met = 0;
        for &i in cv.col(j) {
            cov[i] += 1;
            if cov[i] == cv.lo[i] {
                met += 1;
            }
        }
        met
    };
    let mut met = 0usize;
    for j in (0..cv.n).filter(|&j| cv.fixed[j] == Some(true)) {
        met += add(j, &mut cov);
    }
    let mut fix = vec![];
    for &(_, j) in &d {
        if met as f64 >= target {
            break;
        }
        met += add(j, &mut cov);
        fix.push(j);
    }
    r.spend(cv.nnz() as u64);
    fix
}

/// The Lagrangian heuristic with what it learned (for the tests).
pub(crate) fn run_info(r: &mut Run, sink: &mut Sink) -> Info {
    let cv: &Cover = r.cv;
    let mut info = Info {
        lb: f64::NEG_INFINITY,
        rounds: 0,
        fixings: 0,
    };
    let base = State::new(cv);
    r.spend((cv.n + cv.nnz()) as u64);
    let Some(ph) = Phase::new(r, base) else {
        return info;
    };
    let obj0 = ph.base.obj;
    let int_costs = ph.int_costs;
    let u0 = initial_u(r, &ph);
    let (u_star, lb) = three_phase(r, sink, ph, u0, MAX_ITER0, STEP_F0, &mut info);
    info.lb = lb + obj0;
    r.lb = r.lb.max(info.lb);
    info.rounds = 1;
    r.stop = "lagr";
    let mut pi = PI_MIN;
    let mut idle = 0usize;
    while info.rounds < MAX_ROUNDS && pi <= 1.0 && !r.exhausted() {
        let Some(best) = r.best.clone() else {
            break;
        };
        r.spend((cv.n + cv.m) as u64);
        if closed(int_costs, info.lb, best.obj) {
            break;
        }
        info.rounds += 1;
        let before = best.obj;
        let mut x = State::new(cv).x;
        for j in refine_fix(r, &best, &u_star, pi) {
            x[j] = true;
        }
        r.spend((cv.n + cv.m + cv.nnz()) as u64);
        let Some(rph) = Phase::new(r, State::from_x(cv, x)) else {
            pi *= PI_ALPHA;
            continue;
        };
        if rph.demand == 0 {
            // the fixing keeps the whole best solution: nothing left to search
            break;
        }
        let u = rph.restrict(r, &u_star);
        three_phase(r, sink, rph, u, MAX_ITER, STEP_F_REFINE, &mut info);
        if r.best_obj() < before - 1e-9 * before.abs().max(1.0) {
            pi = PI_MIN;
            idle = 0;
        } else {
            pi *= PI_ALPHA;
            idle += 1;
            if r.stall && idle >= STALL_ROUNDS {
                r.stop = "lagr stall";
                break;
            }
        }
    }
    info
}

/// Runs the Lagrangian heuristic.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    run_info(r, sink);
}

#[cfg(test)]
mod tests {
    use super::super::detect;
    use super::super::{Cfg, Work, methods};
    use super::*;
    use crate::mip::prod_ls::test_util::Mb;
    use crate::mip::prod_ls::view::ModelView;

    const INF: f64 = f64::INFINITY;

    fn feasible(v: &ModelView, x: &[f64]) -> bool {
        (0..v.n).all(|j| {
            (x[j] - x[j].round()).abs() < 1e-9 && x[j] >= v.col_lower[j] && x[j] <= v.col_upper[j]
        }) && (0..v.m).all(|r| {
            let act: f64 = (v.ars[r]..v.ars[r + 1])
                .map(|k| v.arv[k] * x[v.ari[k]])
                .sum();
            act >= v.rlo[r] - 1e-6 && act <= v.rup[r] + 1e-6
        })
    }

    fn optimum(v: &ModelView) -> f64 {
        let mut best = INF;
        for mask in 0u32..(1 << v.n) {
            let x: Vec<f64> = (0..v.n).map(|j| f64::from((mask >> j) & 1)).collect();
            if feasible(v, &x) {
                best = best.min((0..v.n).map(|j| v.cost[j] * x[j]).sum());
            }
        }
        best
    }

    /// Runs the Lagrangian heuristic alone after the greedy; every point is checked against
    /// every row. Returns (best objective, points, bound, rounds).
    fn go(v: &ModelView, work: f64, seed: u32) -> (f64, usize, f64, usize) {
        let cv = detect::detect(v, false).expect("admitted");
        let mut r = Run::new(&cv, Work::new(work, None), seed);
        let mut best = INF;
        let mut points = 0;
        let mut sink = |x: &[f64], obj: f64| {
            assert!(feasible(v, x), "a point breaks a row");
            assert!(obj < best);
            best = obj;
            points += 1;
            true
        };
        let mut st = State::new(&cv);
        if let Some(g) = greedy::construct(&mut r, st.clone()) {
            st = g;
            greedy::reduce(&mut r, &mut st);
            r.offer(&st, &mut sink);
        }
        let info = run_info(&mut r, &mut sink);
        (best, points, info.lb, info.rounds)
    }

    fn scp(cost: &[f64], rows: &[&[usize]], b: &[f64]) -> ModelView {
        let mut m = Mb::new();
        for &c in cost {
            m.bin(c);
        }
        for (i, r) in rows.iter().enumerate() {
            let e: Vec<_> = r.iter().map(|&j| (j, 1.0)).collect();
            m.row(&e, b[i], INF);
        }
        m.view()
    }

    fn scp12() -> ModelView {
        let cost = [3.0, 2.0, 4.0, 1.0, 5.0, 2.0, 3.0, 6.0, 2.0, 4.0, 3.0, 7.0];
        let rows: [&[usize]; 10] = [
            &[0, 3, 7],
            &[0, 1, 8],
            &[1, 4, 11],
            &[2, 3, 9],
            &[2, 5, 10],
            &[4, 6, 11],
            &[5, 7, 8],
            &[6, 9, 10],
            &[0, 6, 11],
            &[1, 5, 9],
        ];
        scp(&cost, &rows, &[1.0; 10])
    }

    #[test]
    fn cover_ls_lagr_finds_the_enumerated_optimum_of_the_small_scp() {
        let v = scp12();
        let opt = optimum(&v);
        let (best, _, lb, rounds) = go(&v, 1e8, 1);
        assert!(rounds >= 1);
        assert!((best - opt).abs() < 1e-9, "{best} vs {opt}");
        assert!(lb <= opt + 1e-6, "bound {lb} above optimum {opt}");
        assert!(lb > 0.0);
    }

    #[test]
    fn cover_ls_lagr_multicover_and_gub_rows() {
        let cost = [1.0, 2.0, 1.0, 3.0, 2.0, 1.0, 2.0];
        let rows: [&[usize]; 5] = [
            &[0, 1, 2, 3],
            &[1, 3, 4],
            &[0, 4, 5, 6],
            &[2, 5, 6],
            &[3, 4, 6],
        ];
        let v = scp(&cost, &rows, &[2.0, 2.0, 3.0, 1.0, 2.0]);
        let opt = optimum(&v);
        let (best, _, lb, _) = go(&v, 1e8, 1);
        assert!(best >= opt - 1e-9 && best.is_finite());
        assert!(lb <= opt + 1e-6);
        // covering with one-shift-per-worker packing rows
        let cost = [4.0, 3.0, 5.0, 4.0, 3.0, 5.0];
        let periods: [&[usize]; 5] = [&[0, 3], &[0, 1, 3, 4], &[1, 4], &[1, 2, 4, 5], &[2, 5]];
        let mut m = Mb::new();
        for &c in &cost {
            m.bin(c);
        }
        for p in periods {
            let e: Vec<_> = p.iter().map(|&j| (j, 1.0)).collect();
            m.row(&e, 1.0, INF);
        }
        m.row(&[(0, 1.0), (1, 1.0), (2, 1.0)], -INF, 1.0);
        m.row(&[(3, 1.0), (4, 1.0), (5, 1.0)], -INF, 1.0);
        let v = m.view();
        let opt = optimum(&v);
        let (best, _, lb, _) = go(&v, 1e8, 1);
        assert!(best >= opt - 1e-9);
        assert!(lb <= opt + 1e-6, "{lb} {opt}");
    }

    #[test]
    fn cover_ls_lagr_partition_rows_never_break() {
        let cost = [5.0, 4.0, 6.0, 3.0, 7.0, 2.0, 4.0, 5.0, 3.0, 8.0];
        let cols: [&[usize]; 10] = [
            &[0, 1],
            &[2, 3],
            &[4, 5],
            &[0, 2],
            &[1, 3, 5],
            &[4],
            &[1, 4],
            &[3, 5],
            &[0],
            &[0, 1, 2, 3, 4, 5],
        ];
        let mut m = Mb::new();
        for &c in &cost {
            m.bin(c);
        }
        for i in 0..6 {
            let e: Vec<_> = (0..10)
                .filter(|&j| cols[j].contains(&i))
                .map(|j| (j, 1.0))
                .collect();
            m.row(&e, 1.0, 1.0);
        }
        let v = m.view();
        let opt = optimum(&v);
        let (best, _, lb, _) = go(&v, 1e8, 1);
        assert!(best >= opt - 1e-9);
        assert!(lb <= opt + 1e-6, "{lb} {opt}");
    }

    /// A random set covering model of 200 columns over 60 rows.
    fn random_scp(seed: u64) -> ModelView {
        let mut s = seed;
        let mut next = |m: u64| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 33) % m
        };
        let (rows, cols) = (60usize, 200usize);
        let mut cr: Vec<Vec<usize>> = (0..cols)
            .map(|_| {
                let k = 2 + next(5) as usize;
                let mut r = vec![];
                while r.len() < k {
                    let i = next(rows as u64) as usize;
                    if !r.contains(&i) {
                        r.push(i);
                    }
                }
                r
            })
            .collect();
        for i in 0..rows {
            if !cr.iter().any(|c| c.contains(&i)) {
                cr[i].push(i);
            }
        }
        let mut m = Mb::new();
        for c in &cr {
            m.bin((3 * c.len() as u64 + next(12)) as f64);
        }
        for i in 0..rows {
            let e: Vec<_> = (0..cols)
                .filter(|&j| cr[j].contains(&i))
                .map(|j| (j, 1.0))
                .collect();
            m.row(&e, 1.0, INF);
        }
        m.view()
    }

    #[test]
    fn cover_ls_lagr_beats_or_ties_the_greedy_and_bounds_it() {
        for seed in 1..4 {
            let v = random_scp(seed);
            let cv = detect::detect(&v, false).unwrap();
            let mut r = Run::new(&cv, Work::new(1e8, None), 1);
            let mut g = greedy::construct(&mut r, State::new(&cv)).unwrap();
            greedy::reduce(&mut r, &mut g);
            let (best, _, lb, rounds) = go(&v, 1e8, 1);
            assert!(best <= g.obj + 1e-9, "{best} worse than greedy {}", g.obj);
            assert!(lb <= best + 1e-6, "bound {lb} above the point {best}");
            assert!(lb > 0.0 && rounds >= 1);
        }
    }

    #[test]
    fn cover_ls_lagr_is_deterministic_and_bounded_by_work() {
        let v = random_scp(7);
        let a = go(&v, 1e8, 1);
        let b = go(&v, 1e8, 1);
        assert_eq!(a.0, b.0);
        assert_eq!(a.1, b.1);
        assert_eq!(a.3, b.3);
        // no work: nothing runs past the budget and nothing breaks
        let cv = detect::detect(&v, false).unwrap();
        let mut r = Run::new(&cv, Work::new(5000.0, None), 1);
        let mut sink = |x: &[f64], _: f64| {
            assert!(feasible(&v, x));
            true
        };
        run_info(&mut r, &mut sink);
        assert!(r.work.used < 5000 + 4 * (cv.n + cv.nnz()) as u64 * 4);
        // at any budget the run stops within a few passes over the matrix of it
        let slack = 20 * (cv.n + cv.m + cv.nnz()) as u64;
        for budget in [2e3, 1e4, 3e4, 1e5, 3e5, 1e6] {
            let mut r = Run::new(&cv, Work::new(budget, None), 1);
            run_info(&mut r, &mut sink);
            assert!(
                r.work.used <= budget as u64 + slack,
                "{} at {budget}",
                r.work.used
            );
        }
    }

    #[test]
    fn cover_ls_lagr_through_the_driver() {
        let v = scp12();
        let cv = detect::detect(&v, false).unwrap();
        let cfg = Cfg {
            on: true,
            work: 1e8,
            lagr: true,
            ..Cfg::default()
        };
        let mut r = Run::new(&cv, Work::new(cfg.work, None), 1);
        let mut best = INF;
        let mut sink = |x: &[f64], obj: f64| {
            assert!(feasible(&v, x));
            best = best.min(obj);
            true
        };
        methods(&mut r, &cfg, &mut sink);
        assert_eq!(best, optimum(&v));
    }

    /// A model of `cost`s, cover rows `rows` (`sum >= 1`) and its instance.
    fn small(cost: &[f64], rows: &[&[usize]]) -> (ModelView, Cover) {
        let b = vec![1.0; rows.len()];
        let v = scp(cost, rows, &b);
        let cv = detect::detect(&v, false).unwrap();
        (v, cv)
    }

    #[test]
    fn cover_ls_lagr_greedy_scores_over_the_short_rows_from_empty() {
        // CFT's gamma_j counts only the multipliers of the rows still short: after A covers
        // rows 0 and 1, B's gamma is 2 - u_2 = 1 and C (gamma 0.5) wins. Scoring by the full
        // c_j(u) (0 for B) would pick B and pay 4 instead of 3.5.
        let (_, cv) = small(&[2.0, 2.0, 1.5], &[&[0], &[0, 1], &[1, 2]]);
        let mut r = Run::new(&cv, Work::new(1e8, None), 1);
        let mut st = State::new(&cv);
        let picked = pick(&mut r, &mut st, &[0, 1, 2], &[1.0, 1.0, 1.0]);
        assert_eq!(picked, vec![0, 2]);
        assert!(st.feasible() && st.obj == 3.5);
    }

    #[test]
    fn cover_ls_lagr_core_takes_the_columns_of_small_lagrangian_cost() {
        // row 0 has seven columns of Lagrangian cost -1: all enter the core (CFT's c_j(u) <
        // 0.1, at most 5 m = 10), not only the five cheapest of the row
        let rows: [&[usize]; 2] = [&[0, 1, 2, 3, 4, 5, 6], &[7]];
        let (_, cv) = small(&[1.0; 8], &rows);
        let mut r = Run::new(&cv, Work::new(1e8, None), 1);
        let ph = Phase::new(&mut r, State::new(&cv)).unwrap();
        let mut cj = vec![0.0; cv.n];
        let (lb, core) = price(&mut r, &ph, &[2.0, 0.0], &mut cj);
        assert_eq!(core, (0..8).collect::<Vec<_>>());
        assert_eq!(lb, 2.0 - 7.0);
        // with a cap of 5 m, a single row keeps five
        let (_, cv) = small(&[1.0; 7], &rows[..1]);
        let mut r = Run::new(&cv, Work::new(1e8, None), 1);
        let ph = Phase::new(&mut r, State::new(&cv)).unwrap();
        let (_, core) = price(&mut r, &ph, &[2.0], &mut cj);
        assert_eq!(core, (0..5).collect::<Vec<_>>());
    }

    #[test]
    fn cover_ls_lagr_refinement_fixes_by_delta_until_pi_of_the_rows() {
        // S* = {A, B, C} over rows 0..3, u* = 1: delta_A = 0.5, delta_B = 1, delta_C = 0.5
        let rows: [&[usize]; 4] = [&[0], &[0, 1], &[1, 2], &[2, 3]];
        let (_, cv) = small(&[1.0, 1.0, 1.0, 5.0], &rows);
        let mut r = Run::new(&cv, Work::new(1e8, None), 1);
        let best = State::from_x(&cv, vec![true, true, true, false]);
        let u = [1.0; 4];
        assert_eq!(refine_fix(&mut r, &best, &u, 0.3), vec![0]);
        assert_eq!(refine_fix(&mut r, &best, &u, 0.6), vec![0, 2]);
        assert_eq!(refine_fix(&mut r, &best, &u, 1.0), vec![0, 2]);
    }

    #[test]
    fn cover_ls_lagr_fixes_columns_in_three_phases() {
        let v = random_scp(3);
        let cv = detect::detect(&v, false).unwrap();
        let mut r = Run::new(&cv, Work::new(1e8, None), 1);
        let mut sink = |x: &[f64], _: f64| {
            assert!(feasible(&v, x));
            true
        };
        let info = run_info(&mut r, &mut sink);
        assert!(info.fixings > 0 && info.rounds > 1, "{info:?}");
    }

    /// A random set partitioning model with packing rows and domain fixings that keeps a hidden
    /// feasible partition: 30 rows, 120 columns.
    fn random_spp(seed: u64) -> ModelView {
        let mut s = seed;
        let mut next = |m: u64| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 33) % m
        };
        let rows = 30usize;
        let mut cr: Vec<Vec<usize>> = vec![];
        let mut i = 0;
        while i < rows {
            let k = (1 + next(4) as usize).min(rows - i);
            cr.push((i..i + k).collect());
            i += k;
        }
        let hidden = cr.len();
        while cr.len() < 120 {
            let k = 1 + next(4) as usize;
            let mut c = vec![];
            while c.len() < k {
                let i = next(rows as u64) as usize;
                if !c.contains(&i) {
                    c.push(i);
                }
            }
            cr.push(c);
        }
        let mut m = Mb::new();
        for (j, c) in cr.iter().enumerate() {
            let cost = (2 * c.len() as u64 + next(9)) as f64;
            // one hidden column fixed at one, one other column fixed at zero
            if j == 0 {
                m.col(cost, 1.0, 1.0, true);
            } else if j == hidden {
                m.col(cost, 0.0, 0.0, true);
            } else {
                m.bin(cost);
            }
        }
        for i in 0..rows {
            let e: Vec<_> = (0..cr.len())
                .filter(|&j| cr[j].contains(&i))
                .map(|j| (j, 1.0))
                .collect();
            m.row(&e, 1.0, 1.0);
        }
        // packing rows over pairs of non-hidden columns
        for _ in 0..15 {
            let a = hidden + next((cr.len() - hidden) as u64) as usize;
            let b = hidden + next((cr.len() - hidden) as u64) as usize;
            if a != b {
                m.row(&[(a, 1.0), (b, 1.0)], -INF, 1.0);
            }
        }
        m.view()
    }

    #[test]
    fn cover_ls_lagr_never_breaks_a_partition_or_packing_row() {
        // `go` checks every point against every row and bound (the fixings included); debug
        // builds also recount every state offered (`debug_check`)
        let mut found = 0;
        for seed in 1..9 {
            let v = random_spp(seed);
            for run_seed in [1, 2] {
                let (best, _, _, _) = go(&v, 3e6, run_seed);
                if best.is_finite() {
                    found += 1;
                }
            }
        }
        assert!(found > 0);
    }

    #[test]
    fn cover_ls_lagr_incremental_state_matches_a_recount() {
        for v in [random_scp(5), random_spp(4), random_spp(6)] {
            let cv = detect::detect(&v, false).unwrap();
            let mut r = Run::new(&cv, Work::new(3e6, None), 1);
            let mut sink = |x: &[f64], _: f64| {
                assert!(feasible(&v, x));
                true
            };
            greedy::run(&mut r, &mut sink);
            run_info(&mut r, &mut sink);
            if let Some(best) = &r.best {
                let full = State::from_x(&cv, best.x.clone());
                assert_eq!(full.cov, best.cov);
                assert_eq!(full.viol, best.viol);
                assert!((full.obj - best.obj).abs() < 1e-9);
            }
        }
    }
}
