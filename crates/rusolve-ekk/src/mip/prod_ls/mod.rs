//! rusolve `mip_prod_ls`: local search for MILPs that linearise products of binaries.
//!
//! Not part of HiGHS. A pairwise reward between two binary choices is commonly written as a
//! column `x` with `x <= y_a`, `x <= y_b` and a negative cost: at any optimum `x = y_a * y_b`
//! (the product linearisation of Fortet, "Applications de l'algebre de Boole en recherche
//! operationnelle", Revue Francaise de Recherche Operationnelle 4 (1960) 17-26, and Glover and
//! Woolsey, "Converting the 0-1 polynomial programming problem to a 0-1 linear program",
//! Operations Research 22 (1974) 180-182; the row `x >= y_a + y_b - 1` is redundant when the
//! cost rewards `x`). Such models carry one product column per rewarded pair, the LP relaxation
//! is weak, and a general-purpose local search over all columns sees every product as a
//! separate variable with its own rows.
//!
//! This heuristic is our own. It detects every *product column*: a column with a negative
//! cost, lower bound 0, upper bound at least 1, whose every row is `a*x - a*y <= 0` (or the
//! same row as `>= 0` negated) for a binary `y`. Given the binaries such a column is optimal
//! at `min(y)`, so the search moves binaries only and completes the products in closed form.
//! Every other column that is not a free binary keeps its incumbent value. A move is scored
//! as the change in binary cost plus the cost of each product it completes or breaks, which
//! is the move gain of a binary quadratic objective in one-flip local search.
//!
//! Moves: a binary at 0 is set to 1; a binary at 1 in a set-partitioning row (`sum y = 1`,
//! unit coefficients) is swapped with each other member of that row; any other binary at 1
//! is set to 0. A row the move violates is repaired only when exactly one column of the row,
//! moved to its other bound, restores it; that move is applied too and its rows are checked
//! in turn (at most `MAX_CHAIN` moves). A violation with no or several repairs rejects the
//! move. All moves of a step are applied before any row is judged, so a swap inside a row
//! is not rejected for the moment one half of it is applied. Each column takes its best
//! improving move. Columns whose neighbourhood changed are
//! queued again (the "don't look bits" of Bentley, "Fast algorithms for geometric travelling
//! salesman problems", ORSA Journal on Computing 4 (1992) 387-411). At a local optimum the
//! search applies `KICK_MOVES` random feasible moves and descends again; a kick that ends
//! worse than the best point is undone (iterated local search, Lourenco, Martin and Stuetzle,
//! "Iterated local search", Handbook of Metaheuristics, 2003). Once a root LP solution exists,
//! the search first walks from the incumbent toward its rounding, taking every feasible step
//! whatever its cost, and descends from where the walk ends (path relinking); half of the kick
//! moves then also move a binary the current point rounds against the LP toward its LP value.
//! The work budget counts matrix entries touched, so a run is deterministic.
//!
//! `mip_assign_ls` extends this engine to models with assignment structure (items that choose
//! one option each, options that load capacity rows, optional activation binaries such as an
//! open bin or facility); see `AGENTS.md` in this directory and `detect.rs`, `penalty.rs`,
//! `construct.rs` for the rules and their sources. Every extension is a default-off option and
//! with all of them off the search is the one described above, bit for bit.

mod construct;
mod detect;
mod eject;
mod empty;
mod penalty;
mod ruin;
mod search;
mod state;
#[cfg(test)]
pub(crate) mod test_util;
pub(crate) mod view;

use crate::HighsInt;
use crate::lp_data::highs_options::HighsOptions;
use crate::mip::HighsMipSolver;
use crate::util::highs_random::HighsRandom;
use search::Walk;
use state::{Decline, State};
use view::ModelView;

/// Longest chain of forced repairs in one move.
pub(super) const MAX_CHAIN: usize = 50;
/// A violated row longer than this is not scanned for a repair: the move is rejected.
pub(super) const MAX_SCAN: usize = 2048;
/// Rows longer than this do not make their members neighbours of each other.
pub(super) const MAX_NEIGH_ROW: usize = 64;
/// Random moves per kick.
pub(super) const KICK_MOVES: usize = 8;
/// Share of the kick moves that move a column toward its root LP value, once there is one.
pub(super) const LP_KICK_SHARE: f64 = 0.5;
/// Passes of the walk toward the root LP solution.
pub(super) const RELINK_PASSES: usize = 5;
/// Kicks without a new best point before the search stops.
pub(super) const STALL_KICKS: usize = 400;
/// Work budget per call, in matrix entries touched, as a multiple of the nonzeros.
const WORK_PER_NNZ: f64 = 2000.0;
/// With a `mip_assign_ls*` option on: cap of the work budget of one call.
const CALL_WORK_CAP: f64 = 1e9;
/// With a `mip_assign_ls*` option on: the engine stops being called once the work of all its
/// calls passes this.
const TOTAL_WORK_CAP: i64 = 4_000_000_000;
/// With a `mip_assign_ls*` option on, the work of all calls together also stays within an
/// allowance that follows the work the MIP solve has done (`work.rs` ticks, the same counter the
/// sub-MIP heuristics use for their shares): `ALLOW_OFFSET_TICKS` plus `ALLOW_SHARE` of the
/// main work so far, `ALLOW_SHARE_NO_INC` while there is no incumbent (then the engine may be
/// the only way to one). The offset is what a call before the root can use.
const ALLOW_OFFSET_TICKS: f64 = 4e8;
const ALLOW_SHARE: f64 = 0.03;
const ALLOW_SHARE_NO_INC: f64 = 0.25;
/// Ticks charged per unit of engine work on a model that fits the cache.
const UNIT_TICKS: f64 = 4.0;
/// Matrix entries up to which a unit costs `UNIT_TICKS`. Above, the charge grows with the
/// square of `nnz / CACHE_NNZ`, up to `CACHE_MAX`: every row and column the engine touches is a
/// cache miss (measured, one thread: 2 to 4 ns per unit up to 75 000 entries, 20 to 30 ns at
/// 409 000). The cap keeps the allowance from vanishing on very large models, where a unit
/// cannot cost much more than a miss.
const CACHE_NNZ: f64 = 100_000.0;
const CACHE_MAX: f64 = 16.0;
/// Most of one call's work that ejection chains may use; once they pass it the call goes on
/// with plain moves and the penalised search. A chain scan costs thousands of units where a
/// simple move costs tens, so without a share a few hundred chains used the whole budget.
const EJECT_SHARE: f64 = 0.5;

/// Work units (matrix entries touched) the engine may still spend, given the work the solve has
/// done (`main_ticks`), the model's `nnz` and what earlier calls used (`spent`).
fn allowance(main_ticks: u64, nnz: usize, has_incumbent: bool, spent: i64) -> f64 {
    let share = if has_incumbent {
        ALLOW_SHARE
    } else {
        ALLOW_SHARE_NO_INC
    };
    let cache = (nnz as f64 / CACHE_NNZ).powi(2).clamp(1.0, CACHE_MAX);
    let total = (ALLOW_OFFSET_TICKS + share * main_ticks as f64) / (UNIT_TICKS * cache);
    (total - spent as f64).max(0.0)
}

#[derive(Default, Clone, Copy, Debug)]
pub(crate) struct ProdLsRun {
    pub products: usize,
    pub improved: bool,
}

/// The options the engine reads, taken once per call. The only place outside the report that
/// reads the `mip_assign_ls*` fields.
#[derive(Default, Clone, Copy, Debug)]
pub(super) struct Cfg {
    pub prod_ls: bool,
    pub assign_ls: bool,
    pub construct: bool,
    pub penalty: bool,
    pub eject: bool,
    pub empty: bool,
    pub ruin: bool,
}

impl Cfg {
    pub(super) fn from_options(o: &HighsOptions) -> Cfg {
        Cfg {
            prod_ls: o.mip_prod_ls,
            assign_ls: o.mip_assign_ls,
            construct: o.mip_assign_ls_construct,
            penalty: o.mip_assign_ls_penalty,
            eject: o.mip_assign_ls_eject,
            empty: o.mip_assign_ls_empty,
            ruin: o.mip_assign_ls_ruin,
        }
    }

    /// Any `mip_assign_ls*` option is on: the engine may differ from the original prod_ls.
    pub(super) fn any_new(&self) -> bool {
        self.assign_ls || self.construct || self.penalty || self.eject || self.empty || self.ruin
    }
}

/// Runs `prod_ls` when an option asks for it and, since the last call, the incumbent improved
/// or a new root LP solution can guide the kicks. Without an incumbent only the construction
/// (`mip_assign_ls_construct`) runs.
pub(crate) fn prod_ls_if_new(ms: &mut HighsMipSolver) {
    let cfg = Cfg::from_options(&ms.options_mip_);
    if !(cfg.prod_ls || cfg.assign_ls) || ms.submip || ms.stats_.assignls_declined {
        return;
    }
    if ms.mipdata_.incumbent.is_empty() && !cfg.construct {
        return;
    }
    if cfg.any_new() && ms.stats_.prodls_work > TOTAL_WORK_CAP {
        return;
    }
    let ub = ms.mipdata_.upper_bound;
    let lp = (!ms.mipdata_.rootlpsol.is_empty()).then_some(ms.mipdata_.rootlpsolobj);
    let new_ub = ms.stats_.prodls_last_ub.is_none_or(|last| ub < last);
    let new_lp = lp.is_some() && lp != ms.stats_.prodls_last_lp;
    if !new_ub && !new_lp {
        return;
    }
    prod_ls(ms);
    // the search's own improvements do not trigger another call
    ms.stats_.prodls_last_ub = Some(ms.mipdata_.upper_bound);
    ms.stats_.prodls_last_lp = lp;
}

/// Runs the search from the incumbent (or from a constructed point) and submits every
/// improvement. Main MIP only.
pub(crate) fn prod_ls(ms: &mut HighsMipSolver) -> ProdLsRun {
    let mut run = ProdLsRun::default();
    if ms.submip || ms.terminate() {
        return run;
    }
    let cfg = Cfg::from_options(&ms.options_mip_);
    let t0 = ms.timer_.read();
    let main_ticks = crate::work::WorkSnapshot::now()
        .since(&ms.stats_.work_start)
        .work();
    if Cfg::from_options(&ms.options_mip_).any_new() {
        // allowance spent: no view, no state, no work
        let nnz = ms.mipdata_.a_rindex_.len().max(1);
        let inc = !ms.mipdata_.incumbent.is_empty();
        if allowance(main_ticks, nnz, inc, ms.stats_.prodls_work) <= 0.0 {
            return run;
        }
    }
    ms.stats_.prodls_calls += 1;
    let seed = (0x5052_4f44u32 ^ ms.options_mip_.random_seed as u32)
        .wrapping_add(ms.stats_.prodls_calls as u32);
    let view = ModelView::from_solver(ms);
    let mut gate = 0u8;
    let mut st = match State::build_gate(&view, &cfg, &mut gate) {
        Ok(st) => st,
        Err(why) => {
            if gate != 0 {
                ms.stats_.assignls_gate = gate as i64;
            }
            // a model neither gate admits is scanned once under mip_assign_ls
            if cfg.assign_ls && why == Decline::Gate {
                ms.stats_.assignls_declined = true;
            }
            ms.stats_.prodls_s += ms.timer_.read() - t0;
            return run;
        }
    };
    run.products = st.pcol.len();
    let base = if view.inc.len() == view.n {
        view.inc.clone()
    } else {
        view.dom_lower.clone()
    };
    let lp = view.lp.clone();
    drop(view);
    let nnz = ms.mipdata_.a_rindex_.len().max(1);
    let mut budget = WORK_PER_NNZ * nnz as f64;
    if cfg.any_new() {
        budget = budget.min(CALL_WORK_CAP);
        budget = budget.min(allowance(
            main_ticks,
            nnz,
            !ms.mipdata_.incumbent.is_empty(),
            ms.stats_.prodls_work,
        ));
        st.eject_cap = (EJECT_SHARE * budget) as u64;
        st.clock = Some((ms.timer_.clone(), ms.options_mip_.time_limit));
    }
    let rng = HighsRandom::new(seed);
    let mut w = Walk::new(st, cfg, rng, lp, budget as u64);
    let start_ub = ms.mipdata_.upper_bound;
    search::run(ms, &mut w, &base);
    run.improved = ms.mipdata_.upper_bound < start_ub;
    let s = &mut ms.stats_;
    s.prodls_found += run.improved as i64;
    s.prodls_work += w.st.work as i64;
    let c = w.st.cnt;
    s.assignls_gate = c.gate as i64;
    s.assignls_construct_calls += c.construct_calls as i64;
    s.assignls_construct_found += c.construct_found as i64;
    s.assignls_bumps += c.bumps as i64;
    s.assignls_eject_tried += c.eject_tried as i64;
    s.assignls_eject_applied += c.eject_applied as i64;
    s.assignls_eject_capped += c.eject_capped as i64;
    s.assignls_empty_tried += c.empty_tried as i64;
    s.assignls_empty_applied += c.empty_applied as i64;
    s.assignls_ruin_tried += c.ruin_tried as i64;
    s.assignls_ruin_applied += c.ruin_applied as i64;
    s.prodls_s += ms.timer_.read() - t0;
    run
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn legacy_cfg_and_assign_ls_with_everything_else_off_walk_alike() {
        // a pair-reward model with an incumbent: the descent is the same with the structure
        // detected as without, down to the work counter
        let mut v = test_util::pair_rewards();
        let items = 6;
        let slots = 3;
        let mut inc = vec![0.0; v.n];
        for i in 0..items {
            inc[i * slots + i % slots] = 1.0;
        }
        // products complete in closed form from the binaries; the incumbent holds them at 0
        v.inc = inc;
        let legacy = Cfg {
            prod_ls: true,
            ..Cfg::default()
        };
        let assign = Cfg {
            prod_ls: true,
            assign_ls: true,
            ..Cfg::default()
        };
        let run = |cfg: Cfg| {
            let mut w = Walk::for_test(&v, cfg, 11);
            w.descend();
            (w.st.y.clone(), w.st.work, w.st.obj)
        };
        let a = run(legacy);
        let b = run(assign);
        assert_eq!(a, b);
        assert!(
            a.2 < 0.0,
            "the pair rewards make the descent worthwhile: {}",
            a.2
        );
    }

    #[test]
    fn the_allowance_follows_the_solve_and_the_model_size() {
        // before the root (little work done) a cache-resident model gets about the offset
        let small = allowance(3e8 as u64, 50_000, true, 0);
        assert!((90e6..110e6).contains(&small), "{small}");
        // the same work on a model that does not fit the cache gets a fraction of that
        let big = allowance(3e8 as u64, 409_000, true, 0);
        assert!(big < small / 8.0, "{big} vs {small}");
        // the cache factor stops growing, so a huge model still gets work
        assert_eq!(
            allowance(3e8 as u64, 1_000_000, true, 0),
            allowance(3e8 as u64, 10_000_000, true, 0)
        );
        assert!(allowance(3e8 as u64, 10_000_000, true, 0) > 5e6);
        // the allowance grows with the solve's work and shrinks with what was spent
        assert!(allowance(1e10 as u64, 50_000, true, 0) > small);
        assert_eq!(allowance(0, 50_000, true, 1_000_000_000), 0.0);
        // without an incumbent the share is larger
        assert!(allowance(1e9 as u64, 50_000, false, 0) > allowance(1e9 as u64, 50_000, true, 0));
    }

    #[test]
    fn only_a_gate_decline_is_remembered() {
        let v = test_util::pair_rewards();
        let none = Cfg {
            assign_ls: true,
            ..Cfg::default()
        };
        // no incumbent and no construction: not a gate decline
        assert_eq!(State::build(&v, &none).err(), Some(Decline::NoStart));
        let cfg = Cfg {
            prod_ls: true,
            ..Cfg::default()
        };
        assert_eq!(State::build(&v, &cfg).err(), Some(Decline::NoStart));
    }
}
