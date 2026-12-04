//! rusolve `mip_route_ls`: a routing heuristic for two-index vehicle-routing and
//! travelling-salesman MIPs.
//!
//! Not part of HiGHS. A routing model written as a MIP (an arc binary per pair of nodes, one
//! in-row and one out-row per customer, a depot row bounding the number of vehicles, and
//! Miller-Tucker-Zemlin rows carrying load, position or time) has a weak LP relaxation, and a
//! general-purpose MIP heuristic sees the arcs as unrelated binaries. Dedicated routing
//! heuristics find near-optimal tours in a fraction of a second on the same data.
//!
//! `detect.rs` recognises the structure in the presolved matrix and reads off the graph, the
//! arc costs, the fleet bounds and the resource rows (its header gives the rules). `sisr.rs`
//! builds a start with the savings algorithm of Clarke and Wright (1964) and improves it with
//! slack induction by string removals (Christiaens and Vanden Berghe, Transportation Science
//! 54 (2020) 417-433), checking every route against the model's own resource rows. Each new
//! best complete solution becomes a MIP point: the arcs of its routes at one, the resource
//! columns at their earliest values along each route, the fleet column at the route count,
//! every other column at its bound nearest zero. A point the rows reject (a row the
//! structure does not model) is completed by the LP over the continuous columns with the
//! integers fixed, as HiGHS's `tryRoundedPoint` does.
//!
//! It runs once, before the root node, under its own work budget (`mip_route_ls_work`, inner
//! steps of the search, at most `WORK_PER_NODE_SQ` per squared node count) and at most half of
//! the time left, and stops early after `PATIENCE_PER_NODE` iterations per node without a new
//! best. A model the detection declines is read once and left untouched: no random
//! draw, no write to the solver except the counters. Each new best solution goes to the MIP at once;
//! when the last best is one the rows reject, it alone gets the LP completion, so a call
//! solves at most one LP.
//!
//! Extensions, one file each and default off: `ls.rs` (inter-route local search,
//! `mip_route_ls_inter`), `rerun.rs` (reruns from new incumbents, `mip_route_ls_rerun`),
//! `formulations.rs` (formulations other than the two-index one; detection only, so no option), `orig.rs` (reads the original model when presolve hides the routing form,
//! `mip_route_ls_orig`).
//! See `AGENTS.md` in this directory.

mod detect;
mod formulations;
mod gate;
mod ls;
pub(crate) mod orig;
mod rerun;
mod sisr;

use crate::lp_data::highs_options::HighsOptions;
use crate::mip::HighsMipSolver;
use crate::mip::mip_solver_data::kSolutionSourceRouteLs;
use crate::mip::prod_ls::view::ModelView;
use detect::{NONE, Routing};
use sisr::{Search, Sol};

pub(crate) use rerun::State as RerunState;

/// Share of the time left that one call may use at most.
const TIME_SHARE: f64 = 0.5;
/// Work budget of the first call at most this many units per squared node count, so a small
/// model does not spend the whole `mip_route_ls_work` (one SISR iteration costs about a
/// removed string times the insertion positions, which grow with the node count).
const WORK_PER_NODE_SQ: f64 = 2e5;
/// Stagnation rule of our own: the search stops after this many iterations per node in a row
/// without a new best solution, so a model whose best stopped improving long ago (a small one,
/// mostly) does not run its whole budget. The window grows with the node count because an
/// iteration removes and reinserts only a few strings, so a larger model needs more of them to
/// touch every part of the solution. The annealing temperature falls over the whole work
/// budget, so the stop can fire while the search is still hot, when long runs without a new
/// best are normal and a new best can still follow; the window is therefore wide, and on
/// larger models it often exceeds the whole budget. It counts iterations, never time, so the
/// result stays a function of the seed.
const PATIENCE_PER_NODE: u64 = 2000;

/// Stagnation window of a search on a graph of `nn` nodes (depot included): iterations in a
/// row without a new best before the search stops.
pub(super) fn patience(nn: usize) -> u64 {
    PATIENCE_PER_NODE * nn as u64
}

/// The options the heuristic reads, taken once per call. The only place outside the report
/// that reads the `mip_route_ls*` fields.
#[derive(Default, Clone, Copy, Debug)]
pub(super) struct Cfg {
    pub on: bool,
    pub work: f64,
    pub inter: bool,
    pub rerun: bool,
    pub orig: bool,
}

impl Cfg {
    pub(super) fn from_options(o: &HighsOptions) -> Cfg {
        Cfg {
            on: o.mip_route_ls,
            work: o.mip_route_ls_work,
            inter: o.mip_route_ls_inter,
            rerun: o.mip_route_ls_rerun,
            orig: o.mip_route_ls_orig,
        }
    }
}

/// Runs the routing heuristic once per solve when `mip_route_ls` is on, and again from a new
/// incumbent when `mip_route_ls_rerun` is on and `rerun::due` says so.
pub(crate) fn route_ls_if_new(ms: &mut HighsMipSolver) {
    if !ms.options_mip_.mip_route_ls || ms.submip {
        return;
    }
    let cfg = Cfg::from_options(&ms.options_mip_);
    if ms.stats_.routels_calls == 0 {
        route_ls(ms, &cfg, None);
    } else if cfg.rerun
        && ms.stats_.routels_declined.is_empty()
        && !ms.mipdata_.incumbent.is_empty()
        && let Some(work) = rerun::due(ms, cfg.work)
    {
        route_ls(ms, &cfg, Some(work));
    }
}

/// One run: detection, then the search from the savings start (first call) or from the
/// decoded incumbent (a rerun with budget `rerun`).
fn route_ls(ms: &mut HighsMipSolver, cfg: &Cfg, rerun: Option<f64>) {
    if ms.terminate() {
        return;
    }
    let t0 = ms.timer_.read();
    ms.stats_.routels_calls += 1;
    let (g, base, inc, on_orig) = match read_presolved(ms, t0, rerun.is_some()) {
        Some((g, base, inc)) => (g, base, inc, false),
        // mip_route_ls_orig: the presolved model is declined, so read the original one
        None if rerun.is_none() && cfg.orig => match orig::read(ms) {
            Ok((g, base)) => {
                ms.stats_.routels_orig = 1;
                ms.stats_.routels_nodes = g.nn as i64;
                (g, base, Vec::new(), true)
            }
            Err(why) => {
                ms.stats_.routels_orig_declined = why;
                ms.stats_.routels_s += ms.timer_.read() - t0;
                return;
            }
        },
        None => return,
    };
    let limit = ms.options_mip_.time_limit;
    let deadline = if limit.is_finite() {
        t0 + TIME_SHARE * (limit - t0).max(0.0)
    } else {
        f64::INFINITY
    };
    let timer = ms.timer_.clone();
    let seed = (0x524f_5554u32 ^ ms.options_mip_.random_seed as u32)
        .wrapping_add(ms.stats_.routels_calls as u32);
    let budget = match rerun {
        Some(w) => w.max(0.0),
        None => cfg
            .work
            .max(0.0)
            .min(WORK_PER_NODE_SQ * (g.nn * g.nn) as f64),
    };
    let mut search = Search::new(&g, seed, budget as u64);
    search.inter = cfg.inter;
    search.patience = patience(g.nn);
    search.stop = Some(Box::new(move || timer.read() >= deadline));
    let start = match rerun {
        Some(_) => rerun::start(&mut search, &g, &inc, ms.routels.best.as_ref()),
        None => search.construct(),
    };
    // the last new best the rows rejected, completed by the LP after the search
    let mut pending: Option<Sol> = None;
    // with mip_route_ls_rerun: the last (so the best) new best the MIP accepted
    let mut accepted: Option<Sol> = None;
    // a rerun is never attempted on a model read on the original side
    let keep = cfg.rerun && !on_orig;
    let mut found = |s: &Sol| {
        if submit(ms, &g, &base, s, false, on_orig) {
            pending = None;
            if keep {
                accepted = Some(s.clone());
            }
        } else {
            pending = Some(s.clone());
        }
    };
    let _best = search.run(start, &mut found);
    if let Some(s) = pending {
        let ub = ms.mipdata_.upper_bound;
        submit(ms, &g, &base, &s, true, on_orig);
        if keep && ms.mipdata_.upper_bound < ub {
            accepted = Some(s);
        }
    }
    if let Some(s) = accepted {
        rerun::keep(&mut ms.routels, &mut search, s);
    }
    let s = &mut ms.stats_;
    s.routels_reruns += rerun.is_some() as i64;
    s.routels_iters += search.iters as i64;
    s.routels_accepted += search.accepted as i64;
    s.routels_best += search.improved as i64;
    s.routels_work += search.work as i64;
    s.routels_s += ms.timer_.read() - t0;
    s.routels_last_ub = Some(ms.mipdata_.upper_bound);
}

/// The detection on the presolved model: the graph, the base point and (for a rerun) the
/// incumbent, or `None` after recording the decline (and the time) in the statistics.
fn read_presolved(
    ms: &mut HighsMipSolver,
    t0: f64,
    is_rerun: bool,
) -> Option<(Routing, Vec<f64>, Vec<f64>)> {
    if !is_rerun && gate::decline(ms, t0) {
        return None;
    }
    let view = ModelView::from_solver(ms);
    let g = match detect::detect(&view) {
        Ok(g) => g,
        Err(why) => {
            // a rerun's decline (the domain changed) does not mark the model declined; it
            // counts as a rerun and waits for the next incumbent
            if !is_rerun {
                ms.stats_.routels_declined = why;
            } else {
                rerun::declined(&mut ms.stats_, ms.mipdata_.upper_bound);
            }
            ms.stats_.routels_s += ms.timer_.read() - t0;
            return None;
        }
    };
    ms.stats_.routels_nodes = g.nn as i64;
    let base: Vec<f64> = (0..view.n)
        .map(|j| 0.0f64.clamp(view.dom_lower[j], view.dom_upper[j].max(view.dom_lower[j])))
        .collect();
    let inc = if is_rerun {
        view.inc.clone()
    } else {
        Vec::new()
    };
    Some((g, base, inc))
}

/// The MIP point of a routing solution: the arcs of its routes at one (each route on a vehicle
/// that has all its arcs when arcs are vehicle-indexed), the other arcs at zero, the resource
/// columns at their earliest values along each route (virtual resources have no column), the
/// fleet column at the route count, every other column at `base`. `None` when a route uses an
/// arc the model does not have, or no free vehicle has all the arcs of a route.
fn point(g: &Routing, base: &[f64], sol: &Sol) -> Option<Vec<f64>> {
    let mut x = base.to_vec();
    for &c in g.col.iter().chain(g.vcol.iter().flatten()) {
        if c != NONE {
            x[c] = 0.0;
        }
    }
    let mut res = g.rlo.clone();
    let mut k = 0;
    let mut taken = vec![false; g.vcol.iter().map(Vec::len).max().unwrap_or(0)];
    for r in sol.routes.iter().filter(|r| !r.is_empty()) {
        let arcs: Vec<usize> = std::iter::once(&0)
            .chain(r.iter())
            .zip(r.iter().chain(std::iter::once(&0)))
            .map(|(&i, &j)| i * g.nn + j)
            .collect();
        if g.vcol.is_empty() {
            for &a in &arcs {
                if g.col[a] == NONE {
                    return None;
                }
                x[g.col[a]] = 1.0;
            }
        } else {
            // vehicles are identical: the first free one that has every arc of the route
            let has = |t: usize| {
                arcs.iter()
                    .all(|&a| g.vcol[a].get(t).is_some_and(|&c| c != NONE))
            };
            let t = (0..taken.len()).find(|&t| !taken[t] && has(t))?;
            taken[t] = true;
            for &a in &arcs {
                x[g.vcol[a][t]] = 1.0;
            }
        }
        sisr::schedule(g, r, &mut res);
        k += 1;
    }
    for (i, &c) in g.rvar.iter().enumerate() {
        if c != NONE {
            x[c] = res[i];
        }
    }
    if let Some((col, off)) = g.fleet {
        x[col] = k as f64 - off;
    }
    Some(x)
}

/// Submits the point of a solution (`try_solution` checks bounds, integrality and rows); with
/// `lp`, a point it rejects goes to the LP over the continuous columns with the integers
/// fixed, as HiGHS's `tryRoundedPoint` does (`on_orig`: `point` is in the original model's space
/// and is mapped to the presolved one first). Returns whether `try_solution` accepted the point.
fn submit(
    ms: &mut HighsMipSolver,
    g: &Routing,
    base: &[f64],
    sol: &Sol,
    lp: bool,
    on_orig: bool,
) -> bool {
    let Some(x) = point(g, base, sol) else {
        return false;
    };
    // mip_route_ls_orig: the point is in the original space; map it as a user start is mapped
    let x = if on_orig {
        match orig::reduce(ms, &x) {
            Some(r) => r,
            None => {
                ms.stats_.routels_orig_unmapped += 1;
                return false;
            }
        }
    } else {
        x
    };
    let ub = ms.mipdata_.upper_bound;
    ms.stats_.routels_submitted += 1;
    let accepted = ms.try_solution(&x, kSolutionSourceRouteLs);
    ms.stats_.routels_orig_rejected += (on_orig && !accepted) as i64;
    if !accepted && lp {
        ms.stats_.routels_lp += 1;
        let _ = detach!(ms.mipdata_.heuristics, |h| {
            h.try_rounded_point(ms, 0, &x, kSolutionSourceRouteLs)
        });
    }
    if ms.mipdata_.upper_bound < ub {
        ms.stats_.routels_found += 1;
    }
    accepted
}

#[cfg(test)]
mod forms_tests;
#[cfg(test)]
mod tests;
