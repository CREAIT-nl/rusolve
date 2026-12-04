//! The class heuristics (routing, fixed-charge network design, set covering) and where they
//! run. Original to this port: no published source.
//!
//! With `mip_class_heur_first` (on by default) they run once before the root, right after the
//! trivial heuristics and before feasibility jump (`run_first`); with it off, after feasibility
//! jump and the other pre-root heuristics (`run_all`). A first call reads only the presolved
//! model and the global domain, builds its own start (the routing savings tour, the fixed-charge
//! slope-scaling LP, the covering greedy) and never reads the incumbent, so nothing it computes
//! depends on feasibility jump; each one takes its time share from the time left when it
//! starts. The incumbent only decides whether `try_solution` accepts a point. The calls after
//! the root (`route_ls_if_new`, the rerun) stay where they are: the routing call's first-run
//! test is its own call counter. In a root restart the pre-root sequence runs again: the hooks
//! are once-only (the routing rerun aside), so there `run_first` finds nothing new and
//! feasibility jump runs as by default.

use crate::mip::HighsMipSolver;

/// The three hooks, in the default order.
pub(crate) fn run_all(ms: &mut HighsMipSolver) {
    // rusolve mip_route_ls: routing heuristic on a two-index routing model
    crate::mip::route_ls::route_ls_if_new(ms);
    // rusolve mip_fcnd_ls: slope scaling on a fixed-charge model
    crate::mip::fcnd_ls::fcnd_ls_if_new(ms);
    // rusolve mip_cover_ls: greedy and its lanes on a set covering / partitioning model
    crate::mip::cover_ls::cover_ls_if_new(ms);
}

/// `mip_class_heur_first`: the hooks before feasibility jump. Returns whether they lowered the
/// incumbent objective (`upper_bound`), which `mip_class_heur_skip_fj` reads.
pub(crate) fn run_first(ms: &mut HighsMipSolver) -> bool {
    let ub = ms.mipdata_.upper_bound;
    run_all(ms);
    ms.mipdata_.upper_bound < ub
}
