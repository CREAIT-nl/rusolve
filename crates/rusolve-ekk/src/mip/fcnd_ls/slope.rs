//! Dynamic slope scaling: Kim and Pardalos, "A solution approach to the fixed charge network
//! flow problem using a dynamic slope scaling procedure", Operations Research Letters 24 (1999)
//! 195-203.
//!
//! The fixed cost `f` of a design is replaced by a linear cost `rho` per unit of its load (the
//! flow through it, `Design::load`), so the LP over the flows alone approximates the
//! fixed-charge cost. The first slope is `f / cap`, the cost per unit when the design is used
//! to capacity. After each LP the slope of a design that carries a load `phi > 0` becomes
//! `f / phi`, the cost per unit it would pay at that load; a design with no load keeps its
//! slope. A flow column in the load of design `d` with coefficient `a` gets the LP cost
//! `c + a * rho_d` (summed over the loads it is in). Each LP solution is a feasible flow; with
//! the designs it uses opened (`Run::offer`) it is a feasible MIP point. The procedure stops when
//! the slopes reach a fixed point (the paper's rule: the solution repeats), after `MAX_ITERS`
//! LPs, or after `STALL` LPs without a better point (ours, so that a cycle between two patterns
//! does not spend the budget).
//!
//! With `mip_fcnd_ls_relbudget` the loop also stops once its LPs have spent `REL_UNITS` times
//! the work of the first LP (`FlowLp::set_relative`), inside the absolute budget; `STALL` stays
//! as the stagnation stop. The rule is in `mod.rs`. That stop does not apply to the completion.
//!
//! Each LP differs from the previous one in its costs only, so `FlowLp::solve` re-solves it
//! from the previous basis with the primal simplex.
//!
//! At the end the best design pattern gets its cheapest flows (`Run::complete`: the LP with the
//! closed designs at zero and the true costs), which can only lower its cost and may close a
//! design the slope LP had used. When the work budget or the clock cuts that last LP, the stop
//! reason says so (`completion cut by work` or `by time`).

use super::flow::Solve;
use super::{Run, Sink};

/// LPs at most.
pub(crate) const MAX_ITERS: usize = 200;
/// Stop after this many LPs without a better point.
pub(crate) const STALL: usize = 20;
/// Relative change of a slope below which it counts as unchanged.
const SAME: f64 = 1e-9;

/// The reason a solve ended the procedure, for the report.
pub(crate) fn stop_reason(r: &Run, s: Solve) -> &'static str {
    match s {
        Solve::Optimal => "optimal",
        Solve::Infeasible => "infeasible LP",
        Solve::Failed => "LP failed",
        Solve::Stopped if r.lp.work_left() == 0 => "work",
        Solve::Stopped => "time",
    }
}

/// Runs dynamic slope scaling from the initial slopes `f / cap`.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    let fc = r.fc;
    // the loads each flow column is in: (design, coefficient)
    let mut by_col: Vec<Vec<(usize, f64)>> = vec![Vec::new(); fc.n];
    for (d, des) in fc.designs.iter().enumerate() {
        if des.fixed.is_some() {
            continue;
        }
        for &(c, a) in &des.load {
            by_col[c].push((d, a));
        }
    }
    let cols: Vec<usize> = (0..fc.n).filter(|&c| !by_col[c].is_empty()).collect();
    let mut rho: Vec<f64> = fc
        .designs
        .iter()
        .map(|d| {
            if d.fixed.is_some() {
                0.0
            } else {
                d.cost / d.cap
            }
        })
        .collect();
    let tol = 0.5 * fc.feastol;
    let mut prev: Option<Vec<bool>> = None;
    let mut since_best = 0;
    r.stop = "iteration cap";
    for _ in 0..MAX_ITERS {
        // `mip_fcnd_ls_relbudget`: the first LP's work is the unit of the budget
        if r.lp.soft_exhausted() {
            r.stop = "relative work";
            break;
        }
        let costs: Vec<f64> = cols
            .iter()
            .map(|&c| r.lp.true_cost(c) + by_col[c].iter().map(|&(d, a)| a * rho[d]).sum::<f64>())
            .collect();
        r.lp.set_costs(&cols, &costs);
        let s = r.lp.solve();
        if s != Solve::Optimal {
            r.stop = stop_reason(r, s);
            break;
        }
        r.slope_iters += 1;
        let x = r.lp.x().to_vec();
        let improved = r.offer(&x, sink);
        let mut moved = false;
        for (d, des) in fc.designs.iter().enumerate() {
            if des.fixed.is_some() {
                continue;
            }
            let phi = fc.load(d, &x);
            if phi > tol {
                let new = des.cost / phi;
                if (new - rho[d]).abs() > SAME * rho[d].abs().max(1.0) {
                    moved = true;
                }
                rho[d] = new;
            }
        }
        if !moved && prev.as_deref() == Some(&r.last_open[..]) {
            r.stop = "fixed point";
            break;
        }
        since_best = if improved { 0 } else { since_best + 1 };
        if since_best >= STALL {
            r.stop = "stall";
            break;
        }
        prev = Some(r.last_open.clone());
    }
    if let Some(open) = r.pool.first().map(|p| p.open.clone()) {
        let s = r.complete(&open, sink);
        // a completion the work or the clock cut is reported, not hidden behind the loop's stop
        if s == Solve::Stopped && !matches!(r.stop, "work" | "time") {
            r.stop = match stop_reason(r, s) {
                "work" => "completion cut by work",
                _ => "completion cut by time",
            };
        }
    }
}
