//! `mip_fcnd_ls_memory` (default off): slope scaling with Lagrangean perturbation and long-term
//! memory. Source: Crainic, Gendron and Hernu, "A slope scaling/Lagrangean perturbation heuristic
//! with long-term memory for multicommodity capacitated fixed-charge network design", Journal of
//! Heuristics 10 (2004) 525-545.
//!
//! It runs after `slope::run`, on the engine as slope scaling left it, and works in passes. A
//! pass is a slope-scaling loop (as in `slope.rs`: the fixed cost of a design becomes a linear
//! cost `rho` per unit of its load, the LP over the flows is solved, the slope of a loaded design
//! becomes `rho = f / load`) with two changes.
//!
//! Lagrangean perturbation. Relaxing the linking rows of a design with multipliers `lambda >= 0`
//! (the LP's duals of every linking row of the design, which the LP holds with the design open:
//! the capacity row and, when the model has them, the strong rows `x_k <= b_k y`) gives the
//! design a residual fixed cost `f - sum u lambda`, its LP reduced cost plus `f`: the part of
//! its fixed cost the capacity prices do not already pay for. The slope after an LP is `max(f - sum u lambda, FLOOR f) / load`. A
//! design the flows crowd (a high price on its capacity) looks cheap and keeps attracting flow;
//! a design with spare capacity keeps the full `f / load`. The floor keeps a slope positive.
//!
//! Long-term memory. Every LP's design pattern is recorded in a memory: per design, the weight of
//! the patterns that had it open (`Memory`). A pattern weighs `exp(-WEIGHT_RATE (obj / best - 1))`
//! with `best` the best objective known when it is recorded, so the memory is cost-weighted: good
//! patterns count more. The frequency `F` of a design is its share of the total weight. Two kinds
//! of pass restart from the initial slopes `f / cap` scaled by the memory: intensification
//! multiplies the slope of a design by `1 - INTENSIFY F`, drawing the flows to the designs the
//! good patterns open; diversification multiplies it by `1 + DIVERSIFY (2 F - 1)`, pushing them
//! away from the frequent designs and towards the rare ones. The run is one perturbation pass,
//! then cycles of intensification and diversification, until `IDLE_CYCLES` cycles bring no better
//! point, `MAX_CYCLES` cycles have run, or the budget is spent.
//!
//! The paper's parameters are not reproduced here: the constants below are our own choices of the
//! same mechanisms (frequency and cost-weighted memory, intensify then diversify), set to keep a
//! pass short enough that several cycles fit in the work budget. Every LP's flows go through
//! `Run::offer`; when the phase found a better pattern than slope scaling, it gets its cheapest
//! flows (`Run::complete`) at the end (slope scaling already completed its own best). The run
//! reads no random numbers, so the work budget alone decides the result.

use super::flow::Solve;
use super::slope::stop_reason;
use super::{Run, Sink};

/// LPs of the first (perturbation) pass at most.
const PERTURB_ITERS: usize = 60;
/// LPs of an intensification or diversification pass at most.
const PHASE_ITERS: usize = 30;
/// A pass stops after this many LPs without a better point.
const STALL: usize = 8;
/// Cycles (intensification, then diversification) at most.
const MAX_CYCLES: usize = 8;
/// Stop after this many cycles without a better point.
const IDLE_CYCLES: usize = 2;
/// The residual fixed cost of a design is at least this share of its fixed cost.
const FLOOR: f64 = 0.05;
/// Decay of a pattern's weight with its excess over the best objective.
const WEIGHT_RATE: f64 = 10.0;
/// Intensification: the slope of a design with frequency `F` is scaled by `1 - INTENSIFY F`.
const INTENSIFY: f64 = 0.5;
/// Diversification: the slope is scaled by `1 + DIVERSIFY (2 F - 1)`.
const DIVERSIFY: f64 = 0.5;
/// Relative change of a slope below which it counts as unchanged.
const SAME: f64 = 1e-9;

/// Cost-weighted frequency of the designs in the patterns seen.
struct Memory {
    w: Vec<f64>,
    total: f64,
}

impl Memory {
    fn new(nd: usize) -> Memory {
        Memory {
            w: vec![0.0; nd],
            total: 0.0,
        }
    }

    /// Records a pattern of objective `obj` when the best known is `best`.
    fn add(&mut self, open: &[bool], obj: f64, best: f64) {
        let rel = if best.is_finite() && best.abs() > 0.0 {
            ((obj - best) / best.abs()).max(0.0)
        } else {
            0.0
        };
        let wt = (-WEIGHT_RATE * rel).exp();
        self.total += wt;
        for (w, &o) in self.w.iter_mut().zip(open) {
            if o {
                *w += wt;
            }
        }
    }

    /// The share of the weight that had design `d` open (0 with an empty memory).
    fn freq(&self, d: usize) -> f64 {
        if self.total > 0.0 {
            self.w[d] / self.total
        } else {
            0.0
        }
    }
}

/// What a pass reads of the structure, built once.
struct Ctx {
    /// The loads each flow column is in: (design, coefficient).
    by_col: Vec<Vec<(usize, f64)>>,
    /// Flow columns in a load.
    cols: Vec<usize>,
    /// Per design, its linking rows, whose duals price its capacity: (model row, `u`, row is
    /// `<=`).
    price: Vec<Vec<(usize, f64, bool)>>,
}

impl Ctx {
    fn new(r: &Run) -> Ctx {
        let fc = r.fc;
        let mut by_col: Vec<Vec<(usize, f64)>> = vec![Vec::new(); fc.n];
        for (d, des) in fc.designs.iter().enumerate() {
            if des.fixed.is_some() {
                continue;
            }
            for &(c, a) in &des.load {
                by_col[c].push((d, a));
            }
        }
        let cols = (0..fc.n).filter(|&c| !by_col[c].is_empty()).collect();
        let row_up = &r.lp.lp().row_upper_;
        let price = fc
            .designs
            .iter()
            .map(|des| {
                // every linking row: the Lagrangean relaxation of the design's linking rows
                des.links
                    .iter()
                    .map(|&l| {
                        let link = &fc.links[l];
                        (link.row, link.u, row_up[link.row].is_finite())
                    })
                    .collect()
            })
            .collect();
        Ctx {
            by_col,
            cols,
            price,
        }
    }

    /// The perturbed slope of design `d` at load `phi`: its residual fixed cost over the load.
    fn slope(&self, r: &Run, d: usize, phi: f64) -> f64 {
        let f = r.fc.designs[d].cost;
        let duals = r.lp.row_duals();
        // lambda >= 0 in the `<=` form of the row
        let paid: f64 = self.price[d]
            .iter()
            .map(|&(row, u, le)| u * (if le { -duals[row] } else { duals[row] }).max(0.0))
            .sum();
        (f - paid).max(FLOOR * f) / phi
    }
}

/// One slope-scaling pass from the slopes `rho` (updated in place): at most `iters` LPs, each
/// offered and recorded in the memory. `Some(s)` when a solve did not end optimal (the whole
/// run stops); `None` otherwise.
fn pass(
    r: &mut Run,
    sink: &mut Sink,
    ctx: &Ctx,
    mem: &mut Memory,
    rho: &mut [f64],
    iters: usize,
) -> Option<Solve> {
    let fc = r.fc;
    let tol = 0.5 * fc.feastol;
    let mut prev: Option<Vec<bool>> = None;
    let mut since_best = 0;
    for _ in 0..iters {
        let costs: Vec<f64> = ctx
            .cols
            .iter()
            .map(|&c| {
                r.lp.true_cost(c) + ctx.by_col[c].iter().map(|&(d, a)| a * rho[d]).sum::<f64>()
            })
            .collect();
        r.lp.set_costs(&ctx.cols, &costs);
        let s = r.lp.solve();
        if s != Solve::Optimal {
            return Some(s);
        }
        r.slope_iters += 1;
        let x = r.lp.x().to_vec();
        let p = r.pattern(&x);
        mem.add(&p.open, p.obj, r.best_obj().min(p.obj));
        let improved = r.offer(&x, sink);
        let mut moved = false;
        for (d, des) in fc.designs.iter().enumerate() {
            if des.fixed.is_some() {
                continue;
            }
            let phi = fc.load(d, &x);
            if phi > tol {
                let new = ctx.slope(r, d, phi);
                if (new - rho[d]).abs() > SAME * rho[d].abs().max(1.0) {
                    moved = true;
                }
                rho[d] = new;
            }
        }
        if !moved && prev.as_deref() == Some(&r.last_open[..]) {
            break;
        }
        since_best = if improved { 0 } else { since_best + 1 };
        if since_best >= STALL {
            break;
        }
        prev = Some(r.last_open.clone());
    }
    None
}

/// Runs the perturbation pass and the intensification / diversification cycles.
pub(crate) fn run(r: &mut Run, sink: &mut Sink) {
    let fc = r.fc;
    let ctx = Ctx::new(r);
    let mut mem = Memory::new(fc.designs.len());
    let best = r.best_obj();
    // slope scaling completed its best pattern already
    let completed: Option<Vec<bool>> = r.pool.first().map(|p| p.open.clone());
    for p in &r.pool {
        mem.add(&p.open, p.obj, best);
    }
    let rho0: Vec<f64> = fc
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
    r.stop = "cycle cap";
    let mut rho = rho0.clone();
    let mut failed = pass(r, sink, &ctx, &mut mem, &mut rho, PERTURB_ITERS);
    let mut idle = 0;
    'cycles: for _ in 0..MAX_CYCLES {
        if failed.is_some() {
            break;
        }
        let before = r.best_obj();
        for scale in [intensify as fn(f64) -> f64, diversify] {
            if r.lp.exhausted() {
                r.stop = if r.lp.work_left() == 0 {
                    "work"
                } else {
                    "time"
                };
                break 'cycles;
            }
            let mut rho: Vec<f64> = rho0
                .iter()
                .enumerate()
                .map(|(d, &s)| s * scale(mem.freq(d)))
                .collect();
            failed = pass(r, sink, &ctx, &mut mem, &mut rho, PHASE_ITERS);
            if failed.is_some() {
                break 'cycles;
            }
        }
        idle = if r.best_obj() < before - 1e-9 * before.abs().max(1.0) {
            0
        } else {
            idle + 1
        };
        if idle >= IDLE_CYCLES {
            r.stop = "stall";
            break;
        }
    }
    if let Some(s) = failed {
        r.stop = stop_reason(r, s);
    }
    r.lp.restore_costs(fc);
    let best_open = r.pool.first().map(|p| p.open.clone());
    if let Some(open) = best_open.filter(|o| completed.as_ref() != Some(o)) {
        r.complete(&open, sink);
    }
}

/// Intensification: designs the good patterns open get cheaper.
fn intensify(freq: f64) -> f64 {
    1.0 - INTENSIFY * freq
}

/// Diversification: frequent designs get dearer, rare ones cheaper.
fn diversify(freq: f64) -> f64 {
    (1.0 + DIVERSIFY * (2.0 * freq - 1.0)).max(0.1)
}

#[cfg(test)]
mod tests {
    use super::super::detect;
    use super::super::flow::FlowLp;
    use super::super::flow::Solve;
    use super::super::tests::{cfl, fcnf6, feasible, lotsizing, mcnd4, objective, optimum};
    use super::super::{Cfg, Run, methods};
    use crate::mip::prod_ls::test_util::Mb;
    use crate::mip::prod_ls::view::ModelView;

    /// What a run left: the points (flows and objective) in submission order, the stop, the
    /// LPs of the slope loops, the simplex iterations and solves of the flow LP, and whether
    /// the flow LP is back to its true costs and original bounds.
    struct Out {
        pts: Vec<(Vec<f64>, f64)>,
        stop: &'static str,
        iters: i64,
        lp_iters: i64,
        lp_solves: i64,
        clean: bool,
    }

    /// Slope scaling then the memory phase; every submitted point is checked against every row
    /// and bound.
    fn memory_out(v: &ModelView, work: f64) -> Out {
        let fc = detect::detect(v).expect("admitted");
        let lp = FlowLp::new(v, &fc, work);
        let fresh = FlowLp::new(v, &fc, work);
        let mut r = Run::new(&fc, lp, 1);
        let mut pts: Vec<(Vec<f64>, f64)> = Vec::new();
        let mut sink = |x: &[f64], obj: f64| {
            feasible(v, x).unwrap();
            let o = objective(v, x);
            assert!((o - obj).abs() < 1e-6 * o.abs().max(1.0), "{o} {obj}");
            pts.push((x.to_vec(), obj));
            true
        };
        let cfg = Cfg {
            on: true,
            work,
            memory: true,
            ..Cfg::default()
        };
        methods(&mut r, &cfg, &mut sink);
        let clean =
            (0..v.n).all(|j| r.lp.bounds(j) == fresh.bounds(j) && r.lp.cost(j) == fresh.cost(j));
        Out {
            pts,
            stop: r.stop,
            iters: r.slope_iters,
            lp_iters: r.lp.iters,
            lp_solves: r.lp.solves,
            clean,
        }
    }

    /// `memory_out` as (points, stop, LPs of the slope loops).
    fn memory_run(v: &ModelView, work: f64) -> (Vec<(Vec<f64>, f64)>, &'static str, i64) {
        let o = memory_out(v, work);
        (o.pts, o.stop, o.iters)
    }

    #[test]
    fn memory_finds_the_enumerated_optimum_and_breaks_no_row() {
        let v = fcnf6();
        let opt = optimum(&v);
        let (pts, stop, _) = memory_run(&v, 1e6);
        let best = pts.last().expect("a point").1;
        assert!((best - opt).abs() < 1e-6, "{best} vs {opt}, stop {stop}");
        for (x, obj) in &pts {
            assert!(*obj >= opt - 1e-6, "{obj} below the optimum {opt}");
            feasible(&v, x).unwrap();
        }
    }

    #[test]
    fn memory_is_near_optimal_on_the_other_models() {
        for (v, tol) in [
            (mcnd4(false), 1.10),
            (mcnd4(true), 1.10),
            (
                cfl(
                    &[100.0, 80.0, 120.0, 90.0],
                    &[30.0, 25.0, 40.0, 20.0],
                    &[8.0, 12.0, 6.0, 10.0, 9.0],
                    &(0..4)
                        .map(|i| {
                            (0..5)
                                .map(|j| 10.0 + ((3 * i + 7 * j) % 11) as f64 * 4.0)
                                .collect()
                        })
                        .collect::<Vec<Vec<f64>>>(),
                ),
                1.10,
            ),
            (lotsizing(2, 6, false), 1.25),
        ] {
            let opt = optimum(&v);
            let (pts, stop, _) = memory_run(&v, 1e6);
            let best = pts.last().expect("a point").1;
            assert!(best >= opt - 1e-6);
            assert!(best <= tol * opt, "{best} vs {opt}, stop {stop}");
        }
    }

    #[test]
    fn memory_never_worsens_slope_scaling_and_is_deterministic() {
        let v = mcnd4(false);
        let (a, stop_a, it_a) = memory_run(&v, 1e6);
        let (b, stop_b, it_b) = memory_run(&v, 1e6);
        assert_eq!((stop_a, it_a), (stop_b, it_b));
        assert_eq!(a.len(), b.len());
        for (p, q) in a.iter().zip(&b) {
            assert_eq!(p.1, q.1);
            assert_eq!(p.0, q.0);
        }
        // the phase ran: more LPs than slope scaling alone
        let fc = detect::detect(&v).unwrap();
        let lp = FlowLp::new(&v, &fc, 1e6);
        let mut r = Run::new(&fc, lp, 1);
        let mut sink = |_: &[f64], _: f64| true;
        super::super::slope::run(&mut r, &mut sink);
        assert!(it_a > r.slope_iters, "{it_a} vs {}", r.slope_iters);
        assert!(a.last().unwrap().1 <= r.best_obj() + 1e-9);
    }

    /// The budget runs out inside the memory phase (slope scaling alone fits in it): the phase
    /// stops on the work, spends no iteration past the budget, and leaves the LP clean.
    #[test]
    fn memory_stops_on_a_small_budget_without_a_bad_point() {
        // `mcnd4` re-solves its slope LPs in no simplex iteration at all; lot sizing needs some
        let v = lotsizing(2, 6, false);
        let fc = detect::detect(&v).unwrap();
        let mut r = Run::new(&fc, FlowLp::new(&v, &fc, 1e6), 1);
        let mut none = |_: &[f64], _: f64| true;
        super::super::slope::run(&mut r, &mut none);
        let slope_work = r.lp.iters;
        // the same run with a large budget: the phase needs more than slope scaling's work, so
        // a budget halfway between ends inside the phase (the run is deterministic)
        let full = memory_out(&v, 1e6).lp_iters;
        assert!(full > slope_work + 1, "{full} vs {slope_work}");
        let budget = slope_work + (full - slope_work) / 2;
        let o = memory_out(&v, budget as f64);
        assert_eq!(
            o.stop, "work",
            "budget {budget}, slope {slope_work}, full {full}"
        );
        assert!(o.lp_iters <= budget, "{} > {budget}", o.lp_iters);
        assert!(o.clean);
        for (_, obj) in &o.pts {
            assert!(obj.is_finite());
        }
    }

    /// Regression: with no better pattern from the memory phase, the best pattern is not
    /// completed a second time (slope scaling completed it); the LP is left clean.
    #[test]
    fn memory_does_not_complete_the_same_pattern_twice() {
        // slope scaling alone reaches the optimum of `fcnf6`, so the phase cannot improve
        let o = memory_out(&fcnf6(), 1e6);
        assert!(o.clean);
        // one solve per slope LP, plus slope scaling's one completion
        assert_eq!(o.lp_solves, o.iters + 1);
    }

    /// Regression: the residual fixed cost subtracts the duals of every linking row of the
    /// design, the narrow ones too, so it is `f` plus the design column's LP reduced cost.
    /// The model: `x1 + x2 = 5`, `x1 + x2 - 10 y <= 0`, `x1 - 3 y <= 0`, `x1` cheaper by 4.
    /// The LP sends 3 through `x1` (the narrow row binds, dual 4) and 2 through `x2`; the
    /// residual is `20 - 3 * 4 = 8` over the load 5.
    #[test]
    fn residual_prices_every_linking_row() {
        let mut b = Mb::new();
        let y = b.bin(20.0);
        let x1 = b.col(1.0, 0.0, f64::INFINITY, false);
        let x2 = b.col(5.0, 0.0, f64::INFINITY, false);
        b.row(&[(x1, 1.0), (x2, 1.0)], 5.0, 5.0);
        b.row(&[(x1, 1.0), (x2, 1.0), (y, -10.0)], -f64::INFINITY, 0.0);
        b.row(&[(x1, 1.0), (y, -3.0)], -f64::INFINITY, 0.0);
        let v = b.view();
        let fc = detect::detect(&v).expect("admitted");
        let mut r = Run::new(&fc, FlowLp::new(&v, &fc, 1e6), 1);
        let ctx = super::Ctx::new(&r);
        assert_eq!(r.lp.solve(), Solve::Optimal);
        let x = r.lp.x().to_vec();
        assert!((x[x1] - 3.0).abs() < 1e-9 && (x[x2] - 2.0).abs() < 1e-9);
        let phi = fc.load(0, &x);
        let slope = ctx.slope(&r, 0, phi);
        assert!((slope - 8.0 / 5.0).abs() < 1e-9, "{slope}");
        let reduced = 20.0 + r.lp.col_duals()[y];
        assert!(
            (slope - reduced / phi).abs() < 1e-9,
            "{slope} vs {}",
            reduced / phi
        );
    }
}
