//! The flow LP: the model with every design column fixed (at one unless the domain fixes it at
//! zero), so each linking row is a capacity on its flows (`sum a x <= u + b`), solved by the
//! port's own simplex in a `Highs` instance that lives as long as the heuristic and keeps its
//! basis between solves.
//!
//! The design columns stay in the LP as fixed columns, so the LP's columns are the model's: a
//! lane closes a design by fixing it at zero, or scales its capacity by fixing it at a fraction
//! (`set_level`). When only costs changed since the last solve the basis is still primal
//! feasible and the solve uses the primal simplex; after a bound change it uses the dual simplex,
//! for which the old basis is still dual feasible.
//!
//! With `mip_fcnd_ls_cold` (`FlowLp::set_cold`) every solve after the first starts from scratch
//! instead, with the dual simplex, as the first one does. A slope-scaling LP differs from the
//! last one in its costs only, but every slope moves (to `f / load`), so the old basis is far
//! from the new optimum. On the large Canad C network design models (c53, c55, c61, c62: 620 000
//! to 820 000 nonzeros) a primal re-solve from that basis took 1 300 to 5 400 iterations at 1 000
//! to 2 300 iterations a second, against 2 300 to 2 700 iterations at 7 800 to 11 000 a second
//! for the first, cold dual solve, so the work cap ended slope scaling after 3 or 4 LPs and 9 to
//! 16 s of a 60 s limit. Cold dual solves cost 0.3 to 2.2 s each there, and the same cap reaches
//! 4 to 6 LPs and better patterns in 3 to 7 s (our measurement, not a published rule). The
//! dual simplex as the default LP method: Bixby, "Solving real-world linear programs: a decade
//! and more of progress", Operations Research 50 (2002) 3-15. On the models whose run reaches
//! the fixed point a warm re-solve takes fewer iterations (canad c57: 4 645 against 15 964;
//! capa 8000: 7 368 against 15 105) for the same patterns in about the same time, so there the
//! lever spends more of the work cap, and a run that ends just under the cap warm could be cut
//! cold. The lever also makes the solves after a bound change cold (the completion of the best
//! pattern, and the lanes of `mip_fcnd_ls_memory`, `_capscale` and `_polish`), where the old
//! basis stays dual feasible; it was measured with slope scaling and its completion only.
//!
//! Work is counted in simplex iterations (`iters`), against the budget given at construction:
//! a solve gets at most the iterations left as its iteration limit. The clock (`time_left`) is
//! only a backstop, passed to each solve as its time limit.

use crate::lp_data::highs_run::Highs;
use crate::mip::prod_ls::view::ModelView;
use crate::prelude::*;
use crate::simplex::simplex_const::{kSimplexStrategyDual, kSimplexStrategyPrimal};

use super::detect::Fcnd;

/// How a solve ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Solve {
    Optimal,
    Infeasible,
    /// The work budget or the clock ran out (before or during the solve).
    Stopped,
    /// Any other status (unbounded, numerical trouble).
    Failed,
}

/// A budget measured in units of the first solve's own work (`FlowLp::set_relative`).
#[derive(Clone, Copy, Debug)]
struct Rel {
    /// Units allowed to the slope-scaling loop.
    units: f64,
    /// Iterations of the first solve; 0 until it has run.
    first: i64,
}

pub(crate) struct FlowLp {
    h: Highs,
    pub n: usize,
    pub m: usize,
    /// The model's costs (the true costs), with the design columns' fixed costs.
    true_cost: Vec<f64>,
    /// The costs the LP holds now (the design columns hold zero).
    cost: Vec<f64>,
    /// The bounds the LP holds now.
    lower: Vec<f64>,
    upper: Vec<f64>,
    /// The bounds the LP was built with.
    lower0: Vec<f64>,
    upper0: Vec<f64>,
    bounds_changed: bool,
    solved_once: bool,
    /// `mip_fcnd_ls_cold`: every solve from scratch, by the dual simplex (`set_cold`).
    cold: bool,
    /// Simplex iterations of every solve so far (the work).
    pub iters: i64,
    /// Solves so far.
    pub solves: i64,
    budget: i64,
    /// Relative budget (`mip_fcnd_ls_relbudget`), see `set_relative`.
    rel: Option<Rel>,
    /// Seconds left to the heuristic's deadline (`None`: no clock).
    time_left: Option<Box<dyn Fn() -> f64>>,
    x: Vec<f64>,
    row_dual: Vec<f64>,
    col_dual: Vec<f64>,
    objective: f64,
}

impl FlowLp {
    /// The flow LP of `view` with the designs of `fc` fixed at one (at zero when the domain
    /// fixes them there) and cost zero; every other column with its domain bounds and cost.
    pub(crate) fn new(view: &ModelView, fc: &Fcnd, budget: f64) -> FlowLp {
        let (n, m) = (view.n, view.m);
        let mut lower = view.dom_lower.clone();
        let mut upper = view.dom_upper.clone();
        let mut cost = view.cost.clone();
        for d in &fc.designs {
            let v = if d.fixed == Some(false) { 0.0 } else { 1.0 };
            lower[d.col] = v;
            upper[d.col] = v;
            cost[d.col] = 0.0;
        }
        // row-wise view to column-wise LP
        let mut count = vec![0usize; n + 1];
        for &col in &view.ari {
            count[col + 1] += 1;
        }
        for j in 0..n {
            count[j + 1] += count[j];
        }
        let nnz = view.ari.len();
        let mut index = vec![0 as HighsInt; nnz];
        let mut value = vec![0.0; nnz];
        let mut next = count.clone();
        for r in 0..m {
            for k in view.ars[r]..view.ars[r + 1] {
                let col = view.ari[k];
                index[next[col]] = r as HighsInt;
                value[next[col]] = view.arv[k];
                next[col] += 1;
            }
        }
        let mut lp = HighsLp {
            num_col_: n as HighsInt,
            num_row_: m as HighsInt,
            col_cost_: cost.clone(),
            col_lower_: lower.clone(),
            col_upper_: upper.clone(),
            row_lower_: view.rlo.clone(),
            row_upper_: view.rup.clone(),
            ..HighsLp::default()
        };
        lp.a_matrix_.format_ = MatrixFormat::kColwise;
        lp.a_matrix_.num_col_ = n as HighsInt;
        lp.a_matrix_.num_row_ = m as HighsInt;
        lp.a_matrix_.start_ = count.iter().map(|&s| s as HighsInt).collect();
        lp.a_matrix_.index_ = index;
        lp.a_matrix_.value_ = value;
        let mut o = HighsOptions::default();
        o.output_flag = false;
        o.log_to_console = false;
        o.sync_log_options();
        o.threads = 1;
        o.presolve = kHighsOffString.to_string();
        o.solver = kSimplexString.to_string();
        o.parallel = kHighsOffString.to_string();
        let mut h = Highs::with_options(o);
        let _ = h.pass_model(lp);
        FlowLp {
            h,
            n,
            m,
            true_cost: view.cost.clone(),
            cost,
            lower0: lower.clone(),
            upper0: upper.clone(),
            lower,
            upper,
            bounds_changed: false,
            solved_once: false,
            cold: false,
            iters: 0,
            solves: 0,
            budget: budget.clamp(0.0, i64::MAX as f64 / 2.0) as i64,
            rel: None,
            time_left: None,
            x: Vec::new(),
            row_dual: Vec::new(),
            col_dual: Vec::new(),
            objective: f64::NAN,
        }
    }

    /// `mip_fcnd_ls_cold`: every later solve drops the basis and starts from scratch with the
    /// dual simplex, as the first solve does (the module header gives the measurements).
    pub(crate) fn set_cold(&mut self, on: bool) {
        self.cold = on;
    }

    /// Stops solves once `f` (seconds left to the deadline) is not positive, and passes it to
    /// every solve as its time limit.
    pub(crate) fn set_clock(&mut self, f: Box<dyn Fn() -> f64>) {
        self.time_left = Some(f);
    }

    /// The model's cost of column `j` (a design column's fixed cost).
    pub(crate) fn true_cost(&self, j: usize) -> f64 {
        self.true_cost[j]
    }

    /// The cost the LP holds for column `j`.
    pub(crate) fn cost(&self, j: usize) -> f64 {
        self.cost[j]
    }

    /// Sets the LP costs of the columns `cols` to `costs`; only the ones that change are sent.
    pub(crate) fn set_costs(&mut self, cols: &[usize], costs: &[f64]) {
        let mut set: Vec<HighsInt> = Vec::new();
        let mut val: Vec<f64> = Vec::new();
        for (&j, &cj) in cols.iter().zip(costs) {
            if self.cost[j] != cj {
                self.cost[j] = cj;
                set.push(j as HighsInt);
                val.push(cj);
            }
        }
        if !set.is_empty() {
            let _ = self
                .h
                .change_cols_cost_set(set.len() as HighsInt, &set, &val);
        }
    }

    /// Restores the true costs of every column except the design columns (which keep zero: the
    /// fixed costs are paid outside the LP).
    pub(crate) fn restore_costs(&mut self, fc: &Fcnd) {
        let cols: Vec<usize> = (0..self.n)
            .filter(|&j| fc.design_of[j] == super::detect::NONE)
            .collect();
        let costs: Vec<f64> = cols.iter().map(|&j| self.true_cost[j]).collect();
        self.set_costs(&cols, &costs);
    }

    /// Sets the bounds of column `j`.
    pub(crate) fn set_bounds(&mut self, j: usize, lo: f64, up: f64) {
        if self.lower[j] != lo || self.upper[j] != up {
            self.lower[j] = lo;
            self.upper[j] = up;
            self.bounds_changed = true;
            let _ = self.h.change_col_bounds(j as HighsInt, lo, up);
        }
    }

    /// Fixes design column `col` at `level` (0 closes it, 1 is its full capacity, a fraction
    /// scales the capacity of all its linking rows).
    pub(crate) fn set_level(&mut self, col: usize, level: f64) {
        self.set_bounds(col, level, level);
    }

    /// The bounds of column `j` as the LP holds them now.
    pub(crate) fn bounds(&self, j: usize) -> (f64, f64) {
        (self.lower[j], self.upper[j])
    }

    /// Every bound back to the one the LP was built with (every design open again).
    pub(crate) fn reset_bounds(&mut self) {
        for j in 0..self.n {
            let (lo, up) = (self.lower0[j], self.upper0[j]);
            self.set_bounds(j, lo, up);
        }
    }

    /// Switches to a budget relative to the first solve (`mip_fcnd_ls_relbudget`): the loop may
    /// spend `units` times the simplex iterations of the first solve, then `soft_exhausted`
    /// says so. The matrix is the same for every solve, so iterations times nonzeros, the work
    /// of a solve, differs between solves by its iterations alone; the nonzeros cancel against
    /// the first solve's. The budget given at construction stays the absolute cap; the soft stop
    /// is checked by the loop between solves only, so it never cuts a solve (nor the completion
    /// of the best pattern after the loop).
    pub(crate) fn set_relative(&mut self, units: f64) {
        self.rel = Some(Rel { units, first: 0 });
    }

    /// Iterations of the first solve under a relative budget (0 before it, or without one).
    pub(crate) fn first_iters(&self) -> i64 {
        self.rel.map_or(0, |r| r.first)
    }

    /// The relative budget, once the first solve has fixed its unit, is spent. Always false
    /// without a relative budget.
    pub(crate) fn soft_exhausted(&self) -> bool {
        self.rel
            .is_some_and(|r| r.first > 0 && self.iters as f64 >= r.units * r.first as f64)
    }

    /// Iterations left of the budget.
    pub(crate) fn work_left(&self) -> i64 {
        (self.budget - self.iters).max(0)
    }

    /// The budget is spent or the clock ran out.
    pub(crate) fn exhausted(&self) -> bool {
        self.work_left() == 0 || self.time_left.as_ref().is_some_and(|f| f() <= 0.0)
    }

    /// Solves the LP from the current basis.
    pub(crate) fn solve(&mut self) -> Solve {
        if self.exhausted() {
            return Solve::Stopped;
        }
        let limit = self.work_left().min(kHighsIInf as i64) as HighsInt;
        let _ = self
            .h
            .set_option_value_int("simplex_iteration_limit", limit);
        if self.cold && self.solved_once {
            // the model (costs, bounds) stays; the basis and the factorisation go
            let _ = self.h.clear_solver();
        }
        let strategy = if self.cold || !self.solved_once || self.bounds_changed {
            kSimplexStrategyDual
        } else {
            kSimplexStrategyPrimal
        };
        let _ = self.h.set_option_value_int("simplex_strategy", strategy);
        if let Some(f) = &self.time_left {
            // the instance's clock runs across solves: the limit is its reading plus the time left
            let limit = self.h.get_run_time() + f().max(1e-3);
            let _ = self.h.set_option_value_double("time_limit", limit);
        }
        let _ = self.h.optimize_lp();
        self.solves += 1;
        self.solved_once = true;
        self.bounds_changed = false;
        self.iters += i64::from(self.h.get_info().simplex_iteration_count.max(0));
        if let Some(r) = &mut self.rel {
            if r.first == 0 {
                r.first = self.iters.max(1);
            }
        }
        match self.h.get_model_status() {
            HighsModelStatus::kOptimal => {
                let s = self.h.get_solution();
                if s.col_value.len() != self.n {
                    return Solve::Failed;
                }
                self.x.clone_from(&s.col_value);
                self.row_dual.clone_from(&s.row_dual);
                self.col_dual.clone_from(&s.col_dual);
                self.objective = self.h.get_info().objective_function_value;
                Solve::Optimal
            }
            HighsModelStatus::kInfeasible => Solve::Infeasible,
            HighsModelStatus::kIterationLimit | HighsModelStatus::kTimeLimit => Solve::Stopped,
            _ => Solve::Failed,
        }
    }

    /// Seconds left to the heuristic's deadline (infinite without a clock).
    pub(crate) fn seconds_left(&self) -> f64 {
        self.time_left.as_ref().map_or(f64::INFINITY, |f| f())
    }

    /// The LP as the solver holds it now (column-wise, the model's columns and rows, no
    /// integrality), for a lane that builds a sub-problem of its own.
    pub(crate) fn lp(&self) -> &HighsLp {
        self.h.get_lp()
    }

    /// Column values of the last optimal solve.
    pub(crate) fn x(&self) -> &[f64] {
        &self.x
    }

    /// Row duals of the last optimal solve (the HiGHS sign convention).
    pub(crate) fn row_duals(&self) -> &[f64] {
        &self.row_dual
    }

    /// Reduced costs of the last optimal solve.
    pub(crate) fn col_duals(&self) -> &[f64] {
        &self.col_dual
    }

    /// LP objective (with the current costs) of the last optimal solve.
    pub(crate) fn objective(&self) -> f64 {
        self.objective
    }
}
