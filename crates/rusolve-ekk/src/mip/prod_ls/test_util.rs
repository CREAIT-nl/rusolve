//! Model builders for the unit tests of this directory: tiny generalised assignment,
//! bin-packing, quadratic multiple knapsack (products) and pair-reward models, as `ModelView`s.

use super::Cfg;
use super::search::Walk;
use super::state::State;
use super::view::ModelView;
use crate::util::highs_random::HighsRandom;

/// A model under construction: columns, then rows `lo <= sum a x <= up`.
pub(crate) struct Mb {
    cost: Vec<f64>,
    lo: Vec<f64>,
    up: Vec<f64>,
    integer: Vec<bool>,
    rows: Vec<(Vec<(usize, f64)>, f64, f64)>,
}

impl Mb {
    pub(crate) fn new() -> Mb {
        Mb {
            cost: vec![],
            lo: vec![],
            up: vec![],
            integer: vec![],
            rows: vec![],
        }
    }

    pub(crate) fn col(&mut self, cost: f64, lo: f64, up: f64, integer: bool) -> usize {
        self.cost.push(cost);
        self.lo.push(lo);
        self.up.push(up);
        self.integer.push(integer);
        self.cost.len() - 1
    }

    pub(crate) fn bin(&mut self, cost: f64) -> usize {
        self.col(cost, 0.0, 1.0, true)
    }

    pub(crate) fn row(&mut self, e: &[(usize, f64)], lo: f64, up: f64) {
        self.rows.push((e.to_vec(), lo, up));
    }

    pub(crate) fn view(&self) -> ModelView {
        let (n, m) = (self.cost.len(), self.rows.len());
        let (mut ars, mut ari, mut arv) = (vec![0], vec![], vec![]);
        for (e, _, _) in &self.rows {
            for &(c, a) in e {
                ari.push(c);
                arv.push(a);
            }
            ars.push(ari.len());
        }
        ModelView {
            n,
            m,
            ars,
            ari,
            arv,
            rlo: self.rows.iter().map(|r| r.1).collect(),
            rup: self.rows.iter().map(|r| r.2).collect(),
            cost: self.cost.clone(),
            col_lower: self.lo.clone(),
            col_upper: self.up.clone(),
            dom_lower: self.lo.clone(),
            dom_upper: self.up.clone(),
            integer: self.integer.clone(),
            inc: vec![],
            lp: vec![],
            feastol: 1e-6,
        }
    }
}

/// Generalised assignment: `cost[i][a]` and `weight[i][a]` of item i on agent a, capacities
/// `cap[a]`. Column of (i, a) is `i * agents + a`.
pub(crate) fn gap(cost: &[Vec<f64>], weight: &[Vec<f64>], cap: &[f64]) -> ModelView {
    let (items, agents) = (cost.len(), cap.len());
    let mut b = Mb::new();
    for i in 0..items {
        for a in 0..agents {
            b.bin(cost[i][a]);
        }
    }
    for i in 0..items {
        let e: Vec<_> = (0..agents).map(|a| (i * agents + a, 1.0)).collect();
        b.row(&e, 1.0, 1.0);
    }
    for a in 0..agents {
        let e: Vec<_> = (0..items).map(|i| (i * agents + a, weight[i][a])).collect();
        b.row(&e, f64::NEG_INFINITY, cap[a]);
    }
    b.view()
}

/// Bin packing in assignment form: `x_ij` at `i * bins + j` (cost 0), `y_j` at
/// `items * bins + j` (cost 1), rows `sum_j x_ij = 1` and `sum_i w_i x_ij - C y_j <= 0`.
pub(super) fn binpack(weights: &[f64], bins: usize, cap: f64) -> ModelView {
    let items = weights.len();
    let mut b = Mb::new();
    for _ in 0..items * bins {
        b.bin(0.0);
    }
    for _ in 0..bins {
        b.bin(1.0);
    }
    for i in 0..items {
        let e: Vec<_> = (0..bins).map(|j| (i * bins + j, 1.0)).collect();
        b.row(&e, 1.0, 1.0);
    }
    for j in 0..bins {
        let mut e: Vec<_> = (0..items).map(|i| (i * bins + j, weights[i])).collect();
        e.push((items * bins + j, -cap));
        b.row(&e, f64::NEG_INFINITY, 0.0);
    }
    b.view()
}

/// Pair rewards: items choose one slot each (`y` at `i * slots + s`, cost `cost[i][s]`), slots
/// have a weight capacity, and each `(i, s, k, t, reward)` earns `reward` when both choices are
/// made, through a product column `x <= y_is`, `x <= y_kt` with cost `-reward`.
pub(super) fn qmkp(
    cost: &[Vec<f64>],
    weight: &[f64],
    cap: f64,
    pairs: &[(usize, usize, usize, usize, f64)],
) -> ModelView {
    let (items, slots) = (cost.len(), cost[0].len());
    let mut b = Mb::new();
    for i in 0..items {
        for s in 0..slots {
            b.bin(cost[i][s]);
        }
    }
    for i in 0..items {
        let e: Vec<_> = (0..slots).map(|s| (i * slots + s, 1.0)).collect();
        b.row(&e, 1.0, 1.0);
    }
    for s in 0..slots {
        let e: Vec<_> = (0..items).map(|i| (i * slots + s, weight[i])).collect();
        b.row(&e, f64::NEG_INFINITY, cap);
    }
    for &(i, s, k, t, r) in pairs {
        let x = b.col(-r, 0.0, 1.0, false);
        b.row(&[(x, 1.0), (i * slots + s, -1.0)], f64::NEG_INFINITY, 0.0);
        b.row(&[(x, 1.0), (k * slots + t, -1.0)], f64::NEG_INFINITY, 0.0);
    }
    b.view()
}

/// A fixed pair-reward model: 6 items, 3 slots, weights 2-4, capacity 8, a dozen pairs.
pub(super) fn pair_rewards() -> ModelView {
    let cost: Vec<Vec<f64>> = (0..6)
        .map(|i| (0..3).map(|s| 1.0 + ((i * 3 + s) % 4) as f64).collect())
        .collect();
    let weight = [2.0, 3.0, 4.0, 2.0, 3.0, 4.0];
    let mut pairs = vec![];
    for i in 0..6 {
        for k in i + 1..6 {
            pairs.push((
                i,
                (i + k) % 3,
                k,
                (i * k + 1) % 3,
                2.0 + ((i + 2 * k) % 5) as f64,
            ));
        }
    }
    qmkp(&cost, &weight, 8.0, &pairs)
}

impl State {
    /// A state from `view` as the engine builds it with `mip_assign_ls` on (and construction,
    /// so an empty incumbent is a valid start).
    pub(super) fn for_test(view: &ModelView) -> State {
        let cfg = Cfg {
            assign_ls: true,
            construct: true,
            ..Cfg::default()
        };
        State::build(view, &cfg).expect("test model is admitted")
    }
}

impl Walk {
    pub(super) fn for_test(view: &ModelView, cfg: Cfg, seed: u32) -> Walk {
        let st = State::build(view, &cfg).expect("test model is admitted");
        Walk::new(st, cfg, HighsRandom::new(seed), view.lp.clone(), 10_000_000)
    }
}

/// A bin-packing state at the all-zero point (every item unassigned).
pub(super) fn tiny_binpack_state(weights: &[f64], bins: usize, cap: f64, penalty: bool) -> State {
    let cfg = Cfg {
        assign_ls: true,
        construct: true,
        penalty,
        ..Cfg::default()
    };
    State::build(&binpack(weights, bins, cap), &cfg).expect("bin packing is admitted")
}
