//! Recognises fixed-charge structure in the presolved matrix: binary *design* columns that
//! appear only in the objective (their fixed cost) and in *linking rows* over continuous
//! columns. The rules:
//!
//! - Every integer column (fixed by the domain or not) must have a domain inside `[0, 1]`, a
//!   non-negative cost, and at least one linking row. It is a design column.
//! - A row holding exactly one integer column is a linking row: one-sided, and in its `<=` form
//!   (a `>=` row is negated) `sum a_k x_k - u y <= b` with `u > 0` and every `x_k` continuous.
//!   The flow through the design is the activity above `b`: zero at most with `y = 0`, `u` at
//!   most with `y = 1`. As written, `b` is zero and every `a_k` positive; presolve's
//!   substitution of a flow column out of a doubleton equation (`x_1 = q - x_2`) moves a
//!   constant to the right-hand side and gives the other column a negative coefficient, so
//!   both are accepted.
//! - Every other row holds continuous columns only (flow conservation, demand, any side
//!   constraint on the flows).
//! - A row with two integer columns, a design column in an equality or two-sided row, a
//!   positive coefficient on the design column, a linking row with no continuous column, or a
//!   design column with a negative cost declines the model.
//!
//! This covers multicommodity capacitated fixed-charge network design (capacity rows
//! `sum_k x_ka - u_a y_a <= 0`, with or without the strong rows `x_ka - min(d_k, u_a) y_a <= 0`),
//! capacitated facility location with multi-sourcing (capacity rows `sum_j d_j x_ij - s_i y_i
//! <= 0` and `x_ij - y_i <= 0`), and uncapacitated or single-row variants of both. Lot sizing with
//! setup *times* puts the setup binaries into the shared capacity row of a period, next to the
//! other setups, and is declined by the two-integer rule.
//!
//! Detection is one pass over the rows, `O(nnz)`, and reads nothing but the view.

use crate::mip::prod_ls::view::ModelView;

pub(crate) const NONE: usize = usize::MAX;

/// A linking row in `<=` form: `sum ent.1 * x[ent.0] <= u * y[design] + b`.
#[derive(Clone, Debug)]
pub(crate) struct Link {
    pub design: usize,
    /// The model row.
    pub row: usize,
    pub ent: Vec<(usize, f64)>,
    pub u: f64,
    pub b: f64,
}

/// A design column and what the slope-scaling methods read off it.
#[derive(Clone, Debug)]
pub(crate) struct Design {
    /// The model column.
    pub col: usize,
    /// Fixed cost (the column's objective coefficient, `>= 0`).
    pub cost: f64,
    /// Indices into `Fcnd::links`.
    pub links: Vec<usize>,
    /// The flow through the design: the entries of its linking row with the most entries
    /// (the first such row), or, when every linking row of the design has one entry, all of
    /// them. Its activity `sum a x - load_b` is the quantity the fixed cost is spread over.
    pub load: Vec<(usize, f64)>,
    /// The right-hand side `b` of the load (summed over the one-entry rows).
    pub load_b: f64,
    /// Capacity of the flow through the design: `u` of that row, or the sum of the `u` of the
    /// one-entry rows.
    pub cap: f64,
    /// The domain fixes the column: `Some(value)`.
    pub fixed: Option<bool>,
}

/// The fixed-charge structure of a model.
#[derive(Debug)]
pub(crate) struct Fcnd {
    pub n: usize,
    pub designs: Vec<Design>,
    pub links: Vec<Link>,
    /// Design index of each column, `NONE` for continuous columns.
    pub design_of: Vec<usize>,
    /// Continuous columns.
    pub flows: usize,
    /// Rows with continuous columns only.
    pub other_rows: usize,
    /// The MIP's feasibility tolerance: a design is open when one of its linking rows has an
    /// activity above half of it.
    pub feastol: f64,
}

impl Fcnd {
    /// Whether design `d` must be open for the flows `x`: one of its linking rows has an
    /// activity above `b + feastol / 2` (with the design at zero that row would be violated by
    /// more than half the tolerance).
    pub(crate) fn needs_open(&self, d: usize, x: &[f64]) -> bool {
        let tol = 0.5 * self.feastol;
        self.designs[d].links.iter().any(|&l| {
            let link = &self.links[l];
            let act: f64 = link.ent.iter().map(|&(c, a)| a * x[c]).sum();
            act > link.b + tol
        })
    }

    /// The flow through design `d` under the flows `x`: the activity of its load above `b`.
    pub(crate) fn load(&self, d: usize, x: &[f64]) -> f64 {
        let des = &self.designs[d];
        des.load.iter().map(|&(c, a)| a * x[c]).sum::<f64>() - des.load_b
    }
}

/// Reads the fixed-charge structure, or says why the model does not have it.
pub(crate) fn detect(v: &ModelView) -> Result<Fcnd, &'static str> {
    let n = v.n;
    let mut design_of = vec![NONE; n];
    let mut designs: Vec<Design> = Vec::new();
    for j in 0..n {
        if !v.integer[j] {
            continue;
        }
        if v.dom_lower[j] < 0.0 || v.dom_upper[j] > 1.0 || v.dom_lower[j] > v.dom_upper[j] {
            return Err("an integer column is not binary");
        }
        if v.cost[j] < 0.0 {
            return Err("a design column has a negative cost");
        }
        design_of[j] = designs.len();
        designs.push(Design {
            col: j,
            cost: v.cost[j],
            links: Vec::new(),
            load: Vec::new(),
            load_b: 0.0,
            cap: 0.0,
            fixed: (v.dom_lower[j] == v.dom_upper[j]).then_some(v.dom_lower[j] > 0.5),
        });
    }
    if designs.is_empty() {
        return Err("no integer columns");
    }
    let mut links: Vec<Link> = Vec::new();
    let mut other_rows = 0;
    for r in 0..v.m {
        let (s, e) = (v.ars[r], v.ars[r + 1]);
        let mut y = NONE;
        let mut ay = 0.0;
        for k in s..e {
            let c = v.ari[k];
            if design_of[c] != NONE {
                if y != NONE {
                    return Err("a row holds two integer columns");
                }
                y = c;
                ay = v.arv[k];
            }
        }
        if y == NONE {
            other_rows += 1;
            continue;
        }
        // the <= form: sign 1 for `.. <= 0`, -1 for `.. >= 0`
        let (lo, up) = (v.rlo[r], v.rup[r]);
        let sign = match (lo.is_finite(), up.is_finite()) {
            (false, true) => 1.0,
            (true, false) => -1.0,
            _ => return Err("a design column is in an equality or two-sided row"),
        };
        let b = sign * if sign > 0.0 { up } else { lo };
        let u = -sign * ay;
        if u <= 0.0 {
            return Err("a linking row has a non-negative design coefficient");
        }
        let mut ent = Vec::with_capacity(e - s - 1);
        for k in s..e {
            let c = v.ari[k];
            if c != y {
                ent.push((c, sign * v.arv[k]));
            }
        }
        if ent.is_empty() {
            return Err("a linking row has no flow columns");
        }
        let d = design_of[y];
        designs[d].links.push(links.len());
        links.push(Link {
            design: d,
            row: r,
            ent,
            u,
            b,
        });
    }
    for d in &mut designs {
        if d.links.is_empty() {
            return Err("an integer column is in no linking row");
        }
        let widest = d
            .links
            .iter()
            .copied()
            .max_by_key(|&l| (links[l].ent.len(), std::cmp::Reverse(l)))
            .expect("a design has links");
        if links[widest].ent.len() > 1 {
            d.load = links[widest].ent.clone();
            d.load_b = links[widest].b;
            d.cap = links[widest].u;
        } else {
            for &l in &d.links {
                d.load.extend_from_slice(&links[l].ent);
                d.load_b += links[l].b;
                d.cap += links[l].u;
            }
        }
    }
    Ok(Fcnd {
        n,
        flows: n - designs.len(),
        designs,
        links,
        design_of,
        other_rows,
        feastol: v.feastol,
    })
}
