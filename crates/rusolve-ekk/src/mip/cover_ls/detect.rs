//! The instance the methods search: the model's rows that bind (cover, partition and packing
//! rows, each as a range `lo <= sum x <= up` over its columns), the row/column incidence both
//! ways, the costs and the domain fixings. `detect` applies the rules of `gate.rs` (the header
//! there lists them) to the `ModelView` and builds the instance in `O(n + nnz)`.
//!
//! Columns keep the model's indices, so a state of the search is a point of the model as it is.
//! Free rows (`[0, len]`) are left out: no 0/1 point can violate them.

use super::gate::{self, Kind};
use crate::mip::prod_ls::view::ModelView;

/// The covering structure of a model.
#[derive(Debug)]
pub(crate) struct Cover {
    /// Model columns (every one binary).
    pub n: usize,
    /// Rows kept (cover, partition and packing rows).
    pub m: usize,
    /// Model row of each kept row.
    pub row_of: Vec<usize>,
    pub kind: Vec<Kind>,
    /// Per kept row: the count of chosen columns must lie in `lo..=up` (`up` is `u32::MAX` for
    /// a cover row, `lo` is 0 for a packing row).
    pub lo: Vec<u32>,
    pub up: Vec<u32>,
    /// Row to columns: the columns of kept row `i` are `ri[rs[i]..rs[i + 1]]`.
    pub rs: Vec<usize>,
    pub ri: Vec<usize>,
    /// Column to kept rows: the rows of column `j` are `ci[cs[j]..cs[j + 1]]`.
    pub cs: Vec<usize>,
    pub ci: Vec<usize>,
    /// Objective coefficients (the model minimises; free columns have `cost >= 0`).
    pub cost: Vec<f64>,
    /// `Some(v)` when the global domain fixes the column at `v`.
    pub fixed: Vec<Option<bool>>,
    pub cover_rows: usize,
    pub part_rows: usize,
    pub pack_rows: usize,
    /// Columns the domain does not fix.
    pub free_cols: usize,
}

impl Cover {
    /// Columns of kept row `i`.
    #[inline]
    pub(crate) fn row(&self, i: usize) -> &[usize] {
        &self.ri[self.rs[i]..self.rs[i + 1]]
    }

    /// Kept rows of column `j`.
    #[inline]
    pub(crate) fn col(&self, j: usize) -> &[usize] {
        &self.ci[self.cs[j]..self.cs[j + 1]]
    }

    /// Violation of kept row `i` when `c` of its columns are chosen: the shortfall below `lo`
    /// plus the excess above `up`.
    #[inline]
    pub(crate) fn viol(&self, i: usize, c: u32) -> u32 {
        self.lo[i].saturating_sub(c) + c.saturating_sub(self.up[i])
    }

    /// Entries of the kept rows.
    pub(crate) fn nnz(&self) -> usize {
        self.ri.len()
    }
}

/// Reads the covering structure, or says why the model does not have it (the reasons of
/// `gate::check`).
pub(crate) fn detect(v: &ModelView, maximise: bool) -> Result<Cover, &'static str> {
    detect_with(v, maximise, false)
}

/// `detect`, with `negcost` (`mip_cover_ls_negcost`): a free column with a negative cost that
/// no partition or packing row holds (`gate::forced_one`) is fixed at one, so every state
/// starts with it chosen, no method flips it, and the rows count it.
pub(crate) fn detect_with(
    v: &ModelView,
    maximise: bool,
    negcost: bool,
) -> Result<Cover, &'static str> {
    if let Some(why) = gate::check_with(v, maximise, negcost) {
        return Err(why);
    }
    let n = v.n;
    let mut fixed = Vec::with_capacity(n);
    for j in 0..n {
        fixed.push(gate::column(v, j)?);
    }
    if negcost && (0..n).any(|j| fixed[j].is_none() && v.cost[j] < 0.0) {
        for j in gate::forced_one(v)? {
            fixed[j] = Some(true);
        }
    }
    let (mut row_of, mut kind, mut lo, mut up) = (vec![], vec![], vec![], vec![]);
    let (mut rs, mut ri) = (vec![0usize], vec![]);
    let (mut cover_rows, mut part_rows, mut pack_rows) = (0, 0, 0);
    for r in 0..v.m {
        let (k, _) = gate::row(v, r)?;
        let (l, u) = match k {
            Kind::Free => continue,
            Kind::Cover(b) => {
                cover_rows += 1;
                (b, u32::MAX)
            }
            Kind::Partition => {
                part_rows += 1;
                (1, 1)
            }
            Kind::Packing => {
                pack_rows += 1;
                (0, 1)
            }
        };
        row_of.push(r);
        kind.push(k);
        lo.push(l);
        up.push(u);
        ri.extend_from_slice(&v.ari[v.ars[r]..v.ars[r + 1]]);
        rs.push(ri.len());
    }
    let m = row_of.len();
    // the transpose
    let mut cs = vec![0usize; n + 1];
    for &j in &ri {
        cs[j + 1] += 1;
    }
    for j in 0..n {
        cs[j + 1] += cs[j];
    }
    let mut ci = vec![0usize; ri.len()];
    let mut next = cs.clone();
    for i in 0..m {
        for &j in &ri[rs[i]..rs[i + 1]] {
            ci[next[j]] = i;
            next[j] += 1;
        }
    }
    let free_cols = fixed.iter().filter(|f| f.is_none()).count();
    Ok(Cover {
        n,
        m,
        row_of,
        kind,
        lo,
        up,
        rs,
        ri,
        cs,
        ci,
        cost: v.cost.clone(),
        fixed,
        cover_rows,
        part_rows,
        pack_rows,
        free_cols,
    })
}
