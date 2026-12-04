//! The admission rules of `mip_cover_ls`, read in place from the solver's presolved matrix
//! before anything is copied, so a model outside the class is declined in one `O(n + nnz)` pass
//! that allocates nothing. Original to this port: no published source.
//!
//! The rules (the search respects every row it admits, so nothing else may pass):
//!
//! - **Columns.** Every column is an integer column with a global domain inside `[0, 1]`. A
//!   continuous or general integer column declines the model. A column the domain fixes (at 0
//!   or at 1) is admitted whatever its cost; a free column must have a non-negative cost
//!   (with `mip_cover_ls_negcost`, one that no partition or packing row holds may have a
//!   negative cost: `forced_one`).
//! - **Objective.** The model minimises. HiGHS's presolve turns a maximisation into a
//!   minimisation with negated costs, so a maximisation with positive costs arrives as negative
//!   costs and is declined by the cost rule; a model that still maximises (presolve off) is
//!   declined as such. Presolve's dual fixing already sets a negative-cost column that only
//!   cover rows hold to one, so such columns arrive fixed; the ones it cannot fix (a packing or
//!   partition row holds them) decline the model. Handling them would need a search that may
//!   pay to leave a column out, which none of the methods here does.
//! - **Rows.** Every coefficient of a row is `+1`, or every one is `-1` (the row is negated).
//!   Over the row's `len` columns, with its bounds rounded inward to integers (a sum of binaries
//!   is an integer, so `lo` becomes `ceil(lo - tol)` and `up` becomes `floor(up + tol)`, both
//!   clipped to `[0, len]`), the row is:
//!   - a *cover* row, `sum >= b` with `b >= 1` (the upper bound is `len` or more, so it binds
//!     nothing); `b > 1` is a multicover row;
//!   - a *partition* row, `sum = 1`;
//!   - a *packing* row, `sum <= 1` (a GUB row, as in rostering);
//!   - a *free* row (bounds `[0, len]`), ignored.
//!
//!   Any other row (a coefficient other than one, mixed signs, `sum <= k` with `k >= 2`, `sum =
//!   k` with `k >= 2`, a two-sided cover row, `sum <= 0`) declines the model.
//! - At least one row is a cover or a partition row (otherwise every free column at zero is
//!   optimal and there is nothing to search).
//!
//! `detect.rs` applies the same function to the `ModelView` before it builds the instance, so the
//! gate and the detection agree by construction.

use crate::lp_data::hconst::HighsVarType;
use crate::mip::HighsMipSolver;
use crate::mip::prod_ls::view::ModelView;

/// Tolerance of the integer rounding of row bounds and of the unit-coefficient test.
pub(super) const TOL: f64 = 1e-9;

/// What a row is, after sign normalisation and integer rounding of its bounds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    /// `sum >= b`, `b >= 1`.
    Cover(u32),
    /// `sum = 1`.
    Partition,
    /// `sum <= 1`.
    Packing,
    /// No bound binds (`[0, len]`), or the row is empty.
    Free,
}

/// Read access to a model's rows and columns, in the solver or in a `ModelView`.
pub(super) trait Src {
    fn rows(&self) -> usize;
    fn cols(&self) -> usize;
    /// Entries of row `r` are `start(r)..start(r + 1)`.
    fn start(&self, r: usize) -> usize;
    fn idx(&self, k: usize) -> usize;
    fn val(&self, k: usize) -> f64;
    fn lo(&self, r: usize) -> f64;
    fn up(&self, r: usize) -> f64;
    fn integer(&self, j: usize) -> bool;
    fn dom(&self, j: usize) -> (f64, f64);
    fn cost(&self, j: usize) -> f64;
}

impl Src for ModelView {
    fn rows(&self) -> usize {
        self.m
    }
    fn cols(&self) -> usize {
        self.n
    }
    fn start(&self, r: usize) -> usize {
        self.ars[r]
    }
    fn idx(&self, k: usize) -> usize {
        self.ari[k]
    }
    fn val(&self, k: usize) -> f64 {
        self.arv[k]
    }
    fn lo(&self, r: usize) -> f64 {
        self.rlo[r]
    }
    fn up(&self, r: usize) -> f64 {
        self.rup[r]
    }
    fn integer(&self, j: usize) -> bool {
        self.integer[j]
    }
    fn dom(&self, j: usize) -> (f64, f64) {
        (self.dom_lower[j], self.dom_upper[j])
    }
    fn cost(&self, j: usize) -> f64 {
        self.cost[j]
    }
}

/// The solver's presolved (or original) model and its global domain, read without a copy.
struct Live<'a> {
    start: &'a [crate::HighsInt],
    index: &'a [crate::HighsInt],
    value: &'a [f64],
    row_lower: &'a [f64],
    row_upper: &'a [f64],
    integrality: &'a [HighsVarType],
    col_lower: &'a [f64],
    col_upper: &'a [f64],
    cost: &'a [f64],
    m: usize,
    n: usize,
}

impl Src for Live<'_> {
    fn rows(&self) -> usize {
        self.m
    }
    fn cols(&self) -> usize {
        self.n
    }
    #[inline]
    fn start(&self, r: usize) -> usize {
        self.start[r] as usize
    }
    #[inline]
    fn idx(&self, k: usize) -> usize {
        self.index[k] as usize
    }
    #[inline]
    fn val(&self, k: usize) -> f64 {
        self.value[k]
    }
    #[inline]
    fn lo(&self, r: usize) -> f64 {
        self.row_lower[r]
    }
    #[inline]
    fn up(&self, r: usize) -> f64 {
        self.row_upper[r]
    }
    #[inline]
    fn integer(&self, j: usize) -> bool {
        self.integrality[j] != HighsVarType::kContinuous
    }
    #[inline]
    fn dom(&self, j: usize) -> (f64, f64) {
        (self.col_lower[j], self.col_upper[j])
    }
    #[inline]
    fn cost(&self, j: usize) -> f64 {
        self.cost[j]
    }
}

/// The domain of column `j` as the search reads it: `Ok(Some(v))` when the domain fixes it at
/// `v`, `Ok(None)` when it is a free binary, `Err` when it is not binary.
pub(super) fn column<S: Src>(s: &S, j: usize) -> Result<Option<bool>, &'static str> {
    let (l, u) = s.dom(j);
    if !s.integer(j) || l < -TOL || u > 1.0 + TOL || l > u + TOL {
        return Err("a column is not binary");
    }
    Ok(if l > 0.5 {
        Some(true)
    } else if u < 0.5 {
        Some(false)
    } else {
        None
    })
}

/// Row `r` read as the search reads it: its kind and the sign that normalises it (`-1` when
/// every coefficient is `-1`), or why it is outside the class.
pub(super) fn row<S: Src>(s: &S, r: usize) -> Result<(Kind, f64), &'static str> {
    let (b, e) = (s.start(r), s.start(r + 1));
    if b == e {
        return Ok((Kind::Free, 1.0));
    }
    let sign = if s.val(b) < 0.0 { -1.0 } else { 1.0 };
    for k in b..e {
        if (s.val(k) - sign).abs() > TOL {
            return Err("a row has a coefficient other than one");
        }
    }
    let (lo, up) = if sign > 0.0 {
        (s.lo(r), s.up(r))
    } else {
        (-s.up(r), -s.lo(r))
    };
    let len = (e - b) as f64;
    let lo = if lo.is_finite() {
        (lo - TOL).ceil().max(0.0)
    } else {
        0.0
    };
    let up = if up.is_finite() {
        (up + TOL).floor().min(len)
    } else {
        len
    };
    if up >= len {
        return Ok((
            if lo == 0.0 {
                Kind::Free
            } else if lo > len {
                return Err("a row cannot be satisfied");
            } else {
                Kind::Cover(lo as u32)
            },
            sign,
        ));
    }
    if up == 1.0 && lo == 1.0 {
        Ok((Kind::Partition, sign))
    } else if up == 1.0 && lo == 0.0 {
        Ok((Kind::Packing, sign))
    } else {
        Err("a row is neither a cover, a partition nor a packing row")
    }
}

/// Why the model is outside the class, or `None` when it is inside. `maximise`: the model's
/// objective sense.
pub(super) fn check<S: Src>(s: &S, maximise: bool) -> Option<&'static str> {
    check_with(s, maximise, false)
}

/// `check`, with `negcost` (`mip_cover_ls_negcost`): a free column with a negative cost is
/// admitted when no partition or packing row holds it (`forced_one` lists them).
pub(super) fn check_with<S: Src>(s: &S, maximise: bool, negcost: bool) -> Option<&'static str> {
    if maximise {
        return Some("the model maximises");
    }
    let mut neg = false;
    for j in 0..s.cols() {
        match column(s, j) {
            Err(why) => return Some(why),
            Ok(None) if s.cost(j) < 0.0 => {
                if !negcost {
                    return Some("a free column has a negative cost");
                }
                neg = true;
            }
            Ok(_) => {}
        }
    }
    let mut demand = false;
    for r in 0..s.rows() {
        match row(s, r) {
            Err(why) => return Some(why),
            Ok((Kind::Cover(_) | Kind::Partition, _)) => demand = true,
            Ok(_) => {}
        }
    }
    if !demand {
        return Some("no cover or partition row");
    }
    if neg && let Err(why) = forced_one(s) {
        return Some(why);
    }
    None
}

/// The free columns with a negative cost that no partition or packing row holds. Such a column
/// only appears in cover rows (`sum >= b`, raised by a one) and free rows (no bound binds), or
/// in no row at all, so setting it to one never breaks a row and always lowers the objective:
/// it belongs in every point. Presolve's dual fixing removes most of these, but not the ones
/// whose cost it moved by a substitution; a negative-cost column held by a partition or
/// packing row stays outside the class (the search would have to pay to leave it out), and the
/// error says so. Only called when a free column has a negative cost; the rows are read once.
pub(super) fn forced_one<S: Src>(s: &S) -> Result<Vec<usize>, &'static str> {
    let n = s.cols();
    let mut held = vec![false; n];
    for r in 0..s.rows() {
        if let Ok((Kind::Partition | Kind::Packing, _)) = row(s, r) {
            for k in s.start(r)..s.start(r + 1) {
                held[s.idx(k)] = true;
            }
        }
    }
    let mut out = vec![];
    for j in 0..n {
        if matches!(column(s, j), Ok(None)) && s.cost(j) < 0.0 {
            if held[j] {
                return Err(
                    "a free column with a negative cost lies in a partition or packing row",
                );
            }
            out.push(j);
        }
    }
    Ok(out)
}

/// The pre-check on the solver's arrays: records the decline (reason and time since `t0`) and
/// returns true, or returns false and leaves the solver alone.
pub(super) fn decline(ms: &mut HighsMipSolver, maximise: bool, negcost: bool, t0: f64) -> bool {
    let why = {
        let model = mip_model!(ms);
        let (m, n) = (model.num_row_ as usize, model.num_col_ as usize);
        let md = &ms.mipdata_;
        let dom = &md.domains[md.workers[0].get_global_domain()];
        // a model without rows may come without a row start array
        let start: &[crate::HighsInt] = if m == 0 { &[0] } else { &md.a_rstart_[..=m] };
        let nnz = start[m] as usize;
        check_with(
            &Live {
                start,
                index: &md.a_rindex_[..nnz],
                value: &md.a_rvalue_[..nnz],
                row_lower: &model.row_lower_[..m],
                row_upper: &model.row_upper_[..m],
                integrality: &model.integrality_[..n],
                col_lower: &dom.col_lower_[..n],
                col_upper: &dom.col_upper_[..n],
                cost: &model.col_cost_[..n],
                m,
                n,
            },
            maximise,
            negcost,
        )
    };
    let Some(why) = why else {
        return false;
    };
    ms.stats_.coverls_declined = why;
    ms.stats_.coverls_s += ms.timer_.read() - t0;
    true
}
