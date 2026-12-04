//! A pre-check that declines most models that are not routing before the solver's matrix is
//! copied into a `ModelView` and read in full. Original to this port: no published source.
//!
//! The check reads the solver's arrays in place and tests only counts a routing model must
//! have, each a necessary condition of the readings in `detect.rs` and `formulations.rs`:
//!
//! - **Two-index form** (`detect_two_index`): at least four degree rows, chosen as the
//!   detection chooses them (rows of the shape `degree_row` reads, inequalities only where
//!   their binaries lie in exactly one degree row so far), and at least four binaries in
//!   exactly two of them.
//! - **Lifted rows and single-commodity flow** (`lifted`, `flow`) rewrite some rows (lifted
//!   rows, flow links and conservation rows, none of them degree-shaped, before or after the
//!   rewrite) and then run `detect_two_index` on the model with every other row unchanged, so
//!   the two-index counts above hold for the model as it is.
//! - **Merged depot rows** (`depot_balance`) split the one balance row (an equality `= 0` over
//!   binaries with coefficients `+1` and `-1`) into two inequality degree rows: when the model
//!   has exactly one, the two-index counts are also taken on the split model, and either
//!   passing passes the model.
//! - **Three-index form** (`three_index`) needs at least four conservation rows (equalities
//!   with right-hand side zero over binaries with coefficients `+1` and `-1`, both present:
//!   each of at least two visit rows spans two or more vehicles and owns one conservation row
//!   per vehicle) and at least two unit rows (an equality `= 1` over binaries of one weight,
//!   the visit rows), each over binaries that a conservation row holds.
//!
//! A model that has none of these cannot be admitted, so the check never declines a model `detect`
//! admits: `check_sound` (test builds) runs on every `detect` call of the unit tests, and
//! routing models of the benchmark pool are compared end to end. Every test is a prefix test
//! that stops at the first entry that fails, so a row that is not of the shape costs a few
//! reads.

use crate::lp_data::hconst::HighsVarType;
use crate::mip::HighsMipSolver;
use crate::mip::prod_ls::view::ModelView;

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
    fn bin(&self, j: usize) -> bool {
        let (l, u) = self.dom(j);
        self.integer(j) && l > -0.5 && u < 1.5
    }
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
}

/// Why the model cannot be a routing model, or `None` when it might be (the full detection
/// decides). Reasons are those `detect` gives for the same models.
fn declines(ms: &HighsMipSolver) -> Option<&'static str> {
    let model = mip_model!(ms);
    let (m, n) = (model.num_row_ as usize, model.num_col_ as usize);
    if m == 0 {
        return Some("fewer than four degree rows");
    }
    let md = &ms.mipdata_;
    let dom = &md.domains[md.workers[0].get_global_domain()];
    let nnz = md.a_rstart_[m] as usize;
    check(&Live {
        start: &md.a_rstart_[..=m],
        index: &md.a_rindex_[..nnz],
        value: &md.a_rvalue_[..nnz],
        row_lower: &model.row_lower_[..m],
        row_upper: &model.row_upper_[..m],
        integrality: &model.integrality_[..n],
        col_lower: &dom.col_lower_[..n],
        col_upper: &dom.col_upper_[..n],
        m,
        n,
    })
}

/// The first call's pre-check: records the decline (reason and time since `t0`) and returns
/// true, or returns false and leaves the solver alone.
pub(super) fn decline(ms: &mut HighsMipSolver, t0: f64) -> bool {
    let Some(why) = declines(ms) else {
        return false;
    };
    ms.stats_.routels_declined = why;
    ms.stats_.routels_s += ms.timer_.read() - t0;
    true
}

/// Reads row `r` as `detect::degree_row` does (same rules, same bounds test): `None` when it is
/// not a degree row, else whether it is an equality (`lo == up`, or with a fleet column), which
/// `detect_two_index` takes without further test.
fn degree_kind<S: Src>(s: &S, r: usize) -> Option<bool> {
    let (b, e) = (s.start(r), s.start(r + 1));
    if e - b < 2 {
        return None;
    }
    let a = (b..e).find(|&k| s.bin(s.idx(k))).map(|k| s.val(k))?;
    let mut fleet = false;
    for k in b..e {
        let j = s.idx(k);
        if s.bin(j) && s.val(k) == a {
            continue;
        }
        if !fleet && s.integer(j) && !s.bin(j) && s.val(k) == -a {
            fleet = true;
            continue;
        }
        return None;
    }
    let (mut lo, mut up) = (s.lo(r) / a, s.up(r) / a);
    if a < 0.0 {
        std::mem::swap(&mut lo, &mut up);
    }
    if fleet {
        return (lo == up && lo.is_finite()).then_some(true);
    }
    // the test as `degree_row` writes it, so a NaN bound (a zero coefficient over a zero
    // bound) is read the same way
    if up < 1.0 - 1e-9 {
        return None;
    }
    Some(lo == up)
}

/// `three_index` declines a model with a unit row over a binary that no conservation row
/// holds (it is no arc): true when every unit row's columns lie in a conservation row.
fn unit_rows_on_arcs<S: Src>(s: &S, bal: &[usize], unit: &[usize]) -> bool {
    let mut arc = vec![false; s.cols()];
    for &r in bal {
        (s.start(r)..s.start(r + 1)).for_each(|k| arc[s.idx(k)] = true);
    }
    unit.iter()
        .all(|&r| (s.start(r)..s.start(r + 1)).all(|k| arc[s.idx(k)]))
}

pub(super) fn check<S: Src>(s: &S) -> Option<&'static str> {
    let m = s.rows();
    let mut cand: Vec<(usize, bool)> = Vec::new();
    // the conservation and unit rows of `three_index`
    let (mut bal, mut unit): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
    for r in 0..m {
        let (b, e) = (s.start(r), s.start(r + 1));
        if e - b < 2 {
            continue;
        }
        if let Some(eq) = degree_kind(s, r) {
            cand.push((r, eq));
        }
        let (lo, up) = (s.lo(r), s.up(r));
        if lo == 0.0 && up == 0.0 && (b..e).all(|k| s.bin(s.idx(k)) && s.val(k).abs() == 1.0) {
            let pos = (b..e).any(|k| s.val(k) == 1.0);
            let neg = (b..e).any(|k| s.val(k) == -1.0);
            if pos && neg {
                bal.push(r);
            }
        }
        let a = s.val(b);
        if a != 0.0
            && (lo / a - 1.0).abs() < 1e-9
            && (up / a - 1.0).abs() < 1e-9
            && (b..e).all(|k| s.val(k) == a && s.bin(s.idx(k)))
        {
            unit.push(r);
        }
    }
    if bal.len() >= 4 && unit.len() >= 2 && unit_rows_on_arcs(s, &bal, &unit) {
        return None;
    }
    // `None` passes the model; else the reason of the decline
    let why = two_index(s, &cand, None)?;
    // `depot_balance` splits a lone balance row into two inequality degree rows (its positive
    // and its negative entries, each `sum >= 0`) and reads the result as a two-index model:
    // the model passes when the split one does. A decline keeps the unsplit reason, which is
    // the one `detect` gives (that of `detect_two_index` on the model as it is).
    if let [r] = bal[..] {
        let half = |pos: bool| -> Vec<usize> {
            (s.start(r)..s.start(r + 1))
                .filter(|&k| (s.val(k) > 0.0) == pos)
                .map(|k| s.idx(k))
                .collect()
        };
        let (p, q) = (half(true), half(false));
        // `None` (the split model passes) passes the model
        two_index(s, &cand, Some((r, &p, &q)))?;
    }
    Some(why)
}

/// The two-index counts of `check` over the degree-row candidates `cand`. With `split` =
/// `(r, p, q)`, row `r` is replaced by the inequality row over columns `p` and a row over
/// columns `q` is appended (index `rows()`), as `depot_balance` rebuilds the model.
fn two_index<S: Src>(
    s: &S,
    cand: &[(usize, bool)],
    split: Option<(usize, &[usize], &[usize])>,
) -> Option<&'static str> {
    let (m, n) = (s.rows(), s.cols());
    // the inequality rows the split adds, as `(row, columns)`; a half of fewer than two
    // columns is no degree row
    let extra: Vec<(usize, &[usize])> = split.map_or(Vec::new(), |(r, p, q)| {
        [(r, p), (m, q)]
            .into_iter()
            .filter(|(_, c)| c.len() >= 2)
            .collect()
    });
    if cand.len() + extra.len() < 4 {
        return Some("fewer than four degree rows");
    }
    // the columns of a split half, `None` for a row of the model
    let half = |r: usize| extra.iter().find(|&&(x, _)| x == r).map(|&(_, c)| c);
    // the degree rows as `detect_two_index` picks them: equalities, then inequalities (longest
    // first) whose binaries lie in exactly one degree row so far
    let mut in_deg = vec![0u32; n];
    let (mut rows, mut ineq) = (0usize, Vec::new());
    for &(r, eq) in cand {
        if eq {
            (s.start(r)..s.start(r + 1)).for_each(|k| in_deg[s.idx(k)] += 1);
            rows += 1;
        } else {
            ineq.push((s.start(r + 1) - s.start(r), r));
        }
    }
    ineq.extend(extra.iter().map(|&(r, c)| (c.len(), r)));
    ineq.sort_by_key(|&(len, r)| (std::cmp::Reverse(len), r));
    for (_, r) in ineq {
        let row = || (s.start(r)..s.start(r + 1)).map(|k| s.idx(k));
        let free = match half(r) {
            Some(c) => c.iter().all(|&j| in_deg[j] == 1),
            None => row().all(|j| in_deg[j] == 1),
        };
        if free {
            match half(r) {
                Some(c) => c.iter().for_each(|&j| in_deg[j] += 1),
                None => row().for_each(|j| in_deg[j] += 1),
            }
            rows += 1;
        }
    }
    if rows < 4 {
        return Some("fewer than four degree rows");
    }
    if (0..n).filter(|&j| in_deg[j] == 2 && s.bin(j)).count() < 4 {
        return Some("fewer than four arcs");
    }
    None
}

/// Test builds: the check must pass every model `detect` admits, and a model it declines
/// must be declined by `detect` with the same reason.
#[cfg(test)]
pub(super) fn check_sound<T>(v: &ModelView, detected: &Result<T, &'static str>) {
    match (detected, check(v)) {
        (Ok(_), Some(why)) => panic!("the gate declines a model detect admits: {why}"),
        (Err(d), Some(g)) => assert_eq!(*d, g, "the gate and detect give different reasons"),
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mip::prod_ls::test_util::Mb;

    fn assignment(n: usize) -> ModelView {
        // n x n assignment: 2n degree rows, n^2 arcs, no other row
        let mut b = Mb::new();
        let x: Vec<Vec<usize>> = (0..n)
            .map(|_| (0..n).map(|_| b.bin(1.0)).collect())
            .collect();
        for i in 0..n {
            let r: Vec<_> = (0..n).map(|j| (x[i][j], 1.0)).collect();
            b.row(&r, 1.0, 1.0);
            let c: Vec<_> = (0..n).map(|j| (x[j][i], 1.0)).collect();
            b.row(&c, 1.0, 1.0);
        }
        b.view()
    }

    #[test]
    fn an_assignment_model_passes_and_a_knapsack_does_not() {
        assert_eq!(check(&assignment(6)), None);
        let mut b = Mb::new();
        let x: Vec<usize> = (0..10).map(|j| b.bin(j as f64)).collect();
        let r: Vec<_> = x
            .iter()
            .enumerate()
            .map(|(j, &c)| (c, 1.0 + j as f64))
            .collect();
        b.row(&r, f64::NEG_INFINITY, 20.0);
        assert_eq!(check(&b.view()), Some("fewer than four degree rows"));
    }

    #[test]
    fn four_degree_rows_without_four_shared_binaries_decline_on_arcs() {
        // three disjoint 2-column equality rows plus one more: no binary in two rows
        let mut b = Mb::new();
        for _ in 0..4 {
            let (p, q) = (b.bin(1.0), b.bin(1.0));
            b.row(&[(p, 1.0), (q, 1.0)], 1.0, 1.0);
        }
        assert_eq!(check(&b.view()), Some("fewer than four arcs"));
    }

    #[test]
    fn a_zero_coefficient_row_is_read_as_detect_reads_it() {
        // three equality degree rows and a row with zero coefficients and upper bound zero over
        // binaries of two of them: `degree_row` reads its upper bound 0 / 0 as NaN, which
        // passes its `up < 1` test, so the detection takes it as a fourth (inequality) degree
        // row and stops at the arcs. The gate must agree.
        let mut b = Mb::new();
        let mut x = Vec::new();
        for _ in 0..3 {
            let (p, q) = (b.bin(1.0), b.bin(1.0));
            b.row(&[(p, 1.0), (q, 1.0)], 1.0, 1.0);
            x.push((p, q));
        }
        b.row(&[(x[0].1, 0.0), (x[1].0, 0.0)], f64::NEG_INFINITY, 0.0);
        let v = b.view();
        assert_eq!(
            super::super::detect::detect_two_index(&v).err(),
            Some("fewer than four arcs")
        );
        assert_eq!(check(&v), Some("fewer than four arcs"));
        // `detect` asserts the same agreement through `check_sound`
        assert!(super::super::detect::detect(&v).is_err());
    }
}
