//! Structure detection on the presolved model, O(nnz) once per call: product columns (the
//! prod_ls rule, unchanged), choice rows, capacity rows and their activation binaries, and the
//! gate that decides whether the engine runs.
//!
//! Rules: a choice row has unit coefficients on free binaries and is `= 1` or `<= 1`. A capacity
//! row is one-sided with at least two positive entries on covered binaries and at most one
//! negative entry, which is the activation binary (open bin, open facility) or a slack column.
//! The assignment structure follows the generalised assignment problem and its
//! capacitated-facility and bin-packing variants (Martello and Toth, Knapsack Problems, Wiley
//! 1990, ch. 7 and 10; Yagiura, Ibaraki and Glover, INFORMS J. Computing 16 (2004) 133-151).

use super::view::ModelView;

/// No column or row (an item of a choice row, an activation column).
pub(super) const NONE: usize = usize::MAX;

/// Products below this share of the columns: the product gate fails.
pub(super) const MIN_PRODUCT_SHARE: f64 = 0.05;
/// Covered binaries below this share of the non-product columns: the assignment gate fails.
pub(super) const MIN_COVERED_SHARE: f64 = 0.30;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum RowKind {
    /// Every other non-link row: always a hard constraint.
    Hard,
    /// Unit coefficients on free binaries, `= 1` (partition) or `<= 1` (packing).
    Choice,
    /// A one-sided knapsack row over covered binaries, optionally with one activation or slack
    /// column; soft under `mip_assign_ls_penalty`.
    Capacity,
}

/// Column-wise pattern of all rows.
pub(super) struct Cols {
    pub cnt: Vec<usize>,
    pub rows: Vec<usize>,
}

pub(super) fn columns(v: &ModelView) -> Cols {
    let (n, m) = (v.n, v.m);
    let mut cnt = vec![0usize; n + 1];
    for &c in &v.ari[..v.ars[m]] {
        cnt[c + 1] += 1;
    }
    for j in 0..n {
        cnt[j + 1] += cnt[j];
    }
    let mut rows = vec![0usize; cnt[n]];
    let mut fill = cnt.clone();
    for i in 0..m {
        for k in v.ars[i]..v.ars[i + 1] {
            let c = v.ari[k];
            rows[fill[c]] = i;
            fill[c] += 1;
        }
    }
    Cols { cnt, rows }
}

pub(super) struct Products {
    pub is_bin: Vec<bool>,
    pub is_prod: Vec<bool>,
    pub link_row: Vec<bool>,
    pub pcol: Vec<usize>,
    pub pcost: Vec<f64>,
    pub pstart: Vec<usize>,
    pub pparent: Vec<usize>,
}

/// The prod_ls product rule: negative cost, lower bound 0, upper bound at least 1 (model and
/// global domain), every row a link `a*x - a*y <= 0` (or its negation `>= 0`) to a binary y.
/// A candidate with a candidate parent is dropped.
pub(super) fn products(v: &ModelView, cols: &Cols) -> Products {
    let (n, m) = (v.n, v.m);
    let is_bin: Vec<bool> = (0..n)
        .map(|j| v.integer[j] && v.col_lower[j] == 0.0 && v.col_upper[j] == 1.0)
        .collect();
    let (ars, ari, arv, rlo, rup) = (&v.ars, &v.ari, &v.arv, &v.rlo, &v.rup);
    // link row i: Some(y) when the row is a*x - a*y <= 0 (or its negation >= 0), y binary
    let link = |i: usize, x: usize| -> Option<usize> {
        let (s, e) = (ars[i], ars[i + 1]);
        if e - s != 2 {
            return None;
        }
        let (k, o) = if ari[s] == x { (s, s + 1) } else { (s + 1, s) };
        if ari[k] != x {
            return None;
        }
        let (a, b) = (arv[k], arv[o]);
        let y = ari[o];
        if !is_bin[y] || (a + b).abs() > 1e-9 * a.abs() {
            return None;
        }
        let le = a > 0.0 && rup[i] == 0.0 && rlo[i] == f64::NEG_INFINITY;
        let ge = a < 0.0 && rlo[i] == 0.0 && rup[i] == f64::INFINITY;
        (le || ge).then_some(y)
    };
    let mut cand: Vec<Option<Vec<usize>>> = vec![None; n];
    for j in 0..n {
        let rows = &cols.rows[cols.cnt[j]..cols.cnt[j + 1]];
        if v.cost[j] >= 0.0
            || rows.is_empty()
            || v.col_lower[j] != 0.0
            || v.col_upper[j] < 1.0
            || v.dom_lower[j] != 0.0
            || v.dom_upper[j] < 1.0
        {
            continue;
        }
        cand[j] = rows.iter().map(|&i| link(i, j)).collect();
    }
    // a candidate with a candidate parent (a binary product column used as a parent) is
    // dropped: it keeps its incumbent value and its rows stay ordinary rows
    let mut is_prod = vec![false; n];
    for j in 0..n {
        if let Some(par) = &cand[j] {
            is_prod[j] = par.iter().all(|&y| cand[y].is_none());
        }
    }
    let mut link_row = vec![false; m];
    let mut pcol = Vec::new();
    let mut pcost = Vec::new();
    let mut pstart = vec![0usize];
    let mut pparent = Vec::new();
    for j in 0..n {
        if !is_prod[j] {
            continue;
        }
        cols.rows[cols.cnt[j]..cols.cnt[j + 1]]
            .iter()
            .for_each(|&i| link_row[i] = true);
        pcol.push(j);
        pcost.push(v.cost[j]);
        pparent.extend_from_slice(cand[j].as_ref().expect("is_prod implies a candidate"));
        pstart.push(pparent.len());
    }
    Products {
        is_bin,
        is_prod,
        link_row,
        pcol,
        pcost,
        pstart,
        pparent,
    }
}

/// Choice rows, capacity rows and what they cover.
pub(super) struct Structure {
    pub kind: Vec<RowKind>,
    /// Per capacity row: its activation binary, or NONE (no negative entry, or a slack column).
    pub act_col: Vec<usize>,
    /// Per capacity row: the largest positive coefficient of the row normalised to `<=`.
    pub norm: Vec<f64>,
    /// Per column: the choice row of a covered binary (in exactly one choice row), else NONE.
    pub item: Vec<usize>,
    pub choice_rows: Vec<usize>,
    pub cap_rows: Vec<usize>,
    pub covered: usize,
    /// Capacity rows with an activation binary.
    pub n_act: usize,
}

/// `free[j]`: a free non-product binary (integer, [0, 1] in the model and in the global
/// domain). Link rows (of products) are not rows of the search.
pub(super) fn structure(v: &ModelView, free: &[bool], link_row: &[bool]) -> Structure {
    let m = v.m;
    // a column the global domain fixed is a constant: it drops out of the rows' structure
    let fixed = |c: usize| !free[c] && v.dom_lower[c] == v.dom_upper[c];
    let mut kind = vec![RowKind::Hard; m];
    let mut in_choice = vec![0u32; v.n];
    let mut choice_row_of = vec![NONE; v.n];
    let mut choice_rows = Vec::new();
    for i in 0..m {
        if link_row[i] {
            continue;
        }
        let r = v.ars[i]..v.ars[i + 1];
        // an option the global domain fixed at 0 drops out of the row
        let live = r.clone().filter(|&k| !fixed(v.ari[k])).count();
        let unit = live >= 2
            && r.clone()
                .all(|k| fixed(v.ari[k]) || (v.arv[k] == 1.0 && free[v.ari[k]]));
        let partition = v.rlo[i] == 1.0 && v.rup[i] == 1.0;
        let packing = v.rup[i] == 1.0 && v.rlo[i] <= 0.0;
        if unit && (partition || packing) {
            kind[i] = RowKind::Choice;
            choice_rows.push(i);
            for k in r {
                let c = v.ari[k];
                if fixed(c) {
                    continue;
                }
                in_choice[c] += 1;
                choice_row_of[c] = i;
            }
        }
    }
    let mut item = vec![NONE; v.n];
    let mut covered = 0;
    for j in 0..v.n {
        if in_choice[j] == 1 {
            item[j] = choice_row_of[j];
            covered += 1;
        }
    }
    let mut act_col = vec![NONE; m];
    let mut norm = vec![1.0; m];
    let mut cap_rows = Vec::new();
    let mut n_act = 0;
    for i in 0..m {
        if link_row[i] || kind[i] != RowKind::Hard {
            continue;
        }
        let (lo_fin, up_fin) = (v.rlo[i].is_finite(), v.rup[i].is_finite());
        if lo_fin == up_fin {
            continue;
        }
        let (sign, rhs) = if up_fin {
            (1.0, v.rup[i])
        } else {
            (-1.0, -v.rlo[i])
        };
        if rhs < 0.0 {
            continue;
        }
        let (mut npos, mut nneg, mut neg_col, mut big, mut ok) = (0, 0, NONE, 0.0f64, true);
        for k in v.ars[i]..v.ars[i + 1] {
            let a = sign * v.arv[k];
            let c = v.ari[k];
            if fixed(c) {
                continue;
            }
            if a > 0.0 {
                if item[c] == NONE {
                    ok = false;
                    break;
                }
                npos += 1;
                big = big.max(a);
            } else if a < 0.0 {
                nneg += 1;
                neg_col = c;
            }
        }
        if !ok || npos < 2 || nneg > 1 || (nneg == 1 && item[neg_col] != NONE) {
            continue;
        }
        kind[i] = RowKind::Capacity;
        cap_rows.push(i);
        norm[i] = big;
        if nneg == 1 && free[neg_col] {
            act_col[i] = neg_col;
            n_act += 1;
        }
    }
    Structure {
        kind,
        act_col,
        norm,
        item,
        choice_rows,
        cap_rows,
        covered,
        n_act,
    }
}

/// Which gates pass: bit 0 the product gate, bit 1 the assignment gate (the value reported as
/// `assignls_gate`: 0 none, 1 product, 2 assignment, 3 both).
pub(super) fn gate(v: &ModelView, np: usize, s: Option<&Structure>) -> u8 {
    let mut g = 0;
    if (np as f64) >= MIN_PRODUCT_SHARE * v.n as f64 {
        g |= 1;
    }
    if let Some(s) = s {
        let non_product = v.n - np;
        if !s.choice_rows.is_empty()
            && !s.cap_rows.is_empty()
            && non_product > 0
            && (s.covered as f64) >= MIN_COVERED_SHARE * non_product as f64
        {
            g |= 2;
        }
    }
    g
}

#[cfg(test)]
mod tests {
    use super::super::test_util::{self, Mb};
    use super::*;

    fn analyse(v: &ModelView) -> (Products, Structure, u8) {
        let cols = columns(v);
        let p = products(v, &cols);
        let free: Vec<bool> = (0..v.n).map(|j| p.is_bin[j] && !p.is_prod[j]).collect();
        let s = structure(v, &free, &p.link_row);
        let g = gate(v, p.pcol.len(), Some(&s));
        (p, s, g)
    }

    #[test]
    fn gap_has_choice_and_capacity_rows_without_activation() {
        let cost = vec![vec![1.0, 2.0]; 4];
        let weight = vec![vec![3.0, 3.0]; 4];
        let v = test_util::gap(&cost, &weight, &[6.0, 6.0]);
        let (p, s, g) = analyse(&v);
        assert!(p.pcol.is_empty());
        assert_eq!(s.choice_rows, vec![0, 1, 2, 3]);
        assert_eq!(s.cap_rows, vec![4, 5]);
        assert_eq!(s.covered, 8);
        assert_eq!(s.n_act, 0);
        assert!(s.cap_rows.iter().all(|&r| s.act_col[r] == NONE));
        // the item of column (i, a) is the choice row i; the capacity norm is the largest weight
        assert!((0..8).all(|c| s.item[c] == c / 2));
        assert_eq!(s.norm[4], 3.0);
        assert_eq!(g, 2);
    }

    #[test]
    fn binpack_capacity_rows_have_the_bin_as_activation() {
        let v = test_util::binpack(&[4.0, 3.0, 3.0], 2, 10.0);
        let (_, s, g) = analyse(&v);
        assert_eq!(s.choice_rows, vec![0, 1, 2]);
        assert_eq!(s.cap_rows, vec![3, 4]);
        // y_j sits at items * bins + j and is not covered
        assert_eq!(s.act_col[3], 6);
        assert_eq!(s.act_col[4], 7);
        assert_eq!(s.n_act, 2);
        assert_eq!(s.item[6], NONE);
        assert_eq!(s.covered, 6);
        assert_eq!(g, 2);
        assert!(s.kind[..3].iter().all(|&k| k == RowKind::Choice));
        assert!(s.kind[3..].iter().all(|&k| k == RowKind::Capacity));
    }

    #[test]
    fn qmkp_products_are_found_and_their_links_are_not_rows_of_the_search() {
        let v = test_util::pair_rewards();
        let (p, s, g) = analyse(&v);
        assert_eq!(p.pcol.len(), 15);
        assert_eq!(s.choice_rows.len(), 6);
        assert_eq!(s.cap_rows.len(), 3);
        assert_eq!(s.covered, 18);
        assert_eq!(p.link_row.iter().filter(|&&l| l).count(), 30);
        // 15 of 33 columns are products: both gates pass
        assert_eq!(g, 3);
    }

    #[test]
    fn a_model_with_no_choice_row_fails_the_assignment_gate() {
        let mut b = Mb::new();
        let c: Vec<usize> = (0..4).map(|_| b.bin(-1.0)).collect();
        let e: Vec<_> = c.iter().map(|&j| (j, 2.0)).collect();
        b.row(&e, f64::NEG_INFINITY, 5.0);
        let v = b.view();
        let (_, s, g) = analyse(&v);
        assert!(s.choice_rows.is_empty());
        assert_eq!(g, 0);
        let cfg = super::super::Cfg {
            assign_ls: true,
            construct: true,
            ..Default::default()
        };
        assert_eq!(
            super::super::state::State::build(&v, &cfg).err(),
            Some(super::super::state::Decline::Gate)
        );
    }

    #[test]
    fn a_capacity_row_with_a_continuous_slack_has_no_activation() {
        // sum w x - s <= 5 with s continuous: a capacity row whose slack is held, not a bin
        let mut b = Mb::new();
        let x: Vec<usize> = (0..4).map(|_| b.bin(1.0)).collect();
        b.row(&[(x[0], 1.0), (x[1], 1.0)], 1.0, 1.0);
        b.row(&[(x[2], 1.0), (x[3], 1.0)], 1.0, 1.0);
        let s = b.col(0.0, 0.0, 10.0, false);
        b.row(
            &[(x[0], 2.0), (x[2], 3.0), (s, -1.0)],
            f64::NEG_INFINITY,
            5.0,
        );
        let (_, st, _) = analyse(&b.view());
        assert_eq!(st.cap_rows, vec![2]);
        assert_eq!(st.act_col[2], NONE);
    }
}
