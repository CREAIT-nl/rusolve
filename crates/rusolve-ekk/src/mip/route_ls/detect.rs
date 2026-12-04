//! Recognises a two-index directed routing model in the matrix and reads off the graph, the arc
//! costs, the fleet bounds and the resource rows. The rules:
//!
//! - **Degree row**: every coefficient equal (after dividing by it, the row is `lo <= sum x <=
//!   up`) over binary columns, optionally plus one *fleet column*, a non-binary integer column
//!   with the opposite sign (`sum x - k = lo`). A binary column in exactly two degree rows is an
//!   *arc*; the two rows are its tail's out-row and its head's in-row.
//! - The rows the arcs join form a bipartite graph (out-rows against in-rows). Which side is
//!   "out", and which out-row and in-row belong to the same node, is read from the **resource
//!   rows**: a row `a*w_p - a*w_q + M*x <= R` (or its negation) with one arc `x` and two other
//!   columns says that, when the arc is used, `w_q >= w_p + d` with `d = (M - R) / a`. This is
//!   the Miller-Tucker-Zemlin row (Miller, Tucker and Zemlin, "Integer programming formulation
//!   of traveling salesman problems", J. ACM 7 (1960) 326-329) and its load and time-window
//!   forms (Desrochers and Laporte, "Improvements and extensions to the Miller-Tucker-Zemlin
//!   subtour elimination constraints", Oper. Res. Letters 10 (1991) 27-36). `w_p` belongs to
//!   the arc's tail and `w_q` to its head, so an out-row and an in-row sharing a resource column
//!   are one node. Without resource rows the in-row a complete graph's out-row does not reach
//!   is its own node (no self-loops).
//! - Exactly one node may be left without a resource column or have degree bounds other than
//!   `[1, 1]`: the depot. Every other node is a customer with both degree rows `[1, 1]`.
//! - Every row an arc lies in is a degree row, a resource row or a row over arcs only with one
//!   coefficient (a subtour, two-cycle or cut-set row; checked on the whole point at
//!   submission, and a two-cycle row `x_0c + x_c0 <= 1` also keeps customer `c` off a route of
//!   its own). Any other row, a column outside arcs, resource and fleet columns with a nonzero
//!   cost, or a fixed-to-one arc declines the model.
//! - A row with one arc `x` and one other column `w`, `b*w + a*x <= R` (or `>=`), is an
//!   **arc-conditional bound**: when the arc is used, `w <= (R - a)/b` for `b > 0` (`w >=` for
//!   `b < 0`; rounded inward for an integer `w`), the return-to-depot row
//!   `t_i + (s_i + c_i0) x_i0 <= l_0` of the time-window formulation (Cordeau, Desaulniers,
//!   Desrosiers, Solomon and Soumis, "VRP with time windows", in Toth and Vigo (eds.), The
//!   Vehicle Routing Problem, SIAM 2002, ch. 7). When the arc is unused the row is
//!   `w <= R/b`, which the bounds of `w` (columns, or rows of `w` alone, which are read as
//!   bounds) must imply within the feasibility tolerance, else the model is declined. `w` must
//!   be a resource column of a customer at an end of the arc: only the route through that
//!   customer touches it, and every arc that raises it comes before every arc that reads it.
//!   The search raises lower bounds before the resource relations of the arc (so they see the
//!   raised value) and checks upper bounds once the route's values are final.
//! - When these rules decline, `formulations.rs` tries the other formulations it knows.

use std::collections::HashMap;

use crate::mip::prod_ls::view::ModelView;

pub(super) const NONE: usize = usize::MAX;
/// A model with more nodes than this is declined (the cost matrix is dense).
pub(super) const MAX_NODES: usize = 3000;

/// `w_q >= w_p + d` when the arc is used; `p`, `q` index `Routing::rvar`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Res {
    pub p: usize,
    pub q: usize,
    pub d: f64,
}

/// `lo <= w <= up` on resource column `w` (index into `Routing::rvar`) when the arc is used.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Bnd {
    pub w: usize,
    pub lo: f64,
    pub up: f64,
}

/// The routing structure of a model. Node 0 is the depot, nodes `1..nn` the customers.
#[derive(Debug)]
pub(super) struct Routing {
    pub nn: usize,
    /// Arc cost, `f64::INFINITY` where the model has no arc; row-major `nn x nn`.
    pub cost: Vec<f64>,
    /// Model column of each arc, `NONE` where there is none (or where `vcol` holds them).
    pub col: Vec<usize>,
    /// Vehicle-indexed arcs (a formulation with one arc column per vehicle): `vcol[a]` lists the
    /// model columns of arc `a = i * nn + j`, one per vehicle in vehicle order (`NONE` where a
    /// vehicle lacks the arc), and `point` puts each route on the first free vehicle that has
    /// all its arcs. Empty for a two-index model, which uses `col` only.
    pub vcol: Vec<Vec<usize>>,
    /// Resource rows per arc: `res[rstart[a]..rstart[a + 1]]` for arc index `a = i * nn + j`.
    pub rstart: Vec<usize>,
    pub res: Vec<Res>,
    /// Arc-conditional bounds on resource columns: `bnd[bstart[a]..bstart[a + 1]]` for arc
    /// index `a`. Both empty when the model has none.
    pub bstart: Vec<usize>,
    pub bnd: Vec<Bnd>,
    /// Model columns of the resource variables and their bounds. A *virtual* resource (one the
    /// search tracks but the model holds in no column of its own) has column `NONE`; the
    /// point leaves it out.
    pub rvar: Vec<usize>,
    pub rlo: Vec<f64>,
    pub rup: Vec<f64>,
    /// Bounds on the number of non-empty routes.
    pub kmin: usize,
    pub kmax: usize,
    /// Fleet column (`sum x - k = off` in a depot degree row) and its offset; cost per route.
    pub fleet: Option<(usize, f64)>,
    pub route_cost: f64,
    /// Arc costs equal in both directions wherever both arcs exist.
    pub symmetric: bool,
    /// Rows over arc columns only (subtour or two-cycle rows): checked on the whole point.
    pub arc_rows: Vec<usize>,
    /// Per node: may the node be the only customer of a route. False when a two-cycle row
    /// `x_0c + x_c0 <= 1` forbids the route depot-c-depot.
    pub lone: Vec<bool>,
}

impl Routing {
    #[inline]
    pub(super) fn c(&self, i: usize, j: usize) -> f64 {
        self.cost[i * self.nn + j]
    }
    #[inline]
    pub(super) fn arc_res(&self, i: usize, j: usize) -> &[Res] {
        let a = i * self.nn + j;
        &self.res[self.rstart[a]..self.rstart[a + 1]]
    }
    #[inline]
    pub(super) fn arc_bnd(&self, i: usize, j: usize) -> &[Bnd] {
        if self.bnd.is_empty() {
            return &[];
        }
        let a = i * self.nn + j;
        &self.bnd[self.bstart[a]..self.bstart[a + 1]]
    }
}

pub(super) fn is_bin(v: &ModelView, j: usize) -> bool {
    v.integer[j] && v.dom_lower[j] > -0.5 && v.dom_upper[j] < 1.5
}

/// One degree row: the binary columns, the bounds on their sum, and a fleet column.
struct Deg {
    lo: f64,
    up: f64,
    fleet: Option<usize>,
}

/// Reads a degree row: all coefficients `a` on binaries, at most one `-a` on a non-binary
/// integer column. Returns the bounds on the sum of the binaries.
fn degree_row(v: &ModelView, r: usize) -> Option<Deg> {
    let (s, e) = (v.ars[r], v.ars[r + 1]);
    if e - s < 2 {
        return None;
    }
    // the coefficient of the binaries: the first binary's
    let a = (s..e).find(|&k| is_bin(v, v.ari[k])).map(|k| v.arv[k])?;
    let mut fleet = None;
    for k in s..e {
        let j = v.ari[k];
        if is_bin(v, j) && v.arv[k] == a {
            continue;
        }
        if fleet.is_none() && v.integer[j] && !is_bin(v, j) && v.arv[k] == -a {
            fleet = Some(j);
            continue;
        }
        return None;
    }
    let (mut lo, mut up) = (v.rlo[r] / a, v.rup[r] / a);
    if a < 0.0 {
        std::mem::swap(&mut lo, &mut up);
    }
    if let Some(k) = fleet {
        if lo != up || !lo.is_finite() {
            return None;
        }
        // sum x = lo + k
        let (kl, ku) = (v.dom_lower[k], v.dom_upper[k]);
        return Some(Deg {
            lo: lo + kl,
            up: lo + ku,
            fleet: Some(k),
        });
    }
    if up < 1.0 - 1e-9 {
        return None;
    }
    Some(Deg { lo, up, fleet })
}

/// Reads a resource row with arc `x`: `(p, q, d)` meaning `w_q >= w_p + d` when `x = 1`.
fn resource_row(v: &ModelView, r: usize, x: usize, is_arc: &[bool]) -> Option<(usize, usize, f64)> {
    let (s, e) = (v.ars[r], v.ars[r + 1]);
    if e - s != 3 {
        return None;
    }
    let (mut m, mut others) = (None, Vec::with_capacity(2));
    for k in s..e {
        let j = v.ari[k];
        if j == x {
            m = Some(v.arv[k]);
        } else if is_arc[j] {
            return None;
        } else {
            others.push((j, v.arv[k]));
        }
    }
    let m = m?;
    if others.len() != 2 || others[0].1 != -others[1].1 || others[0].1 == 0.0 {
        return None;
    }
    // `<=` form: a*w_p - a*w_q + M x <= R; a `>=` form is negated first
    let (sign, rhs) = if v.rup[r].is_finite() && !v.rlo[r].is_finite() {
        (1.0, v.rup[r])
    } else if v.rlo[r].is_finite() && !v.rup[r].is_finite() {
        (-1.0, -v.rlo[r])
    } else {
        return None;
    };
    let (m, o0, o1) = (
        sign * m,
        (others[0].0, sign * others[0].1),
        (others[1].0, sign * others[1].1),
    );
    let ((p, a), (q, _)) = if o0.1 > 0.0 { (o0, o1) } else { (o1, o0) };
    // the row must bind when the arc is used: M > 0 tightens it as x goes to 1
    if m <= 0.0 {
        return None;
    }
    Some((p, q, (m - rhs) / a))
}

/// Reads an arc-conditional bound row (`b*w + a*x <= R`, or `>=`): `(w, lo, up)` bounding `w`
/// when `x = 1`. `None` when the row is not of this shape; `Some(Err)` when it is, but the
/// unused arc leaves `w` more room than the row allows (`elo`, `eup`: bounds of `w` with the
/// rows of `w` alone folded in), which no route check could reproduce.
fn bound_row(
    v: &ModelView,
    r: usize,
    x: usize,
    is_arc: &[bool],
    (elo, eup): (&[f64], &[f64]),
) -> Option<Result<(usize, f64, f64), &'static str>> {
    let (s, e) = (v.ars[r], v.ars[r + 1]);
    if e - s != 2 {
        return None;
    }
    let (mut cx, mut cw) = (None, None);
    for k in s..e {
        let j = v.ari[k];
        if j == x {
            cx = Some(v.arv[k]);
        } else if !is_arc[j] {
            cw = Some((j, v.arv[k]));
        }
    }
    let (a, (w, b)) = (cx?, cw?);
    if b == 0.0 {
        return None;
    }
    let (sign, rhs) = if v.rup[r].is_finite() && !v.rlo[r].is_finite() {
        (1.0, v.rup[r])
    } else if v.rlo[r].is_finite() && !v.rup[r].is_finite() {
        (-1.0, -v.rlo[r])
    } else {
        return None;
    };
    let (a, b) = (sign * a, sign * b);
    let mut used = (rhs - a) / b;
    let free = rhs / b;
    // with the arc unused the row is `b*w <= rhs`: the bounds of `w` must keep its violation
    // within the tolerance `try_solution` allows a row
    let far = if b > 0.0 { eup[w] } else { elo[w] };
    if b * (far - free) > v.feastol {
        return Some(Err(
            "an arc's bound row on a column is not implied when the arc is unused",
        ));
    }
    // an integer column takes the integer side of the bound
    let eps = 1e-9 * (1.0 + used.abs());
    if b > 0.0 {
        if v.integer[w] {
            used = (used + eps).floor();
        }
        Some(Ok((w, f64::NEG_INFINITY, used)))
    } else {
        if v.integer[w] {
            used = (used - eps).ceil();
        }
        Some(Ok((w, used, f64::INFINITY)))
    }
}

/// Recognises the routing structure, or says why not: the two-index form of this file first,
/// then the other formulations of `formulations.rs`. A model both decline keeps the reason of
/// the two-index rules.
pub(super) fn detect(v: &ModelView) -> Result<Routing, &'static str> {
    let r =
        detect_two_index(v).or_else(|why| super::formulations::detect_other(v).map_err(|_| why));
    #[cfg(test)]
    super::gate::check_sound(v, &r);
    r
}

/// The two-index directed form (the rules at the top of this file).
pub(super) fn detect_two_index(v: &ModelView) -> Result<Routing, &'static str> {
    // column -> rows, once
    let mut cstart = vec![0usize; v.n + 1];
    for &j in &v.ari {
        cstart[j + 1] += 1;
    }
    for j in 0..v.n {
        cstart[j + 1] += cstart[j];
    }
    let mut fill = cstart.clone();
    let mut crow = vec![0usize; v.ari.len()];
    for r in 0..v.m {
        for k in v.ars[r]..v.ars[r + 1] {
            let j = v.ari[k];
            crow[fill[j]] = r;
            fill[j] += 1;
        }
    }
    // degree rows: equalities first (customers `= 1`, a depot `= K`, a fleet row); then
    // inequalities (a depot `<= K`), longest first, each only if every binary in it lies in
    // exactly one degree row so far. Two-cycle and subtour rows (`x_ij + x_ji <= 1`) have the
    // same shape but find their arcs already in two rows, and stay arcs-only rows.
    let mut deg: Vec<Option<Deg>> = (0..v.m).map(|_| None).collect();
    let mut ineq = Vec::new();
    let mut in_deg = vec![0u32; v.n];
    for (r, d) in deg.iter_mut().enumerate() {
        let Some(x) = degree_row(v, r) else { continue };
        if x.lo == x.up || x.fleet.is_some() {
            for k in v.ars[r]..v.ars[r + 1] {
                in_deg[v.ari[k]] += 1;
            }
            *d = Some(x);
        } else {
            ineq.push((r, x));
        }
    }
    ineq.sort_by_key(|(r, _)| (std::cmp::Reverse(v.ars[*r + 1] - v.ars[*r]), *r));
    for (r, x) in ineq {
        let cols = || (v.ars[r]..v.ars[r + 1]).map(|k| v.ari[k]);
        if cols().all(|j| in_deg[j] == 1) {
            cols().for_each(|j| in_deg[j] += 1);
            deg[r] = Some(x);
        }
    }
    if deg.iter().filter(|d| d.is_some()).count() < 4 {
        return Err("fewer than four degree rows");
    }
    // arcs: binaries in exactly two degree rows
    let mut is_arc = vec![false; v.n];
    let mut ends: Vec<(usize, usize, usize)> = Vec::new(); // (col, row a, row b)
    for j in 0..v.n {
        if !is_bin(v, j) {
            continue;
        }
        let rows: Vec<usize> = crow[cstart[j]..cstart[j + 1]]
            .iter()
            .copied()
            .filter(|&r| deg[r].is_some())
            .collect();
        if rows.len() == 2 {
            is_arc[j] = true;
            ends.push((j, rows[0], rows[1]));
        }
    }
    if ends.len() < 4 {
        return Err("fewer than four arcs");
    }
    // column bounds with the rows of one column folded in (presolve may leave `a <= t <= b` as
    // rows)
    let (mut elo, mut eup) = (v.dom_lower.clone(), v.dom_upper.clone());
    for r in 0..v.m {
        if v.ars[r + 1] - v.ars[r] != 1 {
            continue;
        }
        let (j, a) = (v.ari[v.ars[r]], v.arv[v.ars[r]]);
        if a == 0.0 || is_arc[j] {
            continue;
        }
        let (mut lo, mut up) = (v.rlo[r] / a, v.rup[r] / a);
        if a < 0.0 {
            std::mem::swap(&mut lo, &mut up);
        }
        elo[j] = elo[j].max(lo);
        eup[j] = eup[j].min(up);
    }
    // two-colour the degree rows the arcs join
    let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
    for &(_, a, b) in &ends {
        adj.entry(a).or_default().push(b);
        adj.entry(b).or_default().push(a);
    }
    let mut side: HashMap<usize, bool> = HashMap::new();
    let mut keys: Vec<usize> = adj.keys().copied().collect();
    keys.sort_unstable();
    for &r0 in &keys {
        if side.contains_key(&r0) {
            continue;
        }
        side.insert(r0, false);
        let mut stack = vec![r0];
        while let Some(r) = stack.pop() {
            let s = side[&r];
            for &o in &adj[&r] {
                match side.get(&o) {
                    Some(&so) if so == s => return Err("arc rows are not bipartite"),
                    Some(_) => {}
                    None => {
                        side.insert(o, !s);
                        stack.push(o);
                    }
                }
            }
        }
    }
    // every row of an arc: degree, resource or arcs-only
    let mut arc_rows = Vec::new();
    let mut seen_arc_row = vec![false; v.m];
    // per arc: (p, q, d) resource relations
    let mut rel: Vec<Vec<(usize, usize, f64)>> = vec![Vec::new(); ends.len()];
    // per arc: arc-conditional bounds `(w, lo, up)`
    let mut bnds: Vec<Vec<(usize, f64, f64)>> = vec![Vec::new(); ends.len()];
    for (e, &(j, _, _)) in ends.iter().enumerate() {
        for &r in &crow[cstart[j]..cstart[j + 1]] {
            if deg[r].is_some() {
                continue;
            }
            if let Some(t) = resource_row(v, r, j, &is_arc) {
                rel[e].push(t);
                continue;
            }
            match bound_row(v, r, j, &is_arc, (&elo, &eup)) {
                Some(Ok(t)) => {
                    bnds[e].push(t);
                    continue;
                }
                Some(Err(why)) => return Err(why),
                None => {}
            }
            // a subtour, two-cycle or cut-set row: arcs only, one coefficient. A row that
            // weighs arcs differently (a knapsack over arcs) is not a routing rule.
            let a0 = v.arv[v.ars[r]];
            let uniform = (v.ars[r]..v.ars[r + 1]).all(|k| is_arc[v.ari[k]] && v.arv[k] == a0);
            if !uniform {
                return Err("an arc lies in a row that is neither degree, resource nor arcs-only");
            }
            if !seen_arc_row[r] {
                seen_arc_row[r] = true;
                arc_rows.push(r);
            }
        }
    }
    let have_res = rel.iter().any(|x| !x.is_empty());
    if !have_res && arc_rows.is_empty() {
        return Err("no subtour elimination: an assignment model");
    }
    // orientation: with `false` rows as out-rows, the tail column of a resource row belongs to
    // one out-row only
    let orient = |out_side: bool| -> Option<(HashMap<usize, usize>, HashMap<usize, usize>)> {
        let (mut tail_of, mut head_of) = (HashMap::new(), HashMap::new()); // var -> row
        for (e, &(_, a, b)) in ends.iter().enumerate() {
            let (o, i) = if side[&a] == out_side { (a, b) } else { (b, a) };
            for &(p, q, _) in &rel[e] {
                if *tail_of.entry(p).or_insert(o) != o || *head_of.entry(q).or_insert(i) != i {
                    return None;
                }
            }
        }
        Some((tail_of, head_of))
    };
    let (out_side, tail_of, head_of) = if !have_res {
        (false, HashMap::new(), HashMap::new())
    } else {
        match (orient(false), orient(true)) {
            (Some((t, h)), None) => (false, t, h),
            (None, Some((t, h))) => (true, t, h),
            _ => return Err("resource rows do not orient the arcs"),
        }
    };
    let mut outs: Vec<usize> = keys
        .iter()
        .copied()
        .filter(|r| side[r] == out_side)
        .collect();
    let mut ins: Vec<usize> = keys
        .iter()
        .copied()
        .filter(|r| side[r] != out_side)
        .collect();
    outs.sort_unstable();
    ins.sort_unstable();
    if outs.len() != ins.len() {
        return Err("out-rows and in-rows differ in number");
    }
    // pair out-rows with in-rows through shared resource columns
    let mut pair: HashMap<usize, usize> = HashMap::new(); // out-row -> in-row
    let mut paired_in: HashMap<usize, usize> = HashMap::new();
    let mut vars: Vec<usize> = tail_of.keys().copied().collect();
    vars.sort_unstable();
    for p in vars {
        if let Some(&i) = head_of.get(&p) {
            let o = tail_of[&p];
            if *pair.entry(o).or_insert(i) != i || *paired_in.entry(i).or_insert(o) != o {
                return Err("resource columns pair rows inconsistently");
            }
        }
    }
    // rows left: pair by the missing self-loop (complete graphs)
    let lo: Vec<usize> = outs
        .iter()
        .copied()
        .filter(|r| !pair.contains_key(r))
        .collect();
    let li: Vec<usize> = ins
        .iter()
        .copied()
        .filter(|r| !paired_in.contains_key(r))
        .collect();
    if lo.len() == 1 && li.len() == 1 {
        pair.insert(lo[0], li[0]);
    } else if !lo.is_empty() {
        let mut reach: HashMap<usize, Vec<usize>> = HashMap::new();
        for &(_, a, b) in &ends {
            let (o, i) = if side[&a] == out_side { (a, b) } else { (b, a) };
            reach.entry(o).or_default().push(i);
        }
        for &o in &lo {
            let r = &reach[&o];
            let missing: Vec<usize> = li.iter().copied().filter(|i| !r.contains(i)).collect();
            if missing.len() != 1 || paired_in.contains_key(&missing[0]) {
                return Err("cannot tell which out-row and in-row are one node");
            }
            paired_in.insert(missing[0], o);
            pair.insert(o, missing[0]);
        }
    }
    let nn = outs.len();
    if nn > MAX_NODES {
        return Err("too many nodes");
    }
    // the depot: the one node whose degree bounds are not [1, 1]; else, for a single tour, the
    // node without resource columns, else the first
    let unit = |r: usize| {
        let d = deg[r].as_ref().unwrap();
        d.lo == 1.0 && d.up == 1.0 && d.fleet.is_none()
    };
    let not_unit: Vec<usize> = outs
        .iter()
        .copied()
        .filter(|&o| !unit(o) || !unit(pair[&o]))
        .collect();
    let depot_out = match not_unit.len() {
        1 => not_unit[0],
        0 => outs
            .iter()
            .copied()
            .find(|o| !tail_of.values().any(|r| r == o))
            .unwrap_or(outs[0]),
        _ => return Err("more than one depot"),
    };
    let depot_in = pair[&depot_out];
    // node numbering: depot 0, customers in out-row order
    let mut node_of_out: HashMap<usize, usize> = HashMap::new();
    let mut node_of_in: HashMap<usize, usize> = HashMap::new();
    node_of_out.insert(depot_out, 0);
    node_of_in.insert(depot_in, 0);
    let mut next = 1;
    for &o in &outs {
        if o != depot_out {
            node_of_out.insert(o, next);
            node_of_in.insert(pair[&o], next);
            next += 1;
        }
    }
    // fleet bounds from the depot rows
    let (dout, din) = (
        deg[depot_out].as_ref().unwrap(),
        deg[depot_in].as_ref().unwrap(),
    );
    let lo_k = dout.lo.max(din.lo).max(1.0);
    let up_k = dout.up.min(din.up).min(nn as f64 - 1.0);
    if lo_k > up_k + 1e-9 {
        return Err("no route count fits the depot rows");
    }
    let fleet = match (dout.fleet, din.fleet) {
        (Some(k), _) | (None, Some(k)) => {
            let r = if dout.fleet.is_some() {
                depot_out
            } else {
                depot_in
            };
            // sum x - a*k = a*off over the row; off = row bound / a
            let (s, e) = (v.ars[r], v.ars[r + 1]);
            let a = (s..e).find(|&t| v.ari[t] != k).map(|t| v.arv[t]).unwrap();
            Some((k, v.rlo[r] / a))
        }
        _ => None,
    };
    if dout.fleet.is_some() && din.fleet.is_some() && dout.fleet != din.fleet {
        return Err("two fleet columns");
    }
    // resource columns, cost matrix
    let mut rvar_ix: HashMap<usize, usize> = HashMap::new();
    let mut rvar = Vec::new();
    let mut cost = vec![f64::INFINITY; nn * nn];
    let mut col = vec![NONE; nn * nn];
    let mut per_arc: Vec<Vec<Res>> = vec![Vec::new(); nn * nn];
    let mut per_bnd: Vec<(usize, Bnd)> = Vec::new();
    for (e, &(j, a, b)) in ends.iter().enumerate() {
        let (o, i) = if side[&a] == out_side { (a, b) } else { (b, a) };
        let (s, t) = (node_of_out[&o], node_of_in[&i]);
        if s == t {
            return Err("a self-loop arc");
        }
        if v.dom_upper[j] < 0.5 {
            continue; // fixed out
        }
        if v.dom_lower[j] > 0.5 {
            return Err("an arc fixed to one");
        }
        let ix = s * nn + t;
        if col[ix] != NONE {
            return Err("two columns for one arc");
        }
        col[ix] = j;
        cost[ix] = v.cost[j];
        for &(p, q, d) in &rel[e] {
            let mut id = |c: usize| {
                *rvar_ix.entry(c).or_insert_with(|| {
                    rvar.push(c);
                    rvar.len() - 1
                })
            };
            let (p, q) = (id(p), id(q));
            per_arc[ix].push(Res { p, q, d });
        }
        for &(w, lo, up) in &bnds[e] {
            // the column of a customer at an end of the arc (see the header); a column shared
            // by routes, or one a later arc reads before this one raises it, would make the
            // check of a single route inexact
            let node = tail_of
                .get(&w)
                .map(|r| node_of_out[r])
                .or_else(|| head_of.get(&w).map(|r| node_of_in[r]));
            if !node.is_some_and(|c| c != 0 && (c == s || c == t)) {
                return Err("an arc's bound row is on a column of no customer at its ends");
            }
            let w = *rvar_ix.entry(w).or_insert_with(|| {
                rvar.push(w);
                rvar.len() - 1
            });
            per_bnd.push((ix, Bnd { w, lo, up }));
        }
    }
    // the objective must be the arc costs (plus a cost per route)
    let route_cost = fleet.map_or(0.0, |(k, _)| v.cost[k]);
    for j in 0..v.n {
        if !is_arc[j] && Some(j) != fleet.map(|f| f.0) && v.cost[j] != 0.0 {
            return Err("a column other than an arc has a cost");
        }
    }
    let mut rstart = Vec::with_capacity(nn * nn + 1);
    let mut res = Vec::new();
    rstart.push(0);
    for r in per_arc {
        res.extend(r);
        rstart.push(res.len());
    }
    if fleet.is_some_and(|(k, _)| rvar_ix.contains_key(&k)) {
        return Err("the fleet column is also bounded by an arc row");
    }
    per_bnd.sort_by_key(|&(ix, _)| ix);
    let mut bstart = Vec::new();
    if !per_bnd.is_empty() {
        bstart = vec![0usize; nn * nn + 1];
        for &(ix, _) in &per_bnd {
            bstart[ix + 1] += 1;
        }
        for i in 0..nn * nn {
            bstart[i + 1] += bstart[i];
        }
    }
    let bnd: Vec<Bnd> = per_bnd.into_iter().map(|(_, b)| b).collect();
    // earliest values start at the lower bound; an unbounded one starts where the point's base
    // puts every free column (zero, or the upper bound below it)
    let rlo = rvar
        .iter()
        .map(|&c| {
            let lo = elo[c];
            if lo.is_finite() { lo } else { eup[c].min(0.0) }
        })
        .collect();
    let rup = rvar.iter().map(|&c| eup[c]).collect();
    let mut symmetric = true;
    for i in 0..nn {
        for j in (i + 1)..nn {
            let (a, b) = (cost[i * nn + j], cost[j * nn + i]);
            if a.is_finite() && b.is_finite() && (a - b).abs() > 1e-9 * (1.0 + a.abs()) {
                symmetric = false;
            }
        }
    }
    // two-cycle rows through the depot forbid a route with one customer
    let mut lone = vec![true; nn];
    for &r in &arc_rows {
        let (s, e) = (v.ars[r], v.ars[r + 1]);
        if e - s != 2 {
            continue;
        }
        let (a, b) = (v.ari[s], v.ari[s + 1]);
        let (mut lo2, mut up2) = (v.rlo[r] / v.arv[s], v.rup[r] / v.arv[s]);
        if v.arv[s] < 0.0 {
            std::mem::swap(&mut lo2, &mut up2);
        }
        if up2 >= 2.0 - 1e-9 && lo2 <= 2.0 + 1e-9 {
            continue;
        }
        for c in 1..nn {
            let (o, i) = (col[c], col[c * nn]);
            if (o == a && i == b) || (o == b && i == a) {
                lone[c] = false;
            }
        }
    }
    Ok(Routing {
        nn,
        cost,
        col,
        vcol: Vec::new(),
        rstart,
        res,
        bstart,
        bnd,
        rvar,
        rlo,
        rup,
        kmin: lo_k.ceil() as usize,
        kmax: up_k.floor() as usize,
        fleet,
        route_cost,
        symmetric,
        arc_rows,
        lone,
    })
}
