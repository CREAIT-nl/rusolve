//! Routing formulations other than the plain two-index form of `detect.rs`, each read into the
//! same `Routing`. Detection only, so no option of its own; `detect` calls `detect_other` when
//! the two-index rules decline. Sources: Toth and Vigo, "Vehicle Routing: Problems, Methods, and
//! Applications", 2nd ed., SIAM 2014, chapters 1 and 2.
//!
//! - **Lifted Miller-Tucker-Zemlin rows** (Desrochers and Laporte, "Improvements and extensions
//!   to the Miller-Tucker-Zemlin subtour elimination constraints", Operations Research Letters
//!   10 (1991) 27-36): a resource row holds the arc `x_ij` and, with a smaller coefficient, the
//!   opposite arc `x_ji`. The lifting term only tightens the row for `x_ji = 1`, where it
//!   forces the resource to be exactly the earliest value; the row is read without it, and the
//!   term is kept only when the opposite arc's own row and the resource bounds imply it at the
//!   earliest values (`lifted`), so the earliest values of the search satisfy the original row.
//! - **Single-commodity flow** (Gavish and Graves, "The travelling salesman problem and related
//!   problems", MIT Operations Research Center working paper OR-078-78, 1978; Gouveia, "A result
//!   on projection for the vehicle routing problem", European Journal of Operational Research
//!   85 (1995) 610-624): a continuous flow `f_ij <= Q x_ij` (or `(Q - q_i) x_ij` between
//!   customers; `Q` out of the depot), optionally `f_ij >= l x_ij` with `l <= q_j`, per arc and
//!   conservation `sum_i f_ij - sum_k f_jk = q_j` at each customer (or the opposite sign). The
//!   load becomes a *virtual* resource (`Routing::rvar` entry with column `NONE`, bounds
//!   `[q_j, Q]`, `d = q_head`): a route is feasible when its load is at most `Q`. The flow
//!   columns are not set by `point`; the LP completion at submission solves for them. The
//!   model is rewritten for `detect_two_index`: flow, link and conservation rows are blanked and
//!   one load row per customer arc is added, over columns appended after the model's own.
//! - **Three-index vehicle form** (Toth and Vigo, chapter 1): one arc column per vehicle
//!   `x_ijk`, a visit row per customer over all vehicles, flow conservation per customer and
//!   vehicle, a capacity row per vehicle and optionally a depot row per vehicle. The vehicles
//!   are the components of the conservation rows; the columns of an arc go into
//!   `Routing::vcol` one per vehicle, and `point` puts each route on a vehicle that has all its
//!   arcs, the vehicles a depot row forces out first. Vehicles must be identical (same arc
//!   costs, same capacity).
//!
//! - **Merged depot rows**: presolve can subtract the depot's out-row from its in-row when both
//!   carry the same fleet column, leaving `sum x_0j - sum x_j0 = 0` with the fleet column and its
//!   bound gone. The row is split back into an out-row and an in-row, each `sum >= 0` (the
//!   route count is free, as the dropped bound was implied): every route set has equal sums,
//!   so what the search builds satisfies the merged row.
//!
//! Every reading is checked against the model's own rows when a point is submitted
//! (`try_solution`, else the LP completion), so a reading that misses a row costs a rejected
//! point and nothing else. The undirected two-index form (Laporte, Nobert and Desrochers,
//! Operations Research 33 (1985) 1050-1073) is not read.
//!
//! One pass over the matrix (`scan`) decides which readings are worth their own passes, so a
//! model of another kind is declined in O(nnz) without allocating.
//!
//! The model point of a solution is built by `point()` in `mod.rs`, the one other place this
//! lane edits.

use std::collections::HashMap;

use super::detect::{self, NONE, Res, Routing, is_bin};
use crate::mip::prod_ls::view::ModelView;

const EPS: f64 = 1e-9;

/// The routing structure of a model in one of the formulations above, or why not.
pub(super) fn detect_other(v: &ModelView) -> Result<Routing, &'static str> {
    let sh = scan(v);
    let mut why = "no other routing formulation";
    if sh.bal == 1 {
        match depot_balance(v) {
            Ok(g) => return Ok(g),
            Err(w) => why = w,
        }
    }
    if sh.lifted > 0 {
        match lifted(v) {
            Ok(g) => return Ok(g),
            Err(w) => why = w,
        }
    }
    if sh.links > 0 && sh.cons >= 3 {
        match flow(v) {
            Ok(g) => return Ok(g),
            Err(w) => why = w,
        }
    }
    if sh.bal >= 4 {
        match three_index(v) {
            Ok(g) => return Ok(g),
            Err(w) => why = w,
        }
    }
    Err(why)
}

/// Counts of the row shapes the readings look for.
#[derive(Default)]
struct Shape {
    /// Four entries: two binaries and two others.
    lifted: usize,
    /// Two entries: a binary and a non-integer column.
    links: usize,
    /// Equality rows over non-integer columns only.
    cons: usize,
    /// Equalities with right-hand side zero over binaries with coefficients of both signs.
    bal: usize,
}

fn scan(v: &ModelView) -> Shape {
    let mut sh = Shape::default();
    for r in 0..v.m {
        let (s, e) = (v.ars[r], v.ars[r + 1]);
        let len = e - s;
        if len < 2 {
            continue;
        }
        let bins = (s..e).filter(|&k| is_bin(v, v.ari[k])).count();
        if len == 4 && bins == 2 {
            sh.lifted += 1;
        }
        if len == 2 && bins == 1 && (s..e).any(|k| !v.integer[v.ari[k]]) {
            sh.links += 1;
        }
        let eq = v.rlo[r] == v.rup[r];
        if eq && (s..e).all(|k| !v.integer[v.ari[k]]) {
            sh.cons += 1;
        }
        if eq && v.rlo[r] == 0.0 && bins == len {
            let (mut pos, mut neg) = (false, false);
            for k in s..e {
                pos |= v.arv[k] == 1.0;
                neg |= v.arv[k] == -1.0;
            }
            sh.bal += (pos && neg) as usize;
        }
    }
    sh
}

/// The model with some rows replaced and columns appended (continuous, cost zero).
fn rebuilt(
    v: &ModelView,
    rows: (Vec<usize>, Vec<usize>, Vec<f64>),
    bounds: (Vec<f64>, Vec<f64>),
    extra: &[(f64, f64)],
) -> ModelView {
    let (ars, ari, arv) = rows;
    let n = v.n + extra.len();
    let ext = |a: &[f64], f: &dyn Fn(&(f64, f64)) -> f64| {
        let mut x = a.to_vec();
        x.extend(extra.iter().map(f));
        x
    };
    let zeros = |a: &[f64]| {
        if a.is_empty() {
            Vec::new()
        } else {
            ext(a, &|_| 0.0)
        }
    };
    ModelView {
        n,
        m: ars.len() - 1,
        ars,
        ari,
        arv,
        rlo: bounds.0,
        rup: bounds.1,
        cost: ext(&v.cost, &|_| 0.0),
        col_lower: ext(&v.col_lower, &|e| e.0),
        col_upper: ext(&v.col_upper, &|e| e.1),
        dom_lower: ext(&v.dom_lower, &|e| e.0),
        dom_upper: ext(&v.dom_upper, &|e| e.1),
        integer: {
            let mut i = v.integer.clone();
            i.resize(n, false);
            i
        },
        inc: zeros(&v.inc),
        lp: zeros(&v.lp),
        feastol: v.feastol,
    }
}

/// The merged depot rows (see the header): the one balance row over binaries, split into the
/// out-row of its positive entries and the in-row of its negative ones, each `0 <= sum <= inf`,
/// and read as a two-index model.
fn depot_balance(v: &ModelView) -> Result<Routing, &'static str> {
    let r = (0..v.m)
        .find(|&r| {
            let (s, e) = (v.ars[r], v.ars[r + 1]);
            v.rlo[r] == 0.0
                && v.rup[r] == 0.0
                && e - s >= 2
                && (s..e).all(|k| is_bin(v, v.ari[k]) && v.arv[k].abs() == 1.0)
                && (s..e).any(|k| v.arv[k] > 0.0)
                && (s..e).any(|k| v.arv[k] < 0.0)
        })
        .ok_or("the balance row is not over unit coefficients")?;
    // row `r` keeps its positive entries (coefficient one); the negative ones form a new last row
    let (mut ars, mut ari, mut arv) = (vec![0usize], Vec::new(), Vec::new());
    for row in 0..v.m {
        for k in v.ars[row]..v.ars[row + 1] {
            if row == r && v.arv[k] < 0.0 {
                continue;
            }
            ari.push(v.ari[k]);
            arv.push(if row == r { 1.0 } else { v.arv[k] });
        }
        ars.push(ari.len());
    }
    for k in v.ars[r]..v.ars[r + 1] {
        if v.arv[k] < 0.0 {
            ari.push(v.ari[k]);
            arv.push(1.0);
        }
    }
    ars.push(ari.len());
    let (mut rlo, mut rup) = (v.rlo.clone(), v.rup.clone());
    rlo[r] = 0.0;
    rup[r] = f64::INFINITY;
    rlo.push(0.0);
    rup.push(f64::INFINITY);
    let nv = rebuilt(v, (ars, ari, arv), (rlo, rup), &[]);
    let g = detect::detect_two_index(&nv)?;
    // the two halves must be the depot's out-row and in-row, so every route meets each once and
    // the merged row holds; a half read as an arcs-only row (`sum >= 0`, always true) would let
    // the search ignore it. Columns fixed at zero stay at zero in the point.
    let half = |pos: bool| {
        let mut c: Vec<usize> = (v.ars[r]..v.ars[r + 1])
            .filter(|&k| (v.arv[k] > 0.0) == pos && v.dom_upper[v.ari[k]] >= 0.5)
            .map(|k| v.ari[k])
            .collect();
        c.sort_unstable();
        c
    };
    let depot = |out: bool| {
        let mut c: Vec<usize> = (1..g.nn)
            .map(|j| if out { g.col[j] } else { g.col[j * g.nn] })
            .filter(|&c| c != NONE)
            .collect();
        c.sort_unstable();
        c
    };
    let (p, q, o, i) = (half(true), half(false), depot(true), depot(false));
    if !((p == o && q == i) || (p == i && q == o)) {
        return Err("the balance row is not the depot's out-row and in-row");
    }
    Ok(g)
}

/// A row in `<=` form: `(sign, rhs)` with the row read as `sign * a x <= rhs`; `None` for a
/// two-sided or free row.
fn one_sided(v: &ModelView, r: usize) -> Option<(f64, f64)> {
    if v.rup[r].is_finite() && !v.rlo[r].is_finite() {
        Some((1.0, v.rup[r]))
    } else if v.rlo[r].is_finite() && !v.rup[r].is_finite() {
        Some((-1.0, -v.rlo[r]))
    } else {
        None
    }
}

/// A lifting term found in a resource row: the dropped arc and the relation the row gives it.
struct Lift {
    x2: usize,
    /// The resource columns of the row: `w_q >= w_p + d` when `x2 = 1`.
    p: usize,
    q: usize,
    d: f64,
}

/// Splits the lifting term off a four-entry row `a w_p - a w_q + M1 x1 + M2 x2 <= R` with
/// `M1 > M2 > 0` after the sign of the row is fixed: the row without `x2` and the term.
#[allow(clippy::type_complexity)]
fn lift_split(v: &ModelView, r: usize) -> Option<([(usize, f64); 3], Lift)> {
    let (s, e) = (v.ars[r], v.ars[r + 1]);
    let (sg, rhs) = one_sided(v, r)?;
    let (mut bins, mut others) = (Vec::with_capacity(2), Vec::with_capacity(2));
    for k in s..e {
        let ent = (v.ari[k], sg * v.arv[k]);
        if is_bin(v, ent.0) {
            bins.push(ent);
        } else {
            others.push(ent);
        }
    }
    if bins.len() != 2 || others.len() != 2 || others[0].1 != -others[1].1 || others[0].1 == 0.0 {
        return None;
    }
    let (keep, drop) = if bins[0].1 > bins[1].1 {
        (bins[0], bins[1])
    } else {
        (bins[1], bins[0])
    };
    if drop.1 <= 0.0 || keep.1 - drop.1 <= EPS * (1.0 + keep.1.abs()) {
        return None;
    }
    let (pe, qe) = if others[0].1 > 0.0 {
        (others[0], others[1])
    } else {
        (others[1], others[0])
    };
    // the kept row in its original sign, so the detection reads it as before
    let orig = |ent: (usize, f64)| (ent.0, sg * ent.1);
    Some((
        [orig(keep), orig(pe), orig(qe)],
        Lift {
            x2: drop.0,
            p: pe.0,
            q: qe.0,
            d: (drop.1 - rhs) / pe.1,
        },
    ))
}

/// Lifted Miller-Tucker-Zemlin rows: read without the lifting terms, then check that every
/// term is implied by the opposite arc's own row.
fn lifted(v: &ModelView) -> Result<Routing, &'static str> {
    let (mut ars, mut ari, mut arv) = (vec![0usize], Vec::new(), Vec::new());
    let mut lifts = Vec::new();
    for r in 0..v.m {
        let (s, e) = (v.ars[r], v.ars[r + 1]);
        match (e - s == 4).then(|| lift_split(v, r)).flatten() {
            Some((ents, lift)) => {
                for (j, a) in ents {
                    ari.push(j);
                    arv.push(a);
                }
                lifts.push(lift);
            }
            None => {
                ari.extend_from_slice(&v.ari[s..e]);
                arv.extend_from_slice(&v.arv[s..e]);
            }
        }
        ars.push(ari.len());
    }
    if lifts.is_empty() {
        return Err("no lifted resource rows");
    }
    let nv = rebuilt(v, (ars, ari, arv), (v.rlo.clone(), v.rup.clone()), &[]);
    let g = detect::detect_two_index(&nv)?;
    // arc of each column; a dropped arc fixed out of the model has none and the term is moot
    let mut arc_of: HashMap<usize, usize> = HashMap::new();
    for (a, &c) in g.col.iter().enumerate() {
        if c != NONE {
            arc_of.insert(c, a);
        }
    }
    let rv: HashMap<usize, usize> = g.rvar.iter().enumerate().map(|(i, &c)| (c, i)).collect();
    for l in &lifts {
        let Some(&a) = arc_of.get(&l.x2) else {
            continue;
        };
        // The dropped arc runs from the node of `w_q` to the node of `w_p`, and the term asks
        // `w_p <= w_q - d` when it is used. Along a route the earliest value of `w_p` is the
        // largest of its lower bound and `w_src + d'` over the relations of that arc into `w_p`.
        // The term holds for every such value when each relation comes from `w_q` with
        // `d' <= -d` and the lower bound of `w_p` is at most that of `w_q` minus `d`. Both ends
        // must be customers: a depot column is shared by every route.
        let (i, j) = (a / g.nn, a % g.nn);
        let (Some(&ip), Some(&iq)) = (rv.get(&l.p), rv.get(&l.q)) else {
            return Err("a lifting term is not implied by the opposite arc");
        };
        let tol = |d: f64| EPS * (1.0 + d.abs());
        let into: Vec<_> = g.arc_res(i, j).iter().filter(|x| x.q == ip).collect();
        let implied = i != 0
            && j != 0
            && !into.is_empty()
            && into.iter().all(|x| x.p == iq && x.d + l.d <= tol(x.d))
            && g.rlo[ip] <= g.rlo[iq] - l.d + tol(g.rlo[ip]);
        if !implied {
            return Err("a lifting term is not implied by the opposite arc");
        }
    }
    Ok(g)
}

/// Reads a two-entry row `f - c x <= 0` (upper link, `c > 0`) or `l x - f <= 0` (lower link)
/// between a flow column and an arc binary: `(f, upper, c)`.
fn link_shape(
    v: &ModelView,
    r: usize,
    flow_col: &dyn Fn(usize) -> bool,
) -> Option<(usize, bool, f64)> {
    let k = v.ars[r];
    let ((j0, a0), (j1, a1)) = ((v.ari[k], v.arv[k]), (v.ari[k + 1], v.arv[k + 1]));
    let ((f, af), (_, ax)) = if is_bin(v, j1) && flow_col(j0) {
        ((j0, a0), (j1, a1))
    } else if is_bin(v, j0) && flow_col(j1) {
        ((j1, a1), (j0, a0))
    } else {
        return None;
    };
    let (sg, rhs) = one_sided(v, r)?;
    if rhs.abs() > EPS {
        return None;
    }
    let (af, ax) = (sg * af, sg * ax);
    if af > 0.0 && ax < 0.0 {
        Some((f, true, -ax / af))
    } else if af < 0.0 && ax > 0.0 {
        Some((f, false, ax / -af))
    } else {
        None
    }
}

/// Single-commodity flow, rewritten into the two-index form with load rows.
fn flow(v: &ModelView) -> Result<Routing, &'static str> {
    let flow_col = |j: usize| !v.integer[j] && v.dom_lower[j] > -EPS;
    // link[f] = (arc column, bound coefficient) of the upper link of flow column f
    let mut link = vec![(NONE, 0.0f64); v.n];
    let mut blank = vec![false; v.m];
    let mut lower: Vec<(usize, usize, f64)> = Vec::new();
    let mut upper = Vec::new();
    let mut cons = Vec::new();
    for r in 0..v.m {
        let (s, e) = (v.ars[r], v.ars[r + 1]);
        if e - s == 2 {
            if let Some((f, up, c)) = link_shape(v, r, &flow_col) {
                if up {
                    let x = if v.ari[s] == f {
                        v.ari[s + 1]
                    } else {
                        v.ari[s]
                    };
                    if link[f].0 != NONE {
                        return Err("two upper links for one flow column");
                    }
                    link[f] = (x, c);
                    upper.push(f);
                    blank[r] = true;
                } else {
                    lower.push((r, f, c));
                }
            }
        } else if e - s >= 2
            && v.rlo[r] == v.rup[r]
            && v.rlo[r].is_finite()
            && (s..e).all(|k| flow_col(v.ari[k]) && v.arv[k].abs() == 1.0)
        {
            cons.push(r);
            blank[r] = true;
        }
    }
    for &(r, f, _) in &lower {
        if link[f].0 != NONE {
            blank[r] = true;
        }
    }
    if upper.is_empty() || cons.len() < 3 {
        return Err("no flow rows");
    }
    // the sign of the customers' demands; the depot's row, if any, has the other one
    let pos = cons.iter().filter(|&&r| v.rlo[r] > EPS).count();
    let neg = cons.iter().filter(|&&r| v.rlo[r] < -EPS).count();
    let sgn = match pos.cmp(&neg) {
        std::cmp::Ordering::Greater => 1.0,
        std::cmp::Ordering::Less => -1.0,
        std::cmp::Ordering::Equal => return Err("flow conservation rows do not fix a sign"),
    };
    let mut node = vec![NONE; v.m];
    let mut demand: Vec<f64> = Vec::new();
    let mut depot_row = NONE;
    for &r in &cons {
        let d = sgn * v.rlo[r];
        if d < -EPS {
            if depot_row != NONE {
                return Err("two depot flow rows");
            }
            depot_row = r;
        } else {
            node[r] = demand.len();
            demand.push(d.max(0.0));
        }
    }
    // the row each flow column enters (coefficient +1 after the sign) and leaves
    let (mut head, mut tail) = (vec![NONE; v.n], vec![NONE; v.n]);
    for &r in &cons {
        for k in v.ars[r]..v.ars[r + 1] {
            let f = v.ari[k];
            if link[f].0 == NONE {
                return Err("a flow column has no upper link");
            }
            let slot = if sgn * v.arv[k] > 0.0 {
                &mut head[f]
            } else {
                &mut tail[f]
            };
            if *slot != NONE {
                return Err("a flow column enters or leaves twice");
            }
            *slot = r;
        }
    }
    let cap = upper.iter().map(|&f| link[f].1).fold(0.0, f64::max);
    if demand.iter().any(|&q| q > cap + EPS * (1.0 + cap)) {
        return Err("a demand exceeds the capacity");
    }
    let tol = EPS * (1.0 + cap);
    let cust = |r: usize| r != NONE && node[r] != NONE;
    // With the rows' sign fixed, the flow on a used arc into customer `h` is the load of `h` and
    // of the customers after it on the route (read in the direction the sign gives), so it can
    // be as small as `q_h` (the last customer) and as large as `Q`, or `Q - q_t` after customer
    // `t`; a flow into the depot can be zero. Bounds tighter than these would cut routes the
    // load rows below accept, so they decline the model.
    for &(_, f, l) in &lower {
        if link[f].0 == NONE {
            continue;
        }
        let least = if cust(head[f]) {
            demand[node[head[f]]]
        } else {
            0.0
        };
        if l > least + tol {
            return Err("a flow lower bound exceeds the demand it carries");
        }
    }
    // customer arcs with a flow column: the load rows `w_t - w_h + Q x <= Q - q_h`
    let mut rel: Vec<(usize, usize, usize)> = Vec::new();
    for &f in &upper {
        let (t, h) = (tail[f], head[f]);
        let (x, c) = link[f];
        if !cust(h) {
            continue;
        }
        if !cust(t) {
            // an arc out of the depot carries the whole load of its route
            if c < cap - tol {
                return Err("a flow bound out of the depot is below Q");
            }
            continue;
        }
        let qt = demand[node[t]];
        if (c - cap).abs() > tol && (c - (cap - qt)).abs() > tol {
            return Err("a flow bound is neither Q nor Q - q_i");
        }
        rel.push((x, node[t], node[h]));
    }
    if rel.is_empty() {
        return Err("no customer arc carries a flow");
    }
    let (mut ars, mut ari, mut arv) = (vec![0usize], Vec::new(), Vec::new());
    let (mut rlo, mut rup) = (Vec::new(), Vec::new());
    for r in 0..v.m {
        if !blank[r] {
            let (s, e) = (v.ars[r], v.ars[r + 1]);
            ari.extend_from_slice(&v.ari[s..e]);
            arv.extend_from_slice(&v.arv[s..e]);
        }
        ars.push(ari.len());
        rlo.push(v.rlo[r]);
        rup.push(v.rup[r]);
    }
    for &(x, t, h) in &rel {
        ari.extend_from_slice(&[v.n + t, v.n + h, x]);
        arv.extend_from_slice(&[1.0, -1.0, cap]);
        ars.push(ari.len());
        rlo.push(f64::NEG_INFINITY);
        rup.push(cap - demand[h]);
    }
    let extra: Vec<(f64, f64)> = demand.iter().map(|&q| (q, cap)).collect();
    let nv = rebuilt(v, (ars, ari, arv), (rlo, rup), &extra);
    let mut g = detect::detect_two_index(&nv)?;
    // the load columns exist only in the rewritten model: virtual resources
    for c in g.rvar.iter_mut().filter(|c| **c >= v.n) {
        *c = NONE;
    }
    Ok(g)
}

/// What a column of the vehicle form is: its conservation rows (`-1` side the tail, `+1` side
/// the head) and vehicle.
#[derive(Clone, Copy)]
struct Arc3 {
    col: usize,
    minus: usize,
    plus: usize,
    veh: usize,
}

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// The three-index vehicle form.
fn three_index(v: &ModelView) -> Result<Routing, &'static str> {
    let row = |r: usize| v.ars[r]..v.ars[r + 1];
    // column -> (row, entry), so a column's coefficient in a row is read without a row scan
    let mut cstart = vec![0usize; v.n + 1];
    for &j in &v.ari {
        cstart[j + 1] += 1;
    }
    for j in 0..v.n {
        cstart[j + 1] += cstart[j];
    }
    let mut fill = cstart.clone();
    let mut crow = vec![(0usize, 0usize); v.ari.len()];
    for r in 0..v.m {
        for k in row(r) {
            crow[fill[v.ari[k]]] = (r, k);
            fill[v.ari[k]] += 1;
        }
    }
    // conservation rows: equality zero over binaries with coefficients +1 and -1
    let mut is_bal = vec![false; v.m];
    for (r, b) in is_bal.iter_mut().enumerate() {
        let (mut pos, mut neg) = (false, false);
        let mut all = v.rlo[r] == 0.0 && v.rup[r] == 0.0 && v.ars[r + 1] - v.ars[r] >= 2;
        for k in row(r) {
            all &= is_bin(v, v.ari[k]) && v.arv[k].abs() == 1.0;
            pos |= v.arv[k] == 1.0;
            neg |= v.arv[k] == -1.0;
        }
        *b = all && pos && neg;
    }
    // arcs: binaries in one or two conservation rows, opposite signs
    let mut arcs: Vec<Arc3> = Vec::new();
    let mut arc_ix = vec![NONE; v.n];
    let mut parent: Vec<usize> = (0..v.m).collect();
    for j in 0..v.n {
        if !is_bin(v, j) {
            continue;
        }
        let (mut minus, mut plus) = (NONE, NONE);
        for &(r, k) in &crow[cstart[j]..cstart[j + 1]] {
            if !is_bal[r] {
                continue;
            }
            let a = v.arv[k];
            let slot = if a > 0.0 { &mut plus } else { &mut minus };
            if *slot != NONE {
                return Err("an arc column in two conservation rows of one sign");
            }
            *slot = r;
        }
        if minus == NONE && plus == NONE {
            continue;
        }
        if minus != NONE && plus != NONE {
            let (a, b) = (find(&mut parent, minus), find(&mut parent, plus));
            parent[a] = b;
        }
        arc_ix[j] = arcs.len();
        arcs.push(Arc3 {
            col: j,
            minus,
            plus,
            veh: NONE,
        });
    }
    // vehicles: components of the conservation rows, in row order
    let mut comp = vec![NONE; v.m];
    let mut root_comp: HashMap<usize, usize> = HashMap::new();
    for r in (0..v.m).filter(|&r| is_bal[r]) {
        let root = find(&mut parent, r);
        let next = root_comp.len();
        comp[r] = *root_comp.entry(root).or_insert(next);
    }
    let kveh = root_comp.len();
    if kveh < 2 {
        return Err("fewer than two vehicles");
    }
    for a in &mut arcs {
        a.veh = comp[if a.minus != NONE { a.minus } else { a.plus }];
    }
    let comp_span = |r: usize| -> Option<Vec<usize>> {
        let mut cs: Vec<usize> = Vec::new();
        for k in row(r) {
            let a = arc_ix[v.ari[k]];
            if a == NONE {
                return None;
            }
            if !cs.contains(&arcs[a].veh) {
                cs.push(arcs[a].veh);
            }
        }
        Some(cs)
    };
    // visit rows: one per customer, spanning vehicles, `= 1` over arc binaries of one weight
    let unit = |r: usize| -> bool {
        let (s, e) = (v.ars[r], v.ars[r + 1]);
        if e - s < 2 || is_bal[r] {
            return false;
        }
        let a = v.arv[s];
        a != 0.0
            && (v.rlo[r] / a - 1.0).abs() < EPS
            && (v.rup[r] / a - 1.0).abs() < EPS
            && row(r).all(|k| v.arv[k] == a && is_bin(v, v.ari[k]))
    };
    let mut visits: Vec<usize> = Vec::new();
    let mut is_visit = vec![false; v.m];
    for r in 0..v.m {
        if unit(r) {
            match comp_span(r) {
                Some(cs) if cs.len() >= 2 => {
                    visits.push(r);
                    is_visit[r] = true;
                }
                Some(_) => {}
                None => return Err("a unit row over a binary outside the arcs"),
            }
        }
    }
    if visits.len() < 2 {
        return Err("fewer than two visit rows");
    }
    // which end of an arc a visit row owns: the owner rows of its columns are one per vehicle
    let owner_ok = |r: usize, out: bool| -> bool {
        let mut seen = vec![NONE; kveh];
        for k in row(r) {
            let a = &arcs[arc_ix[v.ari[k]]];
            let o = if out { a.minus } else { a.plus };
            if o == NONE || (seen[a.veh] != NONE && seen[a.veh] != o) {
                return false;
            }
            seen[a.veh] = o;
        }
        true
    };
    let mut side: Option<bool> = None;
    for &r in &visits {
        let (o, i) = (owner_ok(r, true), owner_ok(r, false));
        match (o, i) {
            (false, false) => return Err("a visit row owns neither end of its arcs"),
            (true, false) | (false, true) => {
                if side.is_some_and(|s| s != o) {
                    return Err("visit rows own different ends");
                }
                side = Some(o);
            }
            (true, true) => {}
        }
    }
    let out = side.ok_or("visit rows do not say which end they own")?;
    // customers: the owner rows of each visit row; every other conservation row is the depot
    let mut node_of = vec![0usize; v.m];
    let mut claimed = vec![false; v.m];
    for (n, &r) in visits.iter().enumerate() {
        for k in row(r) {
            let a = &arcs[arc_ix[v.ari[k]]];
            let o = if out { a.minus } else { a.plus };
            if claimed[o] && node_of[o] != n + 1 {
                return Err("a conservation row belongs to two customers");
            }
            claimed[o] = true;
            node_of[o] = n + 1;
        }
    }
    // the depot has at most one conservation row per vehicle; a second unclaimed row is a
    // customer the visit rows do not reach, and reading it as the depot would join its arcs
    // to the depot's
    let mut depot_rows = vec![0usize; kveh];
    for r in (0..v.m).filter(|&r| is_bal[r] && !claimed[r]) {
        depot_rows[comp[r]] += 1;
        if depot_rows[comp[r]] > 1 {
            return Err("a vehicle has two conservation rows no visit row owns");
        }
    }
    let nn = visits.len() + 1;
    if nn > detect::MAX_NODES {
        return Err("too many nodes");
    }
    let node = |r: usize| if r == NONE { 0 } else { node_of[r] };
    // aggregate the arcs over vehicles
    let mut cost = vec![f64::INFINITY; nn * nn];
    let col = vec![NONE; nn * nn];
    let mut vcol: Vec<Vec<usize>> = vec![Vec::new(); nn * nn];
    let mut tails = vec![0usize; v.n];
    let mut heads = vec![0usize; v.n];
    for a in &arcs {
        let (s, t) = (node(a.minus), node(a.plus));
        if s == t {
            return Err("a self-loop arc");
        }
        tails[a.col] = s;
        heads[a.col] = t;
        if v.dom_upper[a.col] < 0.5 {
            continue;
        }
        if v.dom_lower[a.col] > 0.5 {
            return Err("an arc fixed to one");
        }
        let ix = s * nn + t;
        if vcol[ix].is_empty() {
            vcol[ix] = vec![NONE; kveh];
        }
        if vcol[ix][a.veh] != NONE {
            return Err("two columns for one arc and vehicle");
        }
        vcol[ix][a.veh] = a.col;
        if cost[ix].is_finite() {
            if (cost[ix] - v.cost[a.col]).abs() > EPS * (1.0 + cost[ix].abs()) {
                return Err("arc costs differ between vehicles");
            }
        } else {
            cost[ix] = v.cost[a.col];
        }
    }
    for j in 0..v.n {
        if arc_ix[j] == NONE && v.cost[j] != 0.0 {
            return Err("a column other than an arc has a cost");
        }
    }
    // the other rows: depot rows and one knapsack row per vehicle
    let mut demand = vec![f64::NAN; nn];
    let mut cap: Vec<Option<f64>> = vec![None; kveh];
    let (mut vlo, mut vup) = (vec![0.0f64; kveh], vec![f64::INFINITY; kveh]);
    for r in 0..v.m {
        if is_bal[r] || is_visit[r] {
            continue;
        }
        let (s, e) = (v.ars[r], v.ars[r + 1]);
        // a per-vehicle load or time row over resource columns: left to the LP completion
        if e - s == 3 && one_sided(v, r).is_some() {
            let bin = (s..e).map(|k| v.ari[k]).find(|&j| is_bin(v, j));
            let o: Vec<f64> = (s..e)
                .filter(|&k| !is_bin(v, v.ari[k]))
                .map(|k| v.arv[k])
                .collect();
            if o.len() == 2 && o[0] == -o[1] && bin.is_some_and(|j| arc_ix[j] != NONE) {
                continue;
            }
        }
        let Some(cs) = comp_span(r) else {
            return Err("a row holds a binary outside the arcs");
        };
        if cs.len() != 1 {
            return Err("a row spans vehicles and is not a visit row");
        }
        let k = cs[0];
        let a0 = v.arv[s];
        let uniform = row(r).all(|t| v.arv[t] == a0);
        let all_depot = |side: &[usize]| row(r).all(|t| side[v.ari[t]] == 0);
        if uniform && (all_depot(&tails) || all_depot(&heads)) {
            let (mut lo, mut up) = (v.rlo[r] / a0, v.rup[r] / a0);
            if a0 < 0.0 {
                std::mem::swap(&mut lo, &mut up);
            }
            vlo[k] = vlo[k].max(lo);
            vup[k] = vup[k].min(up);
            if vlo[k] > 1.0 + EPS {
                return Err("a vehicle must leave the depot more than once");
            }
            continue;
        }
        let Some((_, rhs)) = one_sided(v, r).filter(|x| x.0 > 0.0) else {
            return Err("a vehicle row that is neither depot, knapsack nor resource");
        };
        if cap[k].is_some() {
            return Err("two knapsack rows for one vehicle");
        }
        // demand per customer: the coefficient on the arcs leaving it (or entering it)
        let read = |side: &[usize]| -> Option<Vec<f64>> {
            let mut got = vec![f64::NAN; nn];
            for t in row(r) {
                let (n, a) = (side[v.ari[t]], v.arv[t]);
                if n == 0 || a <= 0.0 {
                    return None;
                }
                if got[n].is_nan() {
                    got[n] = a;
                } else if (got[n] - a).abs() > EPS * (1.0 + a) {
                    return None;
                }
            }
            Some(got)
        };
        let Some(got) = read(&tails).or_else(|| read(&heads)) else {
            return Err("a knapsack row is not a demand sum");
        };
        for (n, a) in got.into_iter().enumerate().filter(|x| !x.1.is_nan()) {
            if demand[n].is_nan() {
                demand[n] = a;
            } else if (demand[n] - a).abs() > EPS * (1.0 + a) {
                return Err("knapsack rows disagree on a demand");
            }
        }
        cap[k] = Some(rhs);
    }
    let q = cap[0].ok_or("a vehicle has no knapsack row")?;
    for c in &cap {
        match c {
            Some(c) if (c - q).abs() <= EPS * (1.0 + q.abs()) => {}
            Some(_) => return Err("vehicles differ in capacity"),
            None => return Err("a vehicle has no knapsack row"),
        }
    }
    if demand[1..].iter().any(|d| d.is_nan() || *d > q + EPS) {
        return Err("a demand is missing or exceeds the capacity");
    }
    demand[0] = 0.0;
    // `point` puts each route on the first free vehicle that has its arcs: the vehicles a depot
    // row forces out come first, so a solution with at least `kmin` routes uses all of them. A
    // vehicle that may not leave the depot has no usable columns.
    let mut order: Vec<usize> = (0..kveh).collect();
    order.sort_by_key(|&k| (vlo[k] < 0.5, k));
    for vc in vcol.iter_mut().filter(|c| !c.is_empty()) {
        *vc = order
            .iter()
            .map(|&k| if vup[k] < 0.5 { NONE } else { vc[k] })
            .collect();
    }
    let usable = vup.iter().filter(|&&u| u >= 0.5).count();
    let kmin = vlo.iter().filter(|&&l| l >= 0.5).count().max(1);
    let kmax = usable.min(nn - 1);
    if kmin > kmax {
        return Err("no route count fits the depot rows");
    }
    // load as a virtual resource per customer
    let mut rstart = Vec::with_capacity(nn * nn + 1);
    let mut res = Vec::new();
    rstart.push(0);
    for s in 0..nn {
        for t in 0..nn {
            if s > 0 && t > 0 && s != t && cost[s * nn + t].is_finite() {
                res.push(Res {
                    p: s - 1,
                    q: t - 1,
                    d: demand[t],
                });
            }
            rstart.push(res.len());
        }
    }
    let mut symmetric = true;
    for i in 0..nn {
        for j in (i + 1)..nn {
            let (a, b) = (cost[i * nn + j], cost[j * nn + i]);
            if a.is_finite() && b.is_finite() && (a - b).abs() > 1e-9 * (1.0 + a.abs()) {
                symmetric = false;
            }
        }
    }
    Ok(Routing {
        nn,
        cost,
        col,
        vcol,
        rstart,
        bstart: Vec::new(),
        bnd: Vec::new(),
        res,
        rvar: vec![NONE; nn - 1],
        rlo: demand[1..].to_vec(),
        rup: vec![q; nn - 1],
        kmin,
        kmax,
        fleet: None,
        route_cost: 0.0,
        symmetric,
        arc_rows: Vec::new(),
        lone: vec![true; nn],
    })
}
