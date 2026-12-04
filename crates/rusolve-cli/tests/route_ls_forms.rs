//! `mip_route_ls` on the other routing formulations (mip/route_ls/formulations.rs): lifted
//! Miller-Tucker-Zemlin rows, single-commodity flow and the three-index vehicle form, each a
//! tiny CVRP. With the option on the heuristic reads the model (its report line names the nodes)
//! and submits a model point; where feasibility jump has not found the optimum first, the point
//! (taken directly or through the LP completion) is credited with an incumbent. The proven
//! optimum is the one found with it off.

use std::process::Command;

struct Lcg(u64);

impl Lcg {
    fn next(&mut self, m: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) % m
    }
}

const CAP: u64 = 10;

/// Distances and demands of `customers` random points around a depot.
fn data(customers: usize, seed: u64) -> (Vec<Vec<u64>>, Vec<u64>) {
    let n = customers + 1;
    let mut g = Lcg(seed);
    let p: Vec<(f64, f64)> = (0..n)
        .map(|_| (g.next(60) as f64, g.next(60) as f64))
        .collect();
    let q = (0..n)
        .map(|i| if i == 0 { 0 } else { 1 + g.next(4) })
        .collect();
    let c = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let (dx, dy) = (p[i].0 - p[j].0, p[i].1 - p[j].1);
                    (dx * dx + dy * dy).sqrt().round() as u64
                })
                .collect()
        })
        .collect();
    (c, q)
}

fn objective(c: &[Vec<u64>], name: impl Fn(usize, usize) -> String) -> String {
    let mut lp = String::from("Minimize\n obj:");
    for (i, row) in c.iter().enumerate() {
        for (j, cij) in row.iter().enumerate() {
            if i != j {
                lp += &format!(" + {cij} {}", name(i, j));
            }
        }
    }
    lp + "\nSubject To\n"
}

fn sum(terms: impl Iterator<Item = String>) -> String {
    terms.collect::<Vec<_>>().join(" + ")
}

/// Two-index degree rows, depot `<= vehicles`.
fn degree_rows(n: usize, vehicles: usize) -> String {
    let mut lp = String::new();
    for i in 0..n {
        let rhs = if i == 0 {
            format!("<= {vehicles}")
        } else {
            "= 1".to_string()
        };
        let out = sum((0..n).filter(|&j| j != i).map(|j| format!("x_{i}_{j}")));
        let inn = sum((0..n).filter(|&j| j != i).map(|j| format!("x_{j}_{i}")));
        lp += &format!(" out{i}: {out} {rhs}\n in{i}: {inn} {rhs}\n");
    }
    lp
}

fn binaries(n: usize) -> String {
    let mut lp = String::from("Binary\n");
    for i in 0..n {
        for j in 0..n {
            if i != j {
                lp += &format!(" x_{i}_{j}");
            }
        }
    }
    lp
}

/// Lifted load rows (Desrochers and Laporte 1991).
fn lifted_lp(customers: usize, vehicles: usize) -> String {
    let (c, q) = data(customers, 7);
    let n = customers + 1;
    let mut lp = objective(&c, |i, j| format!("x_{i}_{j}")) + &degree_rows(n, vehicles);
    for i in 1..n {
        for j in 1..n {
            if i != j {
                lp += &format!(
                    " load_{i}_{j}: u_{i} - u_{j} + {CAP} x_{i}_{j} + {} x_{j}_{i} <= {}\n",
                    CAP - q[i] - q[j],
                    CAP - q[j]
                );
            }
        }
    }
    lp += "Bounds\n";
    for (i, qi) in q.iter().enumerate().skip(1) {
        lp += &format!(" {qi} <= u_{i} <= {CAP}\n");
    }
    lp + &binaries(n) + "\nEnd\n"
}

/// Single-commodity flow: `f_i_j` is the load still to deliver (no flow into the depot).
fn flow_lp(customers: usize, vehicles: usize) -> String {
    let (c, q) = data(customers, 7);
    let n = customers + 1;
    let mut lp = objective(&c, |i, j| format!("x_{i}_{j}")) + &degree_rows(n, vehicles);
    let has = |i: usize, j: usize| i != j && j != 0;
    for (j, qj) in q.iter().enumerate().skip(1) {
        let inn = sum((0..n).filter(|&i| has(i, j)).map(|i| format!("f_{i}_{j}")));
        let out = sum((0..n).filter(|&k| has(j, k)).map(|k| format!("f_{j}_{k}")));
        lp += &format!(" flow{j}: {inn} - {} = {qj}\n", out.replace(" + ", " - "));
    }
    for (i, qi) in q.iter().enumerate() {
        for j in 0..n {
            if has(i, j) {
                lp += &format!(" link_{i}_{j}: f_{i}_{j} - {} x_{i}_{j} <= 0\n", CAP - qi);
            }
        }
    }
    lp += "Bounds\n";
    for i in 0..n {
        for j in 0..n {
            if has(i, j) {
                lp += &format!(" 0 <= f_{i}_{j} <= {CAP}\n");
            }
        }
    }
    lp + &binaries(n) + "\nEnd\n"
}

/// Three-index form: `x_i_j_k`, visit rows, conservation per customer and vehicle, depot
/// rows `<= 1`, a capacity row per vehicle and per-vehicle load rows
/// `u_i_k - u_j_k + Q x_i_j_k <= Q - q_j` that rule out subtours.
fn three_lp(customers: usize, vehicles: usize) -> String {
    let (c, q) = data(customers, 11);
    let n = customers + 1;
    let mut lp = String::from("Minimize\n obj:");
    for k in 0..vehicles {
        for (i, row) in c.iter().enumerate() {
            for (j, cij) in row.iter().enumerate() {
                if i != j {
                    lp += &format!(" + {cij} x_{i}_{j}_{k}");
                }
            }
        }
    }
    lp += "\nSubject To\n";
    for i in 1..n {
        let e = sum((0..vehicles).flat_map(|k| {
            (0..n)
                .filter(move |&j| j != i)
                .map(move |j| format!("x_{i}_{j}_{k}"))
        }));
        lp += &format!(" visit{i}: {e} = 1\n");
    }
    for k in 0..vehicles {
        for j in 1..n {
            let inn = sum((0..n).filter(|&i| i != j).map(|i| format!("x_{i}_{j}_{k}")));
            let out = sum((0..n).filter(|&i| i != j).map(|i| format!("x_{j}_{i}_{k}")));
            lp += &format!(" cons{j}_{k}: {inn} - {} = 0\n", out.replace(" + ", " - "));
        }
        let dep = sum((1..n).map(|j| format!("x_0_{j}_{k}")));
        lp += &format!(" dep{k}: {dep} <= 1\n");
        let cap = sum((1..n).flat_map(|i| {
            let qi = q[i];
            (0..n)
                .filter(move |&j| j != i)
                .map(move |j| format!("{qi} x_{i}_{j}_{k}"))
        }));
        lp += &format!(" cap{k}: {cap} <= {CAP}\n");
        for i in 1..n {
            for (j, qj) in q.iter().enumerate().skip(1) {
                if i != j {
                    lp += &format!(
                        " mtz{i}_{j}_{k}: u_{i}_{k} - u_{j}_{k} + {CAP} x_{i}_{j}_{k} <= {}\n",
                        CAP - qj
                    );
                }
            }
        }
    }
    lp += "Bounds\n";
    for k in 0..vehicles {
        for (i, qi) in q.iter().enumerate().skip(1) {
            lp += &format!(" {qi} <= u_{i}_{k} <= {CAP}\n");
        }
    }
    lp += "Binary\n";
    for k in 0..vehicles {
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    lp += &format!(" x_{i}_{j}_{k}");
                }
            }
        }
    }
    lp + "\nEnd\n"
}

/// The json result and the log.
fn solve(path: &std::path::Path, on: bool, presolve: &str) -> (serde_json::Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
        .args(["--opt", &format!("mip_route_ls={on}")])
        .args(["--opt", &format!("presolve={presolve}")])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    (serde_json::from_slice(&out.stdout).unwrap(), log)
}

/// Solves with the option on and off (`presolve` is the presolve option for both); asserts the
/// same optimum, that the report line names `nodes` nodes and at least one submitted point,
/// that the heuristic is credited with an incumbent when `credited`, and that it is off when
/// the option is.
fn smoke(name: &str, lp: String, nodes: usize, presolve: &str, credited: bool) {
    let dir = std::env::temp_dir().join(format!(
        "rusolve-routels-forms-{name}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(format!("{name}.lp"));
    std::fs::write(&path, lp).unwrap();
    let (on, on_log) = solve(&path, true, presolve);
    let (off, off_log) = solve(&path, false, presolve);
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(on["status"], "Optimal", "{on}");
    assert_eq!(off["status"], "Optimal", "{off}");
    let (a, b) = (
        on["objective"].as_f64().unwrap(),
        off["objective"].as_f64().unwrap(),
    );
    assert!((a - b).abs() < 1e-6, "{a} {b}");
    let report = on_log
        .lines()
        .find(|l| l.trim_start().starts_with("Routing LS"))
        .unwrap_or_else(|| panic!("{name}: no Routing LS line:\n{on_log}"));
    assert!(report.contains(&format!("{nodes} nodes")), "{report}");
    let submitted: i64 = report
        .split(", ")
        .find_map(|p| p.strip_suffix(" submitted"))
        .and_then(|p| p.parse().ok())
        .unwrap_or_else(|| panic!("{report}"));
    assert!(submitted >= 1, "{report}");
    assert!(!off_log.contains("Routing LS"), "{off_log}");
    let sources = |r: &serde_json::Value| {
        r["stats"]["phases"]["heuristics"]["improving_incumbents_by_source"].to_string()
    };
    assert!(
        !credited || sources(&on).contains("Routing local search"),
        "{name}: {}\n{on_log}",
        sources(&on)
    );
    assert!(!sources(&off).contains("Routing local search"));
}

#[test]
fn lifted_mtz_cvrp_is_read() {
    smoke("lifted", lifted_lp(7, 4), 8, "on", true);
}

#[test]
fn single_commodity_flow_cvrp_is_read() {
    // presolve merges the flow bounds with the degree rows (cliques over the arcs), which the
    // reading does not undo: it reads the flow model as written
    smoke("flow", flow_lp(7, 4), 8, "off", true);
}

#[test]
fn three_index_cvrp_is_read() {
    // feasibility jump finds the optimum of this instance before the routing heuristic runs
    smoke("three", three_lp(6, 3), 7, "on", false);
}
