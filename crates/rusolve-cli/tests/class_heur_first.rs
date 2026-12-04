//! `mip_class_heur_first` and `mip_class_heur_skip_fj` (mip/class_heur.rs): the class heuristic
//! (here the routing one) runs before feasibility jump with the first lever, feasibility jump is
//! skipped after an incumbent with the second, and with both off the order is the default one
//! and the optimum is the same in every arm; the skip lever alone leaves the default order.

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

/// CVRP over `customers` random points: arc binaries `x_i_j`, degree rows `= 1` per customer,
/// depot rows `<= vehicles`, load rows `u_i - u_j + Q x_i_j <= Q - q_j` with `q_i <= u_i <= Q`.
fn cvrp_lp(customers: usize, vehicles: usize, seed: u64) -> String {
    let n = customers + 1;
    let mut g = Lcg(seed);
    let p: Vec<(f64, f64)> = (0..n)
        .map(|_| (g.next(60) as f64, g.next(60) as f64))
        .collect();
    let q: Vec<u64> = (0..n)
        .map(|i| if i == 0 { 0 } else { 1 + g.next(4) })
        .collect();
    let cap = 10;
    let c = |i: usize, j: usize| {
        let (dx, dy) = (p[i].0 - p[j].0, p[i].1 - p[j].1);
        (dx * dx + dy * dy).sqrt().round() as u64
    };
    let mut lp = String::from("Minimize\n obj:");
    for i in 0..n {
        for j in 0..n {
            if i != j {
                lp += &format!(" + {} x_{i}_{j}", c(i, j));
            }
        }
    }
    lp += "\nSubject To\n";
    for i in 0..n {
        let out: Vec<String> = (0..n)
            .filter(|&j| j != i)
            .map(|j| format!("x_{i}_{j}"))
            .collect();
        let inn: Vec<String> = (0..n)
            .filter(|&j| j != i)
            .map(|j| format!("x_{j}_{i}"))
            .collect();
        let rhs = if i == 0 {
            format!("<= {vehicles}")
        } else {
            "= 1".to_string()
        };
        lp += &format!(" out{i}: {} {rhs}\n", out.join(" + "));
        lp += &format!(" in{i}: {} {rhs}\n", inn.join(" + "));
    }
    for i in 1..n {
        for (j, qj) in q.iter().enumerate().skip(1) {
            if i != j {
                lp += &format!(
                    " load_{i}_{j}: u_{i} - u_{j} + {cap} x_{i}_{j} <= {}\n",
                    cap - qj
                );
            }
        }
    }
    lp += "Bounds\n";
    for (i, qi) in q.iter().enumerate().skip(1) {
        lp += &format!(" {qi} <= u_{i} <= {cap}\n");
    }
    lp += "Binary\n";
    for i in 0..n {
        for j in 0..n {
            if i != j {
                lp += &format!(" x_{i}_{j}");
            }
        }
    }
    lp + "\nEnd\n"
}

/// The json result and the log.
fn solve(path: &std::path::Path, first: bool, skip: bool) -> (serde_json::Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
        .args(["--opt", "log_dev_level=1", "--opt", "mip_route_ls=true"])
        .args(["--opt", &format!("mip_class_heur_first={first}")])
        .args(["--opt", &format!("mip_class_heur_skip_fj={skip}")])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    (serde_json::from_slice(&out.stdout).unwrap(), log)
}

/// Line numbers of the feasibility jump start line and of the first routing incumbent row.
fn positions(log: &str) -> (Option<usize>, Option<usize>) {
    let fj = log
        .lines()
        .position(|l| l.starts_with("Feasibility Jump: starting solve"));
    let route = log.lines().position(|l| l.starts_with(" V "));
    (fj, route)
}

#[test]
fn class_heuristic_runs_before_feasibility_jump_only_with_the_lever() {
    let dir = std::env::temp_dir().join(format!("rusolve-classfirst-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("cvrp.lp");
    std::fs::write(&path, cvrp_lp(12, 6, 7)).unwrap();
    let (off, off_log) = solve(&path, false, false);
    let (first, first_log) = solve(&path, true, false);
    let (skip, skip_log) = solve(&path, true, true);
    let (alone, alone_log) = solve(&path, false, true);
    let _ = std::fs::remove_dir_all(&dir);

    for r in [&off, &first, &skip, &alone] {
        assert_eq!(r["status"], "Optimal", "{r}");
    }
    let obj = |r: &serde_json::Value| r["objective"].as_f64().unwrap();
    assert!((obj(&off) - obj(&first)).abs() < 1e-6);
    assert!((obj(&off) - obj(&skip)).abs() < 1e-6);
    assert!((obj(&off) - obj(&alone)).abs() < 1e-6);

    // default order: feasibility jump, then the routing heuristic
    let (fj, route) = positions(&off_log);
    let (fj, route) = (fj.expect(&off_log), route.expect(&off_log));
    assert!(fj < route, "{off_log}");
    // first: the routing incumbent comes before the feasibility jump start line
    let (fj, route) = positions(&first_log);
    let (fj, route) = (fj.expect(&first_log), route.expect(&first_log));
    assert!(route < fj, "{first_log}");
    // and feasibility jump runs as often as by default: the reorder drops no call
    let fj_starts = |log: &str| {
        log.lines()
            .filter(|l| l.starts_with("Feasibility Jump: starting solve"))
            .count()
    };
    assert_eq!(fj_starts(&first_log), fj_starts(&off_log), "{first_log}");
    // skip: the routing heuristic found an incumbent, so feasibility jump never starts
    let (fj, route) = positions(&skip_log);
    assert!(fj.is_none(), "{skip_log}");
    assert!(route.is_some(), "{skip_log}");
    // the skip lever alone does nothing: the default order, feasibility jump included
    let (fj, route) = positions(&alone_log);
    let (fj, route) = (fj.expect(&alone_log), route.expect(&alone_log));
    assert!(fj < route, "{alone_log}");
}
