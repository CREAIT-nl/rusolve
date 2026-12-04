//! `mip_route_ls_rerun` (mip/route_ls/rerun.rs): with the option on the heuristic may run again
//! from an incumbent the tree found (the report counts the runs); with it off it runs once. The
//! proven optimum is the same either way. The policy itself is tested in `rerun::tests`.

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

/// The json result and the log; `work` is `mip_route_ls_work`.
fn solve(path: &std::path::Path, rerun: bool, work: u64) -> (serde_json::Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
        .args(["--opt", "mip_route_ls=true"])
        .args(["--opt", &format!("mip_route_ls_rerun={rerun}")])
        .args(["--opt", &format!("mip_route_ls_work={work}")])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    (serde_json::from_slice(&out.stdout).unwrap(), log)
}

/// The number of runs on the `Routing LS` report line.
fn runs(log: &str) -> usize {
    let line = log
        .lines()
        .find(|l| l.trim_start().starts_with("Routing LS"))
        .unwrap_or_else(|| panic!("no Routing LS line:\n{log}"));
    let words: Vec<&str> = line.split_whitespace().collect();
    let at = words.iter().position(|w| *w == "runs,").unwrap();
    words[at - 1].parse().unwrap()
}

#[test]
fn rerun_option_keeps_the_optimum_and_the_single_run_when_off() {
    let dir = std::env::temp_dir().join(format!("rusolve-routels-rerun-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("cvrp.lp");
    std::fs::write(&path, cvrp_lp(12, 6, 1)).unwrap();
    let (on, on_log) = solve(&path, true, 8000);
    let (off, off_log) = solve(&path, false, 8000);
    let _ = std::fs::remove_dir_all(&dir);

    assert_eq!(on["status"], "Optimal", "{on}");
    assert_eq!(off["status"], "Optimal", "{off}");
    let (a, b) = (
        on["objective"].as_f64().unwrap(),
        off["objective"].as_f64().unwrap(),
    );
    assert!((a - b).abs() < 1e-6, "{a} {b}");
    assert_eq!(runs(&off_log), 1, "{off_log}");
    // whether the tree improves on the routing incumbent (so a second run happens) depends on
    // the search path and takes minutes to arrange on a model this small: the policy that decides
    // it is tested in `rerun::tests` instead
    assert!(runs(&on_log) >= 1, "{on_log}");
}
