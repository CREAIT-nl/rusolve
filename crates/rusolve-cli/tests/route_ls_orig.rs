//! `mip_route_ls_orig` (mip/route_ls/orig.rs): a routing model that presolve reshapes is declined
//! on the presolved side; with the option on it is read on the original side and its solutions
//! reach the solver through the reduced-space map. With the option off the solve is the one the
//! decline always gave. Unit tests of the original-side reading are in `route_ls::orig`.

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

/// VRPTW over `customers` random points in the two-index form of the Solomon benchmark: arc binaries
/// `x_i_j`, degree rows, an integer fleet column `veh` on the depot rows, load rows and time rows
/// with a big-M per arc (also out of the depot), return-to-depot rows, windows as bounds.
#[allow(clippy::needless_range_loop)]
fn vrptw_lp(customers: usize, seed: u64) -> String {
    let n = customers + 1;
    let mut g = Lcg(seed);
    let p: Vec<(f64, f64)> = (0..n)
        .map(|_| (g.next(40) as f64, g.next(40) as f64))
        .collect();
    let q: Vec<i64> = (0..n)
        .map(|i| if i == 0 { 0 } else { 5 + g.next(10) as i64 })
        .collect();
    let cap = 40i64;
    let c = |i: usize, j: usize| {
        let (dx, dy) = (p[i].0 - p[j].0, p[i].1 - p[j].1);
        ((dx * dx + dy * dy).sqrt() * 10.0).floor() / 10.0
    };
    let horizon = 400.0;
    let s = 5.0;
    let e: Vec<f64> = (0..n)
        .map(|i| {
            if i == 0 {
                0.0
            } else {
                (g.next(20) * 10) as f64
            }
        })
        .collect();
    let l: Vec<f64> = (0..n)
        .map(|i| if i == 0 { horizon } else { e[i] + 150.0 })
        .collect();
    let mut lp = String::from("Minimize\n obj:");
    for i in 0..n {
        for j in 0..n {
            if i != j {
                lp += &format!(" + {} x_{i}_{j}", c(i, j));
            }
        }
    }
    lp += "\nSubject To\n";
    for i in 1..n {
        let out: Vec<String> = (0..n)
            .filter(|&j| j != i)
            .map(|j| format!("x_{i}_{j}"))
            .collect();
        let inn: Vec<String> = (0..n)
            .filter(|&j| j != i)
            .map(|j| format!("x_{j}_{i}"))
            .collect();
        lp += &format!(" out_{i}: {} = 1\n", out.join(" + "));
        lp += &format!(" in_{i}: {} = 1\n", inn.join(" + "));
    }
    let out0: Vec<String> = (1..n).map(|j| format!("x_0_{j}")).collect();
    let in0: Vec<String> = (1..n).map(|j| format!("x_{j}_0")).collect();
    lp += &format!(" depot_out: {} - veh = 0\n", out0.join(" + "));
    lp += &format!(" depot_in: {} - veh = 0\n", in0.join(" + "));
    for i in 1..n {
        for j in 1..n {
            if i != j {
                lp += &format!(
                    " load_{i}_{j}: w_{j} - w_{i} - {cap} x_{i}_{j} >= {}\n",
                    q[j] - cap
                );
                let m = (l[i] + s + c(i, j) - e[j]).max(0.0);
                lp += &format!(
                    " time_{i}_{j}: t_{j} - t_{i} - {m} x_{i}_{j} >= {}\n",
                    s + c(i, j) - m
                );
            }
        }
    }
    for j in 1..n {
        let m = (e[0] + c(0, j) - e[j]).max(0.0);
        if m > 0.0 {
            lp += &format!(" time_0_{j}: t_{j} - {m} x_0_{j} >= {}\n", c(0, j) - m);
        }
        lp += &format!(" ret_{j}: t_{j} + {} x_{j}_0 <= {horizon}\n", s + c(j, 0));
    }
    lp += "Bounds\n veh <= 6\n";
    for i in 1..n {
        lp += &format!(
            " {} <= w_{i} <= {cap}\n {} <= t_{i} <= {}\n",
            q[i], e[i], l[i]
        );
    }
    lp += "General\n veh\nBinary\n";
    for i in 0..n {
        for j in 0..n {
            if i != j {
                lp += &format!(" x_{i}_{j}");
            }
        }
    }
    lp + "\nEnd\n"
}

fn solve(path: &std::path::Path, orig: bool) -> (serde_json::Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json", "--time-limit", "60"])
        .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
        .args(["--opt", "log_dev_level=1", "--opt", "mip_route_ls=true"])
        .args(["--opt", &format!("mip_route_ls_orig={orig}")])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    // with log_dev_level 1 the option parser may print notes on stdout before the result
    let text = String::from_utf8_lossy(&out.stdout);
    let json = text
        .lines()
        .find(|l| l.starts_with('{'))
        .unwrap_or_else(|| panic!("no result:\n{text}"));
    (serde_json::from_str(json).unwrap(), log)
}

#[test]
fn a_presolve_reshaped_model_is_read_on_the_original_side() {
    let dir = std::env::temp_dir().join(format!("rusolve-routels-orig-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("vrptw.lp");
    std::fs::write(&path, vrptw_lp(10, 3)).unwrap();
    let (on, on_log) = solve(&path, true);
    let (off, off_log) = solve(&path, false);
    let _ = std::fs::remove_dir_all(&dir);

    // off: the presolved model is declined and nothing else happens
    assert!(off_log.contains("Routing LS        declined"), "{off_log}");
    assert!(!off_log.contains("original model"), "{off_log}");
    // on: the original model is read, the heuristic runs and its points map
    assert!(
        on_log.contains("Routing LS        read on the original model, 0 points not mapped"),
        "{on_log}"
    );
    assert!(
        on_log.lines().any(|l| l.contains(" nodes, 1 runs,")),
        "{on_log}"
    );
    // the proven optimum does not depend on the heuristic
    assert_eq!(on["status"], "Optimal", "{on}");
    assert_eq!(off["status"], "Optimal", "{off}");
    let (a, b) = (
        on["objective"].as_f64().unwrap(),
        off["objective"].as_f64().unwrap(),
    );
    assert!((a - b).abs() < 1e-6, "{a} {b}");
}

#[test]
fn a_model_that_is_not_routing_is_declined_on_both_sides() {
    let dir = std::env::temp_dir().join(format!("rusolve-routels-orig-k-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("knap.lp");
    std::fs::write(
        &path,
        "Maximize\n obj: 5 a + 4 b + 3 c + 7 d + 6 e\nSubject To\n w: 2 a + 3 b + 1 c + 4 d + 5 e <= 7\n v: 3 a + 1 b + 2 c + 5 d + 4 e <= 8\nBinary\n a b c d e\nEnd\n",
    )
    .unwrap();
    let (on, log) = solve(&path, true);
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(on["status"], "Optimal", "{on}");
    assert!(log.contains("declined"), "{log}");
    assert!(log.contains("(original model:"), "{log}");
    assert!(!log.contains("read on the original model"), "{log}");
}
