//! `mip_fcnd_ls` (mip/fcnd_ls/): on a small multicommodity capacitated fixed-charge network
//! design written as an LP file, the fixed-charge heuristic runs only when its option is on,
//! prints its report line, is credited with an incumbent of its own (log letter `G`), and the
//! proven optimum is the same with it on and off.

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

/// Arc-form MCND over `nodes` nodes: a ring in both directions plus random chords, `coms`
/// commodities with random origin, destination and demand. `y_a` binary with fixed cost,
/// `x_k_a >= 0` with unit cost, flow conservation per (commodity, node), capacity rows
/// `sum_k x_k_a - u_a y_a <= 0`.
fn mcnd_lp(nodes: usize, chords: usize, coms: usize, seed: u64) -> String {
    let mut g = Lcg(seed);
    let mut arcs: Vec<(usize, usize)> = Vec::new();
    for i in 0..nodes {
        arcs.push((i, (i + 1) % nodes));
        arcs.push(((i + 1) % nodes, i));
    }
    while arcs.len() < 2 * nodes + chords {
        let (i, j) = (g.next(nodes as u64) as usize, g.next(nodes as u64) as usize);
        if i != j && !arcs.contains(&(i, j)) {
            arcs.push((i, j));
        }
    }
    let cost: Vec<u64> = arcs.iter().map(|_| 1 + g.next(9)).collect();
    let cap: Vec<u64> = arcs.iter().map(|_| 15 + g.next(20)).collect();
    let fixed: Vec<u64> = arcs.iter().map(|_| 40 + g.next(80)).collect();
    let mut com = Vec::new();
    while com.len() < coms {
        let (o, d) = (g.next(nodes as u64) as usize, g.next(nodes as u64) as usize);
        if o != d {
            com.push((o, d, 5 + g.next(10)));
        }
    }
    let mut lp = String::from("Minimize\n obj:");
    for (a, f) in fixed.iter().enumerate() {
        lp += &format!(" + {f} y_{a}");
    }
    for k in 0..coms {
        for (a, c) in cost.iter().enumerate() {
            lp += &format!(" + {c} x_{k}_{a}");
        }
    }
    lp += "\nSubject To\n";
    for (k, &(o, d, q)) in com.iter().enumerate() {
        for v in 0..nodes {
            let mut terms = Vec::new();
            for (a, &(i, j)) in arcs.iter().enumerate() {
                if i == v {
                    terms.push(format!("+ x_{k}_{a}"));
                }
                if j == v {
                    terms.push(format!("- x_{k}_{a}"));
                }
            }
            let rhs = if v == o {
                q as i64
            } else if v == d {
                -(q as i64)
            } else {
                0
            };
            lp += &format!(" flow_{k}_{v}: {} = {rhs}\n", terms.join(" "));
        }
    }
    for (a, u) in cap.iter().enumerate() {
        let terms: Vec<String> = (0..coms).map(|k| format!("x_{k}_{a}")).collect();
        lp += &format!(" cap_{a}: {} - {u} y_{a} <= 0\n", terms.join(" + "));
    }
    lp += "Binary\n";
    for a in 0..arcs.len() {
        lp += &format!(" y_{a}");
    }
    lp + "\nEnd\n"
}

/// The json result and the log.
fn solve(path: &std::path::Path, on: bool) -> (serde_json::Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
        .args(["--opt", &format!("mip_fcnd_ls={on}")])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    (serde_json::from_slice(&out.stdout).unwrap(), log)
}

fn sources(r: &serde_json::Value) -> String {
    r["stats"]["phases"]["heuristics"]["improving_incumbents_by_source"].to_string()
}

#[test]
fn mcnd_gets_a_fixed_charge_incumbent_and_keeps_the_optimum() {
    let dir = std::env::temp_dir().join(format!("rusolve-fcndls-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("mcnd.lp");
    std::fs::write(&path, mcnd_lp(7, 8, 5, 11)).unwrap();
    let (on, on_log) = solve(&path, true);
    let (off, off_log) = solve(&path, false);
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
        .find(|l| l.trim_start().starts_with("Fixed-charge LS"))
        .unwrap_or_else(|| panic!("no Fixed-charge LS line:\n{on_log}"));
    assert!(report.contains("22 designs"), "{report}");
    assert!(!report.contains("declined"), "{report}");
    assert!(!off_log.contains("Fixed-charge LS"), "{off_log}");

    // a progress line credited to the heuristic, and the json count
    let credited = |log: &str| log.lines().any(|l| l.trim_start().starts_with("G "));
    assert!(credited(&on_log), "{on_log}");
    assert!(!credited(&off_log), "{off_log}");
    assert!(
        sources(&on).contains("Fixed-charge heuristic"),
        "{}",
        sources(&on)
    );
    assert!(
        !sources(&off).contains("Fixed-charge heuristic"),
        "{}",
        sources(&off)
    );
}

/// The two budget levers (`mip_fcnd_ls_relbudget`, `mip_fcnd_ls_skip_nh`) and `mip_fcnd_ls_cold`
/// keep the proven optimum and the heuristic's report line, with the netdesign heuristic on or off.
#[test]
fn budget_levers_keep_the_optimum() {
    let dir = std::env::temp_dir().join(format!("rusolve-fcndls-lv-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("mcnd.lp");
    std::fs::write(&path, mcnd_lp(7, 8, 5, 11)).unwrap();
    let run = |extra: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
            .env("RUSOLVE_MIP_HIGHS", "1")
            .arg("mip")
            .arg(&path)
            .args(["--threads", "1", "--format", "json"])
            .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
            .args(["--opt", "mip_fcnd_ls=true"])
            .args(extra)
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(out.status.success(), "{log}");
        (
            serde_json::from_slice::<serde_json::Value>(&out.stdout).unwrap(),
            log,
        )
    };
    let (base, _) = run(&[]);
    let (both, log) = run(&[
        "--opt",
        "mip_fcnd_ls_relbudget=true",
        "--opt",
        "mip_fcnd_ls_skip_nh=true",
        "--opt",
        "mip_netdesign_heur=true",
    ]);
    let (cold, cold_log) = run(&["--opt", "mip_fcnd_ls_cold=true"]);
    let _ = std::fs::remove_dir_all(&dir);
    let report = |log: &str| {
        log.lines()
            .find(|l| l.trim_start().starts_with("Fixed-charge LS"))
            .unwrap_or_else(|| panic!("no Fixed-charge LS line:\n{log}"))
            .to_string()
    };
    for r in [&both, &cold] {
        assert_eq!(r["status"], "Optimal", "{r}");
        let (a, b) = (
            r["objective"].as_f64().unwrap(),
            base["objective"].as_f64().unwrap(),
        );
        assert!((a - b).abs() < 1e-6, "{a} {b}");
    }
    assert!(report(&log).contains("22 designs"), "{}", report(&log));
    // `mip_fcnd_ls_cold` (every flow LP from scratch) keeps the optimum and the report line
    assert!(
        report(&cold_log).contains("22 designs"),
        "{}",
        report(&cold_log)
    );
}
