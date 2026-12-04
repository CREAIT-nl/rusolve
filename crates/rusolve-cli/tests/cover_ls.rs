//! `mip_cover_ls` (mip/cover_ls/): on a small random set covering model written as an LP file,
//! the covering heuristic runs only when its option is on, prints its report line, is credited
//! with an incumbent of its own (log letter `K`), and the proven optimum is the same with it on
//! and off. Feasibility jump is off in both runs: it runs just before and would otherwise often
//! take the first incumbent.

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

/// Set covering over `rows` rows and `cols` columns: each column covers 2 to 6 random rows and
/// costs more the more it covers, each row has at least two columns; `sum x >= 1` per row.
fn scp_lp(rows: usize, cols: usize, seed: u64) -> String {
    let mut g = Lcg(seed);
    let mut col_rows: Vec<Vec<usize>> = (0..cols)
        .map(|_| {
            let k = 2 + g.next(5) as usize;
            let mut r: Vec<usize> = Vec::new();
            while r.len() < k {
                let i = g.next(rows as u64) as usize;
                if !r.contains(&i) {
                    r.push(i);
                }
            }
            r
        })
        .collect();
    for i in 0..rows {
        while col_rows.iter().filter(|c| c.contains(&i)).count() < 2 {
            let j = g.next(cols as u64) as usize;
            if !col_rows[j].contains(&i) {
                col_rows[j].push(i);
            }
        }
    }
    let cost: Vec<u64> = col_rows
        .iter()
        .map(|c| 3 * c.len() as u64 + g.next(12))
        .collect();
    let mut lp = String::from("Minimize\n obj:");
    for (j, c) in cost.iter().enumerate() {
        lp += &format!(" + {c} x_{j}");
    }
    lp += "\nSubject To\n";
    for i in 0..rows {
        let terms: Vec<String> = (0..cols)
            .filter(|&j| col_rows[j].contains(&i))
            .map(|j| format!("x_{j}"))
            .collect();
        lp += &format!(" r_{i}: {} >= 1\n", terms.join(" + "));
    }
    lp += "Binary\n";
    for j in 0..cols {
        lp += &format!(" x_{j}");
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
        .args(["--opt", &format!("mip_cover_ls={on}")])
        // the greedy alone, as written: the extension levers that are on by default stay off
        .args(["--opt", "mip_cover_ls_pre=false"])
        .args(["--opt", "mip_cover_ls_lagr=false"])
        .args(["--opt", "mip_cover_ls_kernel=false"])
        .args(["--opt", "mip_cover_ls_kernel_pay=false"])
        .args(["--opt", "mip_cover_ls_stall=false"])
        .args(["--opt", "mip_cover_ls_negcost=false"])
        .args(["--opt", "mip_cover_ls_sub_probing_off=false"])
        .args(["--opt", "mip_class_heur_first=false"])
        // feasibility jump runs just before the heuristic and often finds a better point than
        // the greedy alone on a model this small; off in both runs, so the credit is testable
        .args(["--opt", "mip_heuristic_run_feasibility_jump=false"])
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
fn scp_gets_a_covering_incumbent_and_keeps_the_optimum() {
    let dir = std::env::temp_dir().join(format!("rusolve-coverls-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("scp.lp");
    std::fs::write(&path, scp_lp(60, 160, 5)).unwrap();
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
        .find(|l| l.trim_start().starts_with("Cover LS"))
        .unwrap_or_else(|| panic!("no Cover LS line:\n{on_log}"));
    assert!(!report.contains("declined"), "{report}");
    assert!(!report.contains("greedy none"), "{report}");
    assert!(!off_log.contains("Cover LS"), "{off_log}");

    // a progress line credited to the heuristic, and the json count
    let credited = |log: &str| log.lines().any(|l| l.trim_start().starts_with("K "));
    assert!(credited(&on_log), "{on_log}");
    assert!(!credited(&off_log), "{off_log}");
    assert!(
        sources(&on).contains("Covering heuristic"),
        "{}",
        sources(&on)
    );
    assert!(
        !sources(&off).contains("Covering heuristic"),
        "{}",
        sources(&off)
    );
}
