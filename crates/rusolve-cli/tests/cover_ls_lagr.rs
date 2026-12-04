//! `mip_cover_ls_lagr` (mip/cover_ls/lagr.rs) end to end: on a small set partitioning model
//! with packing (GUB) side rows and on a set covering model, both written as LP files, the
//! Lagrangian heuristic runs after the greedy (its report line ends past the greedy), the
//! solver accepts its points, and the proven optimum is the same as with the heuristic off.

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

/// `rows` rows; a hidden partition of the rows into columns of one to four rows, `extra` random
/// columns of one to four rows, and `packs` packing rows over pairs of the random columns, so a
/// partition always exists. `partition`: rows `= 1`, else `>= 1`.
fn model_lp(rows: usize, extra: usize, packs: usize, partition: bool, seed: u64) -> String {
    let mut g = Lcg(seed);
    let mut col_rows: Vec<Vec<usize>> = vec![];
    let mut i = 0;
    while i < rows {
        let k = (1 + g.next(4) as usize).min(rows - i);
        col_rows.push((i..i + k).collect());
        i += k;
    }
    let hidden = col_rows.len();
    for _ in 0..extra {
        let k = 1 + g.next(4) as usize;
        let mut r: Vec<usize> = vec![];
        while r.len() < k {
            let i = g.next(rows as u64) as usize;
            if !r.contains(&i) {
                r.push(i);
            }
        }
        col_rows.push(r);
    }
    let cols = col_rows.len();
    let mut lp = String::from("Minimize\n obj:");
    for (j, c) in col_rows.iter().enumerate() {
        lp += &format!(" + {} x_{j}", 3 * c.len() as u64 + g.next(10));
    }
    lp += "\nSubject To\n";
    let sense = if partition { "=" } else { ">=" };
    for i in 0..rows {
        let terms: Vec<String> = (0..cols)
            .filter(|&j| col_rows[j].contains(&i))
            .map(|j| format!("x_{j}"))
            .collect();
        lp += &format!(" r_{i}: {} {sense} 1\n", terms.join(" + "));
    }
    for p in 0..packs {
        let a = hidden + g.next(extra as u64) as usize;
        let b = hidden + g.next(extra as u64) as usize;
        if a != b {
            lp += &format!(" p_{p}: x_{a} + x_{b} <= 1\n");
        }
    }
    lp += "Binary\n";
    for j in 0..cols {
        lp += &format!(" x_{j}");
    }
    lp + "\nEnd\n"
}

/// The json result and the log, with the covering heuristic and its Lagrangian lane on or off.
fn solve(path: &std::path::Path, on: bool) -> (serde_json::Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
        .args(["--opt", &format!("mip_cover_ls={on}")])
        .args(["--opt", &format!("mip_cover_ls_lagr={on}")])
        // the greedy and the Lagrangian lane, as written: the other levers that are on by default stay off
        .args(["--opt", "mip_cover_ls_pre=false"])
        .args(["--opt", "mip_cover_ls_kernel=false"])
        .args(["--opt", "mip_cover_ls_kernel_pay=false"])
        .args(["--opt", "mip_cover_ls_stall=false"])
        .args(["--opt", "mip_cover_ls_negcost=false"])
        .args(["--opt", "mip_cover_ls_sub_probing_off=false"])
        .args(["--opt", "mip_class_heur_first=false"])
        .args(["--opt", "mip_heuristic_run_feasibility_jump=false"])
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    (serde_json::from_slice(&out.stdout).unwrap(), log)
}

fn same_optimum_and_lagr_ran(name: &str, lp: String) {
    let dir = std::env::temp_dir().join(format!("rusolve-coverls-lagr-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(format!("{name}.lp"));
    std::fs::write(&path, lp).unwrap();
    let (on, on_log) = solve(&path, true);
    let (off, _) = solve(&path, false);
    let _ = std::fs::remove_file(&path);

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
    // the lane sets the stop reason once its first round is done
    assert!(
        report.contains("stop lagr") || report.contains("stop budget"),
        "{report}"
    );
}

#[test]
fn spp_with_gub_rows_keeps_the_optimum_with_the_lagrangian_lane() {
    same_optimum_and_lagr_ran("spp", model_lp(40, 140, 20, true, 3));
}

#[test]
fn scp_keeps_the_optimum_with_the_lagrangian_lane() {
    same_optimum_and_lagr_ran("scp", model_lp(60, 160, 0, false, 5));
}
