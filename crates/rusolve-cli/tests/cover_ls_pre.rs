//! `mip_cover_ls_pre` (mip/cover_ls/pre.rs) end to end: on a set covering model and a set
//! partitioning model with packing side rows, written as LP files, the greedy runs on the
//! original model before presolve, its point becomes the solver's start (the start line of the
//! log and the `Cover LS pre` report line say so), and the proven optimum is the same as with
//! the lever off. With presolve off the point is set as is. On the partitioning model the greedy
//! and lagr find no point (completing a partition is the weighting search's job), and the lever
//! leaves the solve as it was.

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

/// The json result and the log, with the covering heuristic on and the lever on or off.
fn solve(path: &std::path::Path, pre: bool, extra: &[&str]) -> (serde_json::Value, String) {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"));
    cmd.env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "output_flag=true", "--opt", "log_to_console=true"])
        .args([
            "--opt",
            "mip_cover_ls=true",
            "--opt",
            "mip_cover_ls_lagr=true",
        ])
        .args(["--opt", &format!("mip_cover_ls_pre={pre}")])
        .args(["--opt", "mip_heuristic_run_feasibility_jump=false"]);
    for o in extra {
        cmd.args(["--opt", o]);
    }
    let out = cmd.output().unwrap();
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    (serde_json::from_slice(&out.stdout).unwrap(), log)
}

fn same_optimum(name: &str, lp: String, extra: &[&str], start: bool) {
    let dir = std::env::temp_dir().join(format!("rusolve-coverls-pre-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(format!("{name}.lp"));
    std::fs::write(&path, lp).unwrap();
    let (on, on_log) = solve(&path, true, extra);
    let (off, off_log) = solve(&path, false, extra);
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
        .find(|l| l.trim_start().starts_with("Cover LS pre "))
        .unwrap_or_else(|| panic!("no Cover LS pre line:\n{on_log}"));
    // the step after presolve is reported: its seconds, and the completion's work, which is
    // positive exactly when the completion ran
    let post = on_log
        .lines()
        .find(|l| l.trim_start().starts_with("Cover LS pre post "))
        .unwrap_or_else(|| panic!("no Cover LS pre post line:\n{on_log}"));
    let work: i64 = post
        .rsplit(", completion ")
        .next()
        .and_then(|t| t.split_whitespace().next())
        .and_then(|w| w.parse().ok())
        .unwrap_or_else(|| panic!("{post}"));
    assert!(post.contains(" s after presolve"), "{post}");
    if start {
        assert!(report.contains(", start"), "{report}");
        assert_eq!(
            report.contains("start (completed)"),
            work > 0,
            "{report}\n{post}"
        );
        assert!(
            on_log.contains("MIP start solution is feasible"),
            "{on_log}"
        );
    } else {
        assert!(report.contains(", no point"), "{report}");
        assert!(!on_log.contains("MIP start solution"), "{on_log}");
    }
    assert!(!off_log.contains("Cover LS pre"), "{off_log}");
    assert!(!off_log.contains("MIP start solution"), "{off_log}");
}

#[test]
fn scp_start_from_the_original_model_keeps_the_optimum() {
    same_optimum("scp", model_lp(60, 160, 0, false, 5), &[], true);
}

#[test]
fn spp_with_gub_rows_without_a_point_keeps_the_optimum() {
    same_optimum("spp", model_lp(40, 140, 20, true, 3), &[], false);
}

#[test]
fn scp_start_without_presolve_keeps_the_optimum() {
    same_optimum(
        "scp-nopre",
        model_lp(60, 160, 0, false, 7),
        &["presolve=off"],
        true,
    );
}
