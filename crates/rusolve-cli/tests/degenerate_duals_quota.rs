//! `mip_degenerate_duals_quota` (mip/lp_relaxation/part1.rs): the cap on the BTRANs of the
//! degenerate-dual computation leaves the optimum unchanged. A tiny quota (a cap of about one
//! BTRAN per LP row) spends fewer BTRANs than a quota too large to bind.

use std::process::Command;

/// Items choose one of several slots (set-partitioning rows, which make the LP degenerate),
/// slots have a weight capacity, and the cost of a choice is random.
fn assignment_lp() -> String {
    let (items, slots) = (30usize, 6usize);
    let mut seed: u64 = 777;
    let mut next = |m: u64| {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 33) % m
    };
    let mut obj = Vec::new();
    for i in 0..items {
        for s in 0..slots {
            obj.push(format!("+ {} y_{i}_{s}", 1 + next(20)));
        }
    }
    let mut lp = format!("Minimize\n obj: {}\nSubject To\n", obj.join(" "));
    for i in 0..items {
        let terms: Vec<String> = (0..slots).map(|s| format!("y_{i}_{s}")).collect();
        lp += &format!(" a{i}: {} = 1\n", terms.join(" + "));
    }
    let weights: Vec<u64> = (0..items).map(|_| 3 + next(7)).collect();
    for s in 0..slots {
        let terms: Vec<String> = (0..items)
            .map(|i| format!("{} y_{i}_{s}", weights[i]))
            .collect();
        lp += &format!(" c{s}: {} <= 32\n", terms.join(" + "));
    }
    lp += "Binary\n";
    for i in 0..items {
        for s in 0..slots {
            lp += &format!(" y_{i}_{s}");
        }
    }
    lp + "\nEnd\n"
}

/// Returns the JSON result and the log.
fn solve(path: &std::path::Path, quota: &str) -> (serde_json::Value, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "output_flag=true"])
        .args(["--opt", &format!("mip_degenerate_duals_quota={quota}")])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    (
        serde_json::from_slice(&out.stdout).unwrap(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

/// BTRANs in the report line `Degenerate duals  N calls, B BTRAN, ...`.
fn btrans(log: &str) -> u64 {
    let line = log
        .lines()
        .find(|l| l.contains("Degenerate duals"))
        .unwrap_or_else(|| panic!("{log}"));
    let after = line.split("calls,").nth(1).unwrap();
    after.split_whitespace().next().unwrap().parse().unwrap()
}

#[test]
fn degenerate_duals_quota_keeps_the_optimum() {
    let dir = std::env::temp_dir().join(format!("rusolve-degdual-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("assign.lp");
    std::fs::write(&path, assignment_lp()).unwrap();

    let (off, off_log) = solve(&path, "0");
    assert_eq!(off["status"], "Optimal", "{off}");
    assert!(!off_log.contains("Degenerate duals"), "{off_log}");

    let (loose, loose_log) = solve(&path, "1e6");
    let (tight, tight_log) = solve(&path, "1e-9");
    for on in [&loose, &tight] {
        assert_eq!(on["status"], "Optimal", "{on}");
        let (a, b) = (on["objective"].as_f64(), off["objective"].as_f64());
        assert!(
            a.is_some() && (a.unwrap() - b.unwrap()).abs() < 1e-6,
            "{a:?} {b:?}"
        );
    }
    let (spent_loose, spent_tight) = (btrans(&loose_log), btrans(&tight_log));
    assert!(spent_tight < spent_loose, "{spent_tight} {spent_loose}");
    let _ = std::fs::remove_dir_all(&dir);
}
