//! `mip_assign_ls` (mip/prod_ls/): on small bin-packing and generalised-assignment models the
//! assignment local search, with construction and the penalty mode on, leaves the optimum
//! unchanged, and on the assignment model it is credited with solutions of its own (the
//! "Product local search" source, shared with `mip_prod_ls`).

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

/// Bin packing in assignment form: item i in bin j is `x_i_j`, bin j is open when `y_j = 1`.
fn bin_packing_lp(items: usize, bins: usize, cap: u64, seed: u64) -> String {
    let mut g = Lcg(seed);
    let w: Vec<u64> = (0..items).map(|_| 2 + g.next(cap / 2)).collect();
    let mut lp = String::from("Minimize\n obj:");
    for j in 0..bins {
        lp += &format!(" + y_{j}");
    }
    lp += "\nSubject To\n";
    for i in 0..items {
        let t: Vec<String> = (0..bins).map(|j| format!("x_{i}_{j}")).collect();
        lp += &format!(" a{i}: {} = 1\n", t.join(" + "));
    }
    for j in 0..bins {
        let t: Vec<String> = (0..items).map(|i| format!("{} x_{i}_{j}", w[i])).collect();
        lp += &format!(" c{j}: {} - {cap} y_{j} <= 0\n", t.join(" + "));
    }
    lp += "Binary\n";
    for j in 0..bins {
        lp += &format!(" y_{j}");
        for i in 0..items {
            lp += &format!(" x_{i}_{j}");
        }
    }
    lp + "\nEnd\n"
}

/// Generalised assignment: items to agents at a cost each, with a capacity per agent.
fn gap_lp(items: usize, agents: usize, seed: u64) -> String {
    let mut g = Lcg(seed);
    let mut lp = String::from("Minimize\n obj:");
    for i in 0..items {
        for a in 0..agents {
            lp += &format!(" + {} x_{i}_{a}", 5 + g.next(30));
        }
    }
    lp += "\nSubject To\n";
    for i in 0..items {
        let t: Vec<String> = (0..agents).map(|a| format!("x_{i}_{a}")).collect();
        lp += &format!(" a{i}: {} = 1\n", t.join(" + "));
    }
    let w: Vec<Vec<u64>> = (0..items)
        .map(|_| (0..agents).map(|_| 5 + g.next(20)).collect())
        .collect();
    let cap = (items as u64 * 12 / agents as u64) * 11 / 10;
    for a in 0..agents {
        let t: Vec<String> = w
            .iter()
            .enumerate()
            .map(|(i, row)| format!("{} x_{i}_{a}", row[a]))
            .collect();
        lp += &format!(" c{a}: {} <= {cap}\n", t.join(" + "));
    }
    lp += "Binary\n";
    for i in 0..items {
        for a in 0..agents {
            lp += &format!(" x_{i}_{a}");
        }
    }
    lp + "\nEnd\n"
}

fn solve(path: &std::path::Path, on: bool) -> serde_json::Value {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", &format!("mip_assign_ls={on}")])
        .args(["--opt", &format!("mip_assign_ls_construct={on}")])
        .args(["--opt", &format!("mip_assign_ls_penalty={on}")])
        // the extension lanes are default-on now; this test is about the foundation alone
        .args(["--opt", "mip_assign_ls_eject=false"])
        .args(["--opt", "mip_assign_ls_ruin=false"])
        .args(["--opt", "mip_alns=false", "--opt", "presolve=off"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn sources(r: &serde_json::Value) -> String {
    r["stats"]["phases"]["heuristics"]["improving_incumbents_by_source"].to_string()
}

fn same_optimum(name: &str, lp: String) -> (serde_json::Value, serde_json::Value) {
    let dir = std::env::temp_dir().join(format!("rusolve-assignls-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(format!("{name}.lp"));
    std::fs::write(&path, lp).unwrap();
    let on = solve(&path, true);
    let off = solve(&path, false);
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(on["status"], "Optimal", "{on}");
    assert_eq!(off["status"], "Optimal", "{off}");
    let (a, b) = (
        on["objective"].as_f64().unwrap(),
        off["objective"].as_f64().unwrap(),
    );
    assert!((a - b).abs() < 1e-6, "{a} {b}");
    (on, off)
}

#[test]
fn bin_packing_keeps_the_optimum() {
    let (on, off) = same_optimum("binpack", bin_packing_lp(14, 7, 12, 5));
    assert!(
        !sources(&off).contains("Product local search"),
        "{}",
        sources(&off)
    );
    let _ = on;
}

#[test]
fn gap_is_credited_with_solutions_of_its_own() {
    let (on, off) = same_optimum("gap", gap_lp(40, 5, 3));
    assert!(
        sources(&on).contains("Product local search"),
        "{}",
        sources(&on)
    );
    assert!(
        !sources(&off).contains("Product local search"),
        "{}",
        sources(&off)
    );
}
