//! `mip_assign_ls_eject` (mip/prod_ls/eject.rs): with the assignment local search and its
//! penalty mode on, ejection chains on or off leave the optimum of small generalised-assignment
//! and quadratic-multiple-knapsack models unchanged.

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

/// Quadratic multiple knapsack with linearised products: item i goes to knapsack k or stays out
/// (`<= 1` rows), profit on each item and a pair reward `p_i_j_k` when items i and j share
/// knapsack k.
fn qmkp_lp(items: usize, knap: usize, seed: u64) -> String {
    let mut g = Lcg(seed);
    let w: Vec<u64> = (0..items).map(|_| 3 + g.next(8)).collect();
    let cap = w.iter().sum::<u64>() / knap as u64 * 6 / 10;
    let mut pairs = vec![];
    for i in 0..items {
        for j in i + 1..items {
            if g.next(3) == 0 {
                pairs.push((i, j, 1 + g.next(9)));
            }
        }
    }
    let mut lp = String::from("Maximize\n obj:");
    for i in 0..items {
        let p = 2 + g.next(8);
        for k in 0..knap {
            lp += &format!(" + {p} x_{i}_{k}");
        }
    }
    for (i, j, r) in &pairs {
        for k in 0..knap {
            lp += &format!(" + {r} p_{i}_{j}_{k}");
        }
    }
    lp += "\nSubject To\n";
    for i in 0..items {
        let t: Vec<String> = (0..knap).map(|k| format!("x_{i}_{k}")).collect();
        lp += &format!(" a{i}: {} <= 1\n", t.join(" + "));
    }
    for k in 0..knap {
        let t: Vec<String> = (0..items).map(|i| format!("{} x_{i}_{k}", w[i])).collect();
        lp += &format!(" c{k}: {} <= {cap}\n", t.join(" + "));
    }
    for (i, j, _) in &pairs {
        for k in 0..knap {
            lp += &format!(" l1_{i}_{j}_{k}: p_{i}_{j}_{k} - x_{i}_{k} <= 0\n");
            lp += &format!(" l2_{i}_{j}_{k}: p_{i}_{j}_{k} - x_{j}_{k} <= 0\n");
        }
    }
    lp += "Binary\n";
    for i in 0..items {
        for k in 0..knap {
            lp += &format!(" x_{i}_{k}");
        }
    }
    lp + "\nEnd\n"
}

fn solve(path: &std::path::Path, eject: bool) -> serde_json::Value {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "mip_assign_ls=true"])
        .args(["--opt", "mip_assign_ls_penalty=true"])
        .args(["--opt", &format!("mip_assign_ls_eject={eject}")])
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

fn same_optimum(name: &str, lp: String) {
    let dir = std::env::temp_dir().join(format!(
        "rusolve-assignls-eject-{}-{name}",
        std::process::id()
    ));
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
}

#[test]
fn gap_keeps_the_optimum() {
    same_optimum("gap", gap_lp(40, 5, 3));
}

#[test]
fn qmkp_keeps_the_optimum() {
    same_optimum("qmkp", qmkp_lp(16, 3, 7));
}
