//! `mip_assign_ls_ruin` (mip/prod_ls/ruin.rs): ruin and recreate of related item blocks inside
//! the assignment local search. On a small quadratic multiple knapsack (pair rewards through
//! product columns) and a small generalised assignment model, solved with `mip_assign_ls`,
//! construction and the penalty mode, the optimum is the same with the ruin on and off; with
//! the legacy `mip_prod_ls` and the ruin on, the pair-reward model keeps its optimum.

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

/// Pair-reward assignment (the generator of tests/prod_ls.rs).
/// Items choose one slot each (set-partitioning rows), slots have a weight capacity, and some
/// pairs of choices earn a reward through a product column.
fn pair_reward_lp() -> String {
    let (items, slots) = (12usize, 4usize);
    let mut seed: u64 = 12345;
    let mut next = |m: u64| {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 33) % m
    };
    let mut obj = Vec::new();
    for i in 0..items {
        for s in 0..slots {
            obj.push(format!("+ {} y_{i}_{s}", 1 + next(5)));
        }
    }
    let mut prods = Vec::new();
    for i in 0..items {
        for k in i + 1..items {
            for s in 0..slots {
                for t in 0..slots {
                    if next(8) == 0 {
                        let p = prods.len();
                        obj.push(format!("- {} x_{p}", 2 + next(9)));
                        prods.push(((i, s), (k, t)));
                    }
                }
            }
        }
    }
    let mut lp = format!("Minimize\n obj: {}\nSubject To\n", obj.join(" "));
    for i in 0..items {
        let terms: Vec<String> = (0..slots).map(|s| format!("y_{i}_{s}")).collect();
        lp += &format!(" a{i}: {} = 1\n", terms.join(" + "));
    }
    let weights: Vec<u64> = (0..items).map(|_| 2 + next(4)).collect();
    for s in 0..slots {
        let terms: Vec<String> = (0..items)
            .map(|i| format!("{} y_{i}_{s}", weights[i]))
            .collect();
        lp += &format!(" c{s}: {} <= 16\n", terms.join(" + "));
    }
    for (p, ((i, s), (k, t))) in prods.iter().enumerate() {
        lp += &format!(" l{p}a: x_{p} - y_{i}_{s} <= 0\n l{p}b: x_{p} - y_{k}_{t} <= 0\n");
    }
    lp += "Bounds\n";
    for p in 0..prods.len() {
        lp += &format!(" 0 <= x_{p} <= 1\n");
    }
    lp += "Binary\n";
    for i in 0..items {
        for s in 0..slots {
            lp += &format!(" y_{i}_{s}");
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

/// A quadratic multiple knapsack: items choose one of `slots` knapsacks or none (packing rows),
/// pair rewards through product columns, weighted capacities.
fn qmkp_lp(items: usize, slots: usize, seed: u64) -> String {
    let mut g = Lcg(seed);
    let mut obj = Vec::new();
    for i in 0..items {
        for s in 0..slots {
            obj.push(format!("- {} y_{i}_{s}", 1 + g.next(6)));
        }
    }
    let mut prods = Vec::new();
    for i in 0..items {
        for k in i + 1..items {
            if g.next(3) == 0 {
                let (s, t) = (g.next(slots as u64), g.next(slots as u64));
                let p = prods.len();
                obj.push(format!("- {} x_{p}", 2 + g.next(9)));
                prods.push(((i, s), (k, t)));
            }
        }
    }
    let mut lp = format!("Minimize\n obj: {}\nSubject To\n", obj.join(" "));
    for i in 0..items {
        let t: Vec<String> = (0..slots).map(|s| format!("y_{i}_{s}")).collect();
        lp += &format!(" a{i}: {} <= 1\n", t.join(" + "));
    }
    let w: Vec<u64> = (0..items).map(|_| 2 + g.next(5)).collect();
    for s in 0..slots {
        let t: Vec<String> = (0..items).map(|i| format!("{} y_{i}_{s}", w[i])).collect();
        lp += &format!(" c{s}: {} <= 14\n", t.join(" + "));
    }
    for (p, ((i, s), (k, t))) in prods.iter().enumerate() {
        lp += &format!(" l{p}a: x_{p} - y_{i}_{s} <= 0\n l{p}b: x_{p} - y_{k}_{t} <= 0\n");
    }
    lp += "Bounds\n";
    for p in 0..prods.len() {
        lp += &format!(" 0 <= x_{p} <= 1\n");
    }
    lp += "Binary\n";
    for i in 0..items {
        for s in 0..slots {
            lp += &format!(" y_{i}_{s}");
        }
    }
    lp + "\nEnd\n"
}

fn solve(path: &std::path::Path, opts: &[(&str, bool)]) -> serde_json::Value {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"));
    cmd.env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "mip_alns=false", "--opt", "presolve=off"]);
    for (k, v) in opts {
        cmd.args(["--opt", &format!("{k}={v}")]);
    }
    let out = cmd.output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn same_optimum(name: &str, lp: String, base: &[(&str, bool)]) {
    let dir = std::env::temp_dir().join(format!("rusolve-ruin-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(format!("{name}.lp"));
    std::fs::write(&path, lp).unwrap();
    let run = |ruin: bool| {
        let mut o = base.to_vec();
        o.push(("mip_assign_ls_ruin", ruin));
        solve(&path, &o)
    };
    let (off, on) = (run(false), run(true));
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(off["status"], "Optimal", "{off}");
    assert_eq!(on["status"], "Optimal", "{on}");
    let (a, b) = (
        on["objective"].as_f64().unwrap(),
        off["objective"].as_f64().unwrap(),
    );
    assert!((a - b).abs() < 1e-6, "{a} {b}");
}

const ASSIGN: &[(&str, bool)] = &[
    ("mip_assign_ls", true),
    ("mip_assign_ls_penalty", true),
    ("mip_assign_ls_construct", true),
];

#[test]
fn qmkp_keeps_the_optimum() {
    same_optimum("qmkp", qmkp_lp(14, 3, 7), ASSIGN);
}

#[test]
fn gap_keeps_the_optimum() {
    same_optimum("gap", gap_lp(40, 5, 3), ASSIGN);
}

#[test]
fn legacy_prod_ls_with_ruin_keeps_the_pair_reward_optimum() {
    same_optimum("pairs", pair_reward_lp(), &[("mip_prod_ls", true)]);
}
