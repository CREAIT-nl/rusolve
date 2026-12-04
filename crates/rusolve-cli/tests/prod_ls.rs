//! `mip_prod_ls` (mip/prod_ls.rs): on a small assignment model whose objective rewards pairs
//! of choices through linearised products (`x <= y_a`, `x <= y_b`, negative cost on `x`), the
//! product local search improves the pre-root incumbent and is credited with its own solution
//! source; the optimum is the same with the option on and off.

use std::process::Command;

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

fn solve(path: &std::path::Path, on: bool) -> serde_json::Value {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", &format!("mip_prod_ls={on}")])
        // the legacy search: the assignment extension is default-on and would also run
        .args(["--opt", "mip_assign_ls=false"])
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

#[test]
fn prod_ls_improves_a_pair_reward_incumbent() {
    let dir = std::env::temp_dir().join(format!("rusolve-prodls-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("pairs.lp");
    std::fs::write(&path, pair_reward_lp()).unwrap();

    let on = solve(&path, true);
    assert_eq!(on["status"], "Optimal", "{on}");
    let by_source =
        on["stats"]["phases"]["heuristics"]["improving_incumbents_by_source"].to_string();
    assert!(by_source.contains("Product local search"), "{by_source}");

    let off = solve(&path, false);
    assert_eq!(off["status"], "Optimal");
    let by_source =
        off["stats"]["phases"]["heuristics"]["improving_incumbents_by_source"].to_string();
    assert!(!by_source.contains("Product local search"), "{by_source}");
    let (a, b) = (on["objective"].as_f64(), off["objective"].as_f64());
    assert!(
        a.is_some() && (a.unwrap() - b.unwrap()).abs() < 1e-6,
        "{a:?} {b:?}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
