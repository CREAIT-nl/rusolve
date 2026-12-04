//! `mip_assign_ls_empty` (mip/prod_ls/empty.rs): on small bin-packing and single-source facility
//! location models, with the assignment search, construction and the penalty mode on, turning
//! the bin-emptying / facility-open rounds on leaves the optimum unchanged.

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

/// Single-source capacitated facility location: customers to facilities, a fixed cost per open
/// facility and an assignment cost per customer.
fn sscfl_lp(customers: usize, facilities: usize, seed: u64) -> String {
    let mut g = Lcg(seed);
    let demand: Vec<u64> = (0..customers).map(|_| 3 + g.next(8)).collect();
    let cap = demand.iter().sum::<u64>() * 2 / facilities as u64 + 6;
    let mut lp = String::from("Minimize\n obj:");
    for f in 0..facilities {
        lp += &format!(" + {} y_{f}", 40 + g.next(40));
    }
    for i in 0..customers {
        for f in 0..facilities {
            lp += &format!(" + {} x_{i}_{f}", 2 + g.next(20));
        }
    }
    lp += "\nSubject To\n";
    for i in 0..customers {
        let t: Vec<String> = (0..facilities).map(|f| format!("x_{i}_{f}")).collect();
        lp += &format!(" a{i}: {} = 1\n", t.join(" + "));
    }
    for f in 0..facilities {
        let t: Vec<String> = (0..customers)
            .map(|i| format!("{} x_{i}_{f}", demand[i]))
            .collect();
        lp += &format!(" c{f}: {} - {cap} y_{f} <= 0\n", t.join(" + "));
    }
    lp += "Binary\n";
    for f in 0..facilities {
        lp += &format!(" y_{f}");
        for i in 0..customers {
            lp += &format!(" x_{i}_{f}");
        }
    }
    lp + "\nEnd\n"
}

fn solve(path: &std::path::Path, empty: bool) -> serde_json::Value {
    let out = Command::new(env!("CARGO_BIN_EXE_rusolve-cli"))
        .env("RUSOLVE_MIP_HIGHS", "1")
        .arg("mip")
        .arg(path)
        .args(["--threads", "1", "--format", "json"])
        .args(["--opt", "mip_assign_ls=true"])
        .args(["--opt", "mip_assign_ls_construct=true"])
        .args(["--opt", "mip_assign_ls_penalty=true"])
        .args(["--opt", &format!("mip_assign_ls_empty={empty}")])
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
        "rusolve-assignls-empty-{}-{name}",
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
    assert!((a - b).abs() < 1e-6, "{name}: empty on {a}, off {b}");
}

#[test]
fn bin_packing_keeps_its_optimum() {
    same_optimum("binpack", bin_packing_lp(12, 6, 20, 5));
}

#[test]
fn facility_location_keeps_its_optimum() {
    same_optimum("sscfl", sscfl_lp(10, 4, 3));
}
