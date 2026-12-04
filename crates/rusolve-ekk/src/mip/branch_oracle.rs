//! Branching oracle: a research harness that steers the main search with branching decisions
//! read from a file (`mip_branch_oracle_file`), to measure how much the choice of branching
//! variable alone changes a search. Off by default: with the option empty nothing here runs and
//! the search is the HiGHS one.
//!
//! This file is rusolve's own (not a HiGHS translation).
//!
//! The file holds a recorded branch-and-bound tree in original column indices (the model as read,
//! before presolve). A node of that tree is identified by its *path*: the set of branching bound
//! changes from the root to it. At each branching of the main search the oracle forms the current
//! node's path from the branching positions of the local domain, mapped to original columns, and
//! looks it up. Three modes:
//!
//! - `replay`: when the path is found and the recorded column can be branched on here (its local
//!   domain is split by the recorded bounds and its LP value lies between them), branch on it and
//!   visit the recorded first child first. Otherwise the HiGHS rule chooses.
//! - `priority`: per-column integer priorities; the HiGHS rule chooses among the fractional
//!   candidates of the highest priority present.
//! - `observe`: never changes a decision; only logs what the HiGHS rule chose against the record.
//!
//! File format, one record per line (`#` starts a comment):
//!
//! ```text
//! M replay|priority|observe
//! N <id> <parent id> <edge col> <edge L|U> <edge bound> <col> <first D|U|-> <down ub> <up lb> <obj>
//! P <col> <priority>
//! ```
//!
//! `N` records come parents first, with ids 0, 1, 2, ... in order. The root has parent -1 and edge
//! column -1; any other node is reached from its parent by the edge bound change (`L`: lower bound,
//! `U`: upper bound). `<col>` is the column branched on at the node, its children are
//! `col <= down ub` and `col >= up lb`, and `<first>` says which was visited first (`-`: unknown).
//! A path is keyed by an order-independent hash of its bound changes; the first record of a path
//! wins. With `mip_branch_oracle_log` set, every main-search branching appends one tab-separated
//! line to that file (header in `BranchOracle::load`).

use crate::mip::domain::HighsDomain;
use crate::mip::pseudocost::HighsPseudocost;
use crate::prelude::*;
use std::collections::HashMap;
use std::io::{BufRead, BufWriter, Write};
use std::sync::{Arc, Mutex, OnceLock};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum OracleMode {
    Replay,
    Priority,
    Observe,
}

/// A recorded branched node.
#[derive(Clone, Copy, Debug)]
struct OracleNode {
    col: HighsInt,
    /// `Some(true)`: the down child (`x <= down_ub`) was visited first; `None`: unknown.
    down_first: Option<bool>,
    down_ub: f64,
    up_lb: f64,
    obj: f64,
}

/// Presolved <-> original columns for one restart of the solve.
struct ColMap {
    restarts: HighsInt,
    to_orig: Vec<HighsInt>,
    from_orig: HashMap<HighsInt, HighsInt>,
}

pub(crate) struct BranchOracle {
    mode: OracleMode,
    nodes: HashMap<u64, OracleNode>,
    prio: HashMap<HighsInt, i64>,
    log: Option<Mutex<BufWriter<std::fs::File>>>,
    colmap: Mutex<ColMap>,
}

/// What the oracle wants at this branching.
pub(crate) enum OracleChoice {
    /// Branch on this (presolved) column, first child as given.
    Branch {
        col: HighsInt,
        down_first: bool,
        down_ub: f64,
        up_lb: f64,
    },
    /// Only the fractional candidates with `true` may be chosen (indices into the fractional list).
    Restrict(Vec<bool>),
    /// No opinion.
    Keep,
}

/// The log record of one branching, completed once the column is chosen.
pub(crate) struct OracleTrace {
    head: String,
    tail: String,
}

/// Hash of one bound change (SplitMix64 finaliser); a path's key is the wrapping sum over its
/// changes, so it does not depend on their order.
pub(crate) fn elem_hash(col: HighsInt, lower: bool, bound: f64) -> u64 {
    let b = bound.round() as i64 as u64;
    let mut z = ((col as u32 as u64) << 1) | lower as u64;
    z = z.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ b.wrapping_mul(0xC2B2_AE3D_27D4_EB4F);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn parse_err(path: &str, line: usize) -> String {
    format!("mip_branch_oracle_file {path}: cannot parse line {line}")
}

impl BranchOracle {
    fn load(path: &str, log_path: &str) -> Result<BranchOracle, String> {
        let f =
            std::fs::File::open(path).map_err(|e| format!("mip_branch_oracle_file {path}: {e}"))?;
        let mut mode = None;
        let mut nodes = HashMap::new();
        let mut prio = HashMap::new();
        let mut keys: Vec<u64> = Vec::new();
        for (ln, line) in std::io::BufReader::new(f).lines().enumerate() {
            let line = line.map_err(|e| format!("mip_branch_oracle_file {path}: {e}"))?;
            let mut t = line.split_whitespace();
            match t.next() {
                None => {}
                Some(s) if s.starts_with('#') => {}
                Some("M") => {
                    mode = Some(match t.next() {
                        Some("replay") => OracleMode::Replay,
                        Some("priority") => OracleMode::Priority,
                        Some("observe") => OracleMode::Observe,
                        _ => return Err(parse_err(path, ln + 1)),
                    })
                }
                Some("P") => {
                    let col = t.next().and_then(|s| s.parse().ok());
                    let p = t.next().and_then(|s| s.parse().ok());
                    match (col, p) {
                        (Some(col), Some(p)) => {
                            prio.insert(col, p);
                        }
                        _ => return Err(parse_err(path, ln + 1)),
                    }
                }
                Some("N") => {
                    let v: Vec<&str> = t.collect();
                    let rec = (|| {
                        let id: usize = v.first()?.parse().ok()?;
                        let parent: i64 = v.get(1)?.parse().ok()?;
                        let ecol: HighsInt = v.get(2)?.parse().ok()?;
                        let elower = *v.get(3)? == "L";
                        let ebound: f64 = v.get(4)?.parse().ok()?;
                        let col: HighsInt = v.get(5)?.parse().ok()?;
                        let down_first = match *v.get(6)? {
                            "D" => Some(true),
                            "U" => Some(false),
                            _ => None,
                        };
                        let down_ub: f64 = v.get(7)?.parse().ok()?;
                        let up_lb: f64 = v.get(8)?.parse().ok()?;
                        let obj: f64 = v.get(9)?.parse().ok()?;
                        if id != keys.len() || parent >= id as i64 {
                            return None;
                        }
                        let key = if parent < 0 {
                            0
                        } else {
                            keys[parent as usize].wrapping_add(elem_hash(ecol, elower, ebound))
                        };
                        Some((
                            key,
                            OracleNode {
                                col,
                                down_first,
                                down_ub,
                                up_lb,
                                obj,
                            },
                        ))
                    })()
                    .ok_or_else(|| parse_err(path, ln + 1))?;
                    keys.push(rec.0);
                    nodes.entry(rec.0).or_insert(rec.1);
                }
                Some(_) => return Err(parse_err(path, ln + 1)),
            }
        }
        let mode = mode.unwrap_or(if nodes.is_empty() {
            OracleMode::Priority
        } else {
            OracleMode::Replay
        });
        let log = if log_path.is_empty() {
            None
        } else {
            let f = std::fs::File::create(log_path)
                .map_err(|e| format!("mip_branch_oracle_log {log_path}: {e}"))?;
            let mut w = BufWriter::new(f);
            let _ = writeln!(
                w,
                "nodes\tdepth\tnbranch\tfound\toutcome\trec_col\trec_x\tncand\trec_rank\trec_reliable\tchosen_col\tlp_obj\trec_obj"
            );
            Some(Mutex::new(w))
        };
        Ok(BranchOracle {
            mode,
            nodes,
            prio,
            log,
            colmap: Mutex::new(ColMap {
                restarts: -1,
                to_orig: Vec::new(),
                from_orig: HashMap::new(),
            }),
        })
    }

    /// The oracle of this solve, or `None` (option empty, a sub-MIP, or the file failed to load;
    /// a load failure is reported once on stderr and the search runs unchanged).
    pub(crate) fn get(ms: &HighsMipSolver) -> Option<Arc<BranchOracle>> {
        let path = &ms.options_mip_.mip_branch_oracle_file;
        if path.is_empty() || ms.submip {
            return None;
        }
        type Cache = Mutex<HashMap<(String, String), Option<Arc<BranchOracle>>>>;
        static CACHE: OnceLock<Cache> = OnceLock::new();
        let key = (path.clone(), ms.options_mip_.mip_branch_oracle_log.clone());
        let mut cache = CACHE
            .get_or_init(Default::default)
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        cache
            .entry(key)
            .or_insert_with_key(|(p, l)| match BranchOracle::load(p, l) {
                Ok(o) => Some(Arc::new(o)),
                Err(e) => {
                    eprintln!("{e}; branching oracle off");
                    None
                }
            })
            .clone()
    }

    /// The column map of the current restart.
    fn colmap(&self, ms: &HighsMipSolver) -> std::sync::MutexGuard<'_, ColMap> {
        let mut m = self.colmap.lock().unwrap_or_else(|e| e.into_inner());
        let ncol = ms.num_col() as usize;
        if m.restarts != ms.mipdata_.num_restarts || m.to_orig.len() != ncol {
            let idx = ms.mipdata_.post_solve_stack.get_orig_cols_index();
            m.to_orig = if idx.len() >= ncol {
                idx[..ncol].to_vec()
            } else {
                (0..ncol as HighsInt).collect()
            };
            m.from_orig = m
                .to_orig
                .iter()
                .enumerate()
                .map(|(j, &o)| (o, j as HighsInt))
                .collect();
            m.restarts = ms.mipdata_.num_restarts;
        }
        m
    }

    /// Decide at the current node. `fracints` is the LP's fractional list, `sol` the LP column
    /// values, `nodes` the node count so far (for the log only).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn decide(
        &self,
        ms: &HighsMipSolver,
        localdom: &HighsDomain,
        fracints: &[(HighsInt, f64)],
        sol: &[f64],
        pseudocost: &HighsPseudocost,
        depth: HighsInt,
        lp_obj: f64,
        nodes: i64,
        feastol: f64,
    ) -> (OracleChoice, Option<OracleTrace>) {
        let map = self.colmap(ms);
        let orig = |col: HighsInt| map.to_orig.get(col as usize).copied().unwrap_or(-1);
        let positions = localdom.get_branching_positions();
        if self.mode == OracleMode::Priority {
            let p: Vec<i64> = fracints
                .iter()
                .map(|&(col, _)| self.prio.get(&orig(col)).copied().unwrap_or(0))
                .collect();
            let maxp = p.iter().copied().max().unwrap_or(0);
            let restrict = p.iter().any(|&x| x != maxp);
            let trace = self.log.as_ref().map(|_| OracleTrace {
                head: format!(
                    "{nodes}\t{depth}\t{}\t0\t{}\t-1\t\t{}\t-1\t-1\t",
                    positions.len(),
                    if restrict { "prio" } else { "prio_all" },
                    fracints.len()
                ),
                tail: format!("\t{lp_obj}\tnan"),
            });
            let choice = if restrict {
                OracleChoice::Restrict(p.iter().map(|&x| x == maxp).collect())
            } else {
                OracleChoice::Keep
            };
            return (choice, trace);
        }

        let stack = localdom.get_domain_change_stack();
        let key = positions.iter().fold(0u64, |k, &p| {
            let chg = &stack[p as usize];
            k.wrapping_add(elem_hash(
                orig(chg.column),
                chg.boundtype == HighsBoundType::kLower,
                chg.boundval,
            ))
        });
        let rec = self.nodes.get(&key).copied();
        let cur = rec.and_then(|r| map.from_orig.get(&r.col).copied());
        let (outcome, choice) = match (rec, cur) {
            (None, _) => ("nokey", OracleChoice::Keep),
            (Some(_), None) => ("colgone", OracleChoice::Keep),
            (Some(r), Some(j)) => {
                let ju = j as usize;
                let (lb, ub) = (localdom.col_lower_[ju], localdom.col_upper_[ju]);
                let x = sol.get(ju).copied().unwrap_or(f64::NAN);
                if !(lb <= r.down_ub && r.up_lb <= ub && r.up_lb == r.down_ub + 1.0) {
                    ("domain", OracleChoice::Keep)
                } else if !(x >= r.down_ub - feastol && x <= r.up_lb + feastol) {
                    ("bracket", OracleChoice::Keep)
                } else if self.mode == OracleMode::Observe {
                    ("obs", OracleChoice::Keep)
                } else {
                    // unknown order: the nearer bound first
                    let down_first = r.down_first.unwrap_or(x - r.down_ub <= r.up_lb - x);
                    let frac = fracints.iter().any(|&(col, _)| col == j);
                    (
                        if frac { "replay" } else { "replay_int" },
                        OracleChoice::Branch {
                            col: j,
                            down_first,
                            down_ub: r.down_ub,
                            up_lb: r.up_lb,
                        },
                    )
                }
            }
        };
        let trace = self.log.as_ref().map(|_| {
            let (rcol, rx, rank, rel) = match (rec, cur) {
                (Some(r), Some(j)) => {
                    // rank of the recorded column among the fractional candidates by pseudocost
                    // score (0 = best); -1 when it is not fractional here
                    let rank = fracints
                        .iter()
                        .find(|&&(col, _)| col == j)
                        .map(|&(col, v)| {
                            let s = pseudocost.get_score_2(col, v);
                            fracints
                                .iter()
                                .filter(|&&(c2, v2)| pseudocost.get_score_2(c2, v2) > s)
                                .count() as i64
                        })
                        .unwrap_or(-1);
                    let x = sol.get(j as usize).copied().unwrap_or(f64::NAN);
                    (
                        r.col,
                        format!("{x}"),
                        rank,
                        pseudocost.is_reliable(j) as i64,
                    )
                }
                (Some(r), None) => (r.col, String::new(), -1, -1),
                (None, _) => (-1, String::new(), -1, -1),
            };
            OracleTrace {
                head: format!(
                    "{nodes}\t{depth}\t{}\t{}\t{outcome}\t{rcol}\t{rx}\t{}\t{rank}\t{rel}\t",
                    positions.len(),
                    rec.is_some() as i32,
                    fracints.len()
                ),
                tail: format!("\t{lp_obj}\t{}", rec.map(|r| r.obj).unwrap_or(f64::NAN)),
            }
        });
        (choice, trace)
    }

    /// Append the record of one branching with the column finally chosen (presolved index; -1
    /// when none was).
    pub(crate) fn finish(&self, ms: &HighsMipSolver, trace: OracleTrace, chosen: HighsInt) {
        let Some(log) = &self.log else { return };
        let orig = if chosen >= 0 {
            self.colmap(ms)
                .to_orig
                .get(chosen as usize)
                .copied()
                .unwrap_or(-1)
        } else {
            -1
        };
        let mut w = log.lock().unwrap_or_else(|e| e.into_inner());
        // flushed per line: the oracle lives for the process, so nothing drops the writer
        let _ = writeln!(w, "{}{orig}{}", trace.head, trace.tail);
        let _ = w.flush();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oracle_parses_tree_and_priorities() {
        let dir = std::env::temp_dir().join(format!("rusolve_oracle_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("o.txt");
        std::fs::write(
            &p,
            "# test\nM replay\nN 0 -1 -1 L 0 3 D 0 1 1.5\nN 1 0 3 U 0 4 U 0 1 2.5\n\
             N 2 1 4 L 1 7 - 0 1 3\nP 3 2\n",
        )
        .unwrap();
        let o = BranchOracle::load(p.to_str().unwrap(), "").unwrap();
        assert_eq!(o.mode, OracleMode::Replay);
        assert_eq!(o.nodes.len(), 3);
        assert_eq!(o.nodes[&0].col, 3);
        let k1 = elem_hash(3, false, 0.0);
        assert_eq!(o.nodes[&k1].col, 4);
        assert_eq!(o.nodes[&k1].down_first, Some(false));
        // the key of a path does not depend on the order of its changes
        let k2 = elem_hash(4, true, 1.0).wrapping_add(elem_hash(3, false, 0.0));
        assert_eq!(o.nodes[&k2].col, 7);
        assert_eq!(o.nodes[&k2].down_first, None);
        assert_eq!(o.prio.get(&3), Some(&2));
        // ids out of order and malformed lines are errors
        std::fs::write(&p, "N 1 -1 -1 L 0 3 D 0 1 0\n").unwrap();
        assert!(BranchOracle::load(p.to_str().unwrap(), "").is_err());
        std::fs::write(&p, "N x\n").unwrap();
        assert!(BranchOracle::load(p.to_str().unwrap(), "").is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
