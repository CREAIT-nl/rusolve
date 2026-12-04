# AGENTS.md: mip/prod_ls

Local search over the binaries of a MIP, with products completed in closed form. Not part of
HiGHS. Entry point: `prod_ls_if_new` (called from `mip_solver.rs` and `mip_solver_data/part3.rs`),
options `mip_prod_ls` (default off) and the `mip_assign_ls*` family (`mip_assign_ls`, `_construct`,
`_penalty`, `_eject` and `_ruin` default on, `_empty` default off).

## Files

| File | What it holds |
|---|---|
| `mod.rs` | Header with the sources of the original search (Fortet; Glover and Woolsey; Bentley; Lourenco et al.; Glover, Laguna and Marti), the constants, `Cfg` (the options, read once per call; the only place outside the report that reads the `mip_assign_ls*` fields), `prod_ls_if_new`, the `prod_ls` driver, the copy of the counters into the solve statistics. |
| `view.rs` | `ModelView`: the row-wise matrix, row bounds, costs, bounds, global-domain bounds, integrality, incumbent and root LP solution. `from_solver` reads what the search read before the view existed; tests build one from vectors. |
| `detect.rs` | Product rule (unchanged), choice rows, capacity rows, activation binaries, covered columns, the gate. The rules are summarised at the top of the file. |
| `state.rs` | `State` and the evaluator: `try_move`, `apply_one`, `apply_last`, `force`, `undo_to`, `moves_of`, `improve`, `descend`, `solution`, `build`. Row kinds, penalty weights, unassigned and excess counts, `Counters`. |
| `penalty.rs` | Weights, bump, decay and `descend_penalised` (`mip_assign_ls_penalty`). |
| `construct.rs` | `construct` and `regret_insert` (`mip_assign_ls_construct`; also the recreate step of the ruin lane). |
| `search.rs` | `Walk` (the per-call context) and `run`: initial descent, path relinking, rounds, the perturbation schedule. |
| `eject.rs`, `empty.rs`, `ruin.rs` | One file per extension lane (`mip_assign_ls_eject`, `_empty`, `_ruin`). Stubs until the lane fills them; each stub's doc comment names the citation it implements. |
| `test_util.rs` | `#[cfg(test)]` model builders (GAP, bin packing, QMKP with products, pair rewards), `State::for_test`, `Walk::for_test`. |

## Invariants

- **Declined models are untouched.** The assignment options are on by default, so `prod_ls_if_new`
  runs on every MIP. A model neither gate admits is scanned once from a read-only `ModelView`
  (`assignls_declined`), then skipped: no random draw, no write to the solver, only the
  call counters and `prodls_s`. The `Assign LS` report line prints only when a gate passed.
  Keep it so: a decline path must not draw from the solve's random state or mutate `ms`.
- **Legacy identity.** With every `mip_assign_ls*` option off (`--opt mip_assign_ls=false` and the five sub-options), `mip_prod_ls` behaves exactly as
  before the directory split: the same arithmetic, the same random draws in the same order, the same
  work counting. New code runs only in branches an option opens, or is integer counting that
  changes no float. A change to `try_move`, `descend`, `search.rs` or the budget must keep this.
- **Hard rows stay hard.** Only capacity rows become soft, and only under
  `mip_assign_ls_penalty`. A point goes to the MIP only when `State::feasible()` (no capacity
  excess, no unassigned partition item).
- **Lanes own only their file.** `eject.rs`, `empty.rs`, `ruin.rs`, their test file
  `crates/rusolve-cli/tests/assign_ls_<key>.rs` and their design note. They read no option fields
  and count into `State::cnt.<key>_tried` / `<key>_applied`.
- **Determinism.** The work budget (matrix entries touched) and the seed decide the result; the
  clock only stops the search at the time limit. With a `mip_assign_ls*` option on, the budget
  also depends on the allowance, which is a function of the solve's work ticks (`work.rs`), the
  model's `nnz` (through a capped cache factor), whether an incumbent exists and the work earlier
  calls used; ejection chains get a fixed share of each call's budget. No clock enters it. A call
  whose allowance is spent returns before building anything.
- **Round protocol.** A perturbation operator changes the state through `State::force` or
  `try_move` + `apply_last`, which log `Walk::undo` from the start of the round, queues the
  touched columns (`Walk::queue_from`), and returns whether anything changed. The driver descends
  and keeps or undoes the round. `undo_to` does not restore `obj`: save it first.

## Test

```
cargo test --release -p rusolve-ekk --lib prod_ls
cargo test --release -p rusolve-cli --test prod_ls --test assign_ls
```

Identity with the options off: `tools/bench/identity.sh` (20 of 20) with `IDENTITY_B_OPTS="--opt mip_assign_ls=false"`
against a build from before the default flip, and for the legacy search the same script with
`--opt mip_prod_ls=true` and the five default-on `mip_assign_ls*` options set false on a pair-reward pool.

## Extension recipe

1. Pick your file; implement `chain` or `perturb` using `State` and `Walk` only.
2. Count `tried` and `applied` in `st.cnt`; the driver copies them into the solve statistics and the
   `Assign LS` report line.
3. Test with `test_util` builders in the file, and end to end in your own file under
   `crates/rusolve-cli/tests/`.
4. Do not add option fields or touch `mod.rs`; the foundation registered all of them.
