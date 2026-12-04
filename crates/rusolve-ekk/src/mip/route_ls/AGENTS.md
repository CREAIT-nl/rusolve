# AGENTS.md: mip/route_ls

A routing heuristic for vehicle-routing and travelling-salesman models written as MIPs. Not part
of HiGHS. Entry point: `route_ls_if_new` (called from `mip_solver.rs` before the root through
`class_heur.rs`, after the root and in the node heuristics). Options: `mip_route_ls` (default on), its work budget
`mip_route_ls_work`, and the extension levers `mip_route_ls_inter` (default on) and
`mip_route_ls_rerun` (default off) and `mip_route_ls_orig` (default on). On by default it acts only on models that pass the gate and
the detection; every other model is read once and left as it was (see the invariants), so its
solve and its user log are those of the option off. The decline reason is logged at
`log_dev_level` 1 or higher.

## Files

| File | What it holds |
|---|---|
| `mod.rs` | Header with the sources, `Cfg` (the options, read once per call; the only place outside the report that reads the `mip_route_ls*` fields), `route_ls_if_new`, the `route_ls` driver, `point` (the MIP point of a routing solution) and `submit` (`try_solution`, else one LP completion through `try_rounded_point`). |
| `gate.rs` | `decline`: a pre-check called by `route_ls` before the model is copied into a `ModelView`. Counts, read in place, that every reading in `detect.rs` and `formulations.rs` needs (degree rows chosen as `detect_two_index` chooses them, arcs, conservation and unit rows). It must never decline a model `detect` admits, and gives `detect`'s reason when it declines: in test builds `detect` asserts both (`check_sound`). When `detect.rs` or `formulations.rs` loosens a rule, loosen the matching count here. |
| `detect.rs` | `Routing` (graph, arc costs and columns, resource relations, arc-conditional bounds on resources (`bnd`, from rows `b*w + a*x <= R` such as the return-to-depot row; applied in `Search::ok` and `schedule`), fleet bounds, arcs-only rows, lone-customer flags) and the two-index detection. The rules are summarised at the top of the file. `detect` falls back to `formulations::detect_other`. |
| `sisr.rs` | `Sol` and `Search`: the savings start (Clarke and Wright), SISR ruin and recreate with simulated annealing (Christiaens and Vanden Berghe), the intra-route polish (or-opt, 2-opt), resource propagation (`ok`) and `schedule` (earliest resource values along a route). |
| `ls.rs` | Inter-route local search (`mip_route_ls_inter`): relocate, swap, 2-opt* and SWAP* (Vidal) between two routes on granular neighbourhoods (Toth and Vigo), priced from the changed arcs and verified with `Search::ok`. The doc comment names the citations. |
| `formulations.rs` | `detect_other`: lifted Miller-Tucker-Zemlin rows, single-commodity flow (rewritten into the two-index form with virtual load rows) and the three-index vehicle form (`Routing::vcol`). A one-pass `scan` declines other models. Detection only, so no option. The flow reading needs the bound rows as written: presolve can merge them into the degree rows, and then the model is declined. |
| `rerun.rs` | `mip_route_ls_rerun`: `decode` (routes of a MIP point), `due` (a rerun when the tree itself lowered the incumbent below `routels_last_ub`; each gets a quarter of the first call's budget, at most 6, total work within twice the first budget), `declined` (a rerun the detection declines counts and waits for the next incumbent), `start` (shorter of the decoded incumbent and the kept best, each only if `usable` on the graph detected now), `keep` (only solutions the MIP accepted, `State` on `HighsMipSolver::routels`). |
| `orig.rs` | `mip_route_ls_orig`: when the presolved model is declined, `read` builds a `ModelView` of `HighsMipSolver::orig_model_` (`view_of`, column bounds as the domain) and runs the same gate check (`gate::check`) and detection; `reduce` maps a point of the original model into the presolved space with `HighsPostsolveStack::getReducedPrimalSolution`, the path a user-supplied start takes (`queryExternalSolution`). A point that does not map is dropped and counted (`routels_orig_unmapped`); one the presolved rows reject is counted (`routels_orig_rejected`) and, if it is the last best, goes to the one LP completion. No rerun on a model read this way. |
| `tests.rs` | Unit tests on `ModelView`s built with `prod_ls::test_util::Mb`: TSP with MTZ rows against enumeration, CVRP variants, VRP with time windows, declines. |
| `forms_tests.rs` | Tests of `formulations.rs`: each formulation (detect, search, a point every row accepts, with flows and per-vehicle loads completed by the test), near-misses with the reason of the decline, and other kinds of model. |

## Invariants

- **Option off, solve untouched.** With `mip_route_ls` off, `route_ls_if_new` returns before it
  reads anything but the option. With it on and `mip_route_ls_rerun` off, the heuristic runs at
  most once per solve (`routels_calls`).
- **Declined models are untouched.** A model the detection declines is read once (in place by
  `gate.rs`, or into a `ModelView` when the gate passes it) and left: no random draw, no write to the solver except `routels_calls`,
  `routels_declined` and `routels_s`. A rerun is never attempted on a declined model.
  With `mip_route_ls_orig` on, a declined presolved model is also read once from the original model; if that is declined too, the only writes are `routels_orig_declined` and `routels_s`.
- **Only feasible points leave.** A route enters a solution only when `Search::ok` accepts it
  (resource rows propagated forward from the depot, bounds respected, lone customers allowed)
  and every arc exists. The MIP still checks every point (`try_solution`); a point it rejects is
  completed by at most one LP per call.
- **Determinism.** The work budget (`Search::work`: insertion positions, propagation steps,
  polish moves) and the seed decide the result. The clock only stops the search at
  `TIME_SHARE` of the time left. The search also stops after `PATIENCE_PER_NODE` * nodes
  iterations in a row without a new best (`Search::patience`, `mod.rs::patience`). Lanes count
  their work into `Search::work` and draw randomness from `Search::rng` only.
- **Lanes own only their file.** `ls.rs`, `formulations.rs` (plus `point` in `mod.rs` for
  vehicle-indexed arcs and virtual resources), `rerun.rs`, their tests and their design notes.
  They read no option fields: `Cfg` is read in `mod.rs` and passed on (`Search::inter`).

## Test

```
cargo test --release -p rusolve-ekk --lib route_ls
cargo test --release -p rusolve-cli --test route_ls --test route_ls_inter --test route_ls_forms --test route_ls_rerun
```

With the option off nothing runs. With it on (the default), a model the gate or the detection
declines keeps its solve; `tools/bench/identity.sh` checks both.

## Extension recipe

1. Pick your file and replace the stub; keep the signature its caller uses.
2. Use the `Search` accessors (`g`, `neighbours`, `ok`, `route_len`, `rng`, `work`, `spent`);
   add one in `sisr.rs` only if your lane needs it, next to the others.
3. Test with `Mb` models in `tests.rs` (or a test module in your file), and end to end in your
   own file under `crates/rusolve-cli/tests/`.
4. Do not add option fields: the foundation registered all of them.
