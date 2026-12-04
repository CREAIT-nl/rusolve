# AGENTS.md: mip/fcnd_ls

A primal heuristic for MIPs with fixed-charge structure: multicommodity capacitated fixed-charge
network design, capacitated facility location with multi-sourcing, single-item lot sizing with
setup costs, and other models whose binaries open capacity for continuous flows. Not part of
HiGHS. Entry point: `fcnd_ls_if_new` (called once from `mip_solver.rs` before the root through
`class_heur.rs`, next to `route_ls_if_new`; never in a sub-MIP). Options: `mip_fcnd_ls` (default on), its work budget
`mip_fcnd_ls_work` (simplex iterations), and the extension levers `mip_fcnd_ls_memory`,
`mip_fcnd_ls_capscale` and `mip_fcnd_ls_polish` (default off), and the budget levers
`mip_fcnd_ls_relbudget` (the loop also stops after `REL_UNITS` times the first flow LP's work,
inside the absolute budget, `hard_budget`) and `mip_fcnd_ls_skip_nh` (`mip_netdesign_heur` stands
aside on an admitted model the heuristic found a point for, `skips_netdesign_heur`; both default
off), and `mip_fcnd_ls_cold` (default on: every flow LP from scratch with the dual simplex,
`FlowLp::set_cold`). Log letter `G`, solution source
`kSolutionSourceFcndLs`, report line `Fixed-charge LS`.

`netdesign_separator.rs` holds an older slope-scaling pass (`mip_netdesign_heur`), run after the
root LP on a copy of it, for capacity rows with unit flow coefficients only. This module is the
general one: it runs before the root, reads the presolved matrix, accepts general and presolved
linking rows, and counts its work deterministically.

## Files

| File | What it holds |
|---|---|
| `mod.rs` | Header with the sources, `work_cap` (the iteration cap by model size and time limit, with a floor that leaves cheap whole runs alone; its comment holds the rule and the evidence), `Cfg` (the options, read once per call; the only place outside the report that reads the `mip_fcnd_ls*` fields), `Pattern`, `Sink`, `Run` (the shared state: structure, flow LP, pool of the best patterns, counters; `pattern`, `offer`, `complete`), `fcnd_ls_if_new`, `methods` (the order the methods run in), the `fcnd_ls` driver and `submit` (`try_solution`, else one LP completion through `try_rounded_point`). |
| `detect.rs` | `Link`, `Design`, `Fcnd` (with `needs_open` and `load`) and `detect`. The rules are at the top of the file. One pass over the rows, declines with a reason. |
| `flow.rs` | `FlowLp`: the model with the designs as fixed columns, in a nested `Highs` (simplex, presolve off, one thread), basis kept between solves, primal simplex after cost-only changes, dual after bound changes (`mip_fcnd_ls_cold`: every solve from scratch, dual; the header gives the measurements). Work is simplex iterations against the budget; the clock is a backstop. |
| `slope.rs` | Dynamic slope scaling (Kim and Pardalos 1999). Stops at a fixed point, after `STALL` LPs without a better point, or at `MAX_ITERS`; completes the best pattern at the end (a completion the work or the clock cuts is the stop reason). |
| `perturb.rs` | `mip_fcnd_ls_memory`: slope scaling with Lagrangean perturbation (residual fixed cost after the duals of the design's linking rows) and long-term memory (cost-weighted design frequencies; intensification and diversification passes), Crainic, Gendron and Hernu 2004. Constants are ours, not the paper's. Tests in the file. |
| `capscale.rs` | `mip_fcnd_ls_capscale`: capacity scaling (Katayama, Chen and Kubo 2009): the LP relaxation with each design's capacity rescaled towards its flow until the pattern settles, then a small capped sub-MIP over the surviving designs. Constants are ours. Tests in the file. |
| `polish.rs` | `mip_fcnd_ls_polish`: a restricted MIP over the designs open in the best patterns, every other design fixed closed, with a cutoff at the incumbent and node caps (Gendron, Hanafi and Todosijevic 2018). Runs on the solve's scheduler. Tests in the file. |
| `tests.rs` | Unit tests on `ModelView`s built with `prod_ls::test_util::Mb`: a fixed-charge network flow and a two-commodity network design against enumeration of the designs, facility location, lot sizing, presolved linking rows, declines. Every submitted point is checked against every row and bound. |

## Invariants

- **Option off, solve untouched.** With `mip_fcnd_ls` off, `fcnd_ls_if_new` returns before it
  reads anything but the option. With it on, the heuristic runs at most once per solve
  (`fcndls_calls`).
- **Declined models are untouched.** A model the detection declines is read once into a
  `ModelView` and left: no LP, no random draw, no write to the solver except `fcndls_calls`,
  `fcndls_declined` and `fcndls_s`.
- **Only flows of the model leave.** Every point is an optimal solution of the flow LP (every
  row and bound of the model with the designs fixed), with each design set to one exactly when
  one of its linking rows needs it (`Fcnd::needs_open`). The MIP still checks every point
  (`try_solution`); a rejected last best is completed by one LP (`try_rounded_point`).
- **Only improving points leave.** `Run::offer` sends a point to the sink only when it beats
  every point offered before; the pool keeps the best distinct patterns for the lanes.
- **Determinism.** The work budget (simplex iterations of the flow LP, cut by `work_cap` to a
  share of the time limit, never the time left, at a fixed throughput per nonzero, at least a
  fixed floor, `hard_budget`; `mip_fcnd_ls_relbudget` only stops earlier, on work too) and the
  seed decide the result; the clock stops the run at `TIME_SHARE` of the
  time left, a backstop. Lanes solve only through `Run::lp` and draw randomness only from
  `Run::rng`.
- **Lanes own only their file.** `perturb.rs`, `capscale.rs`, `polish.rs`, their tests and their
  design notes. They read no option fields: `Cfg` is read in `mod.rs`.

## Test

```
cargo test --release -p rusolve-ekk --lib fcnd_ls
cargo test --release -p rusolve-cli --test fcnd_ls
```

With the option off nothing runs, so identity holds by construction; `tools/bench/identity.sh`
checks it.

## Extension recipe

1. Pick your file and replace the stub; keep `run(r: &mut Run, sink: &mut Sink)`.
2. The API: `r.fc` (designs, links, loads, `needs_open`, `load`); `r.lp` (`set_costs`,
   `restore_costs`, `set_level` to close a design or scale its capacity, `set_bounds`,
   `reset_bounds`, `solve`, `x`, `row_duals`, `col_duals`, `objective`, `lp`, `work_left`,
   `exhausted`, `seconds_left`); `r.offer(x, sink)` for any flow solution, `r.complete(open, sink)`
   for a design pattern; `r.pool` (best patterns first), `r.rng`.
3. Leave the LP as you found it: true costs (`restore_costs`) and original bounds
   (`reset_bounds`), so the next method starts from a known state.
4. Test with `Mb` models in `tests.rs` (or a test module in your file), and end to end in your
   own file under `crates/rusolve-cli/tests/`.
5. Do not add option fields: the foundation registered all of them.
