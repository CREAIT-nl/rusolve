# AGENTS.md: mip/cover_ls

A primal heuristic for set covering and set partitioning MIPs and their close relatives:
multicover rows (`sum >= b`) and packing (GUB) rows (`sum <= 1`), as in crew pairing, crew and
staff rostering, shift scheduling and facility covering. Not part of HiGHS. Entry point:
`cover_ls_if_new` (called once from `mip_solver.rs` before the root through `class_heur.rs`, after
`fcnd_ls_if_new`;
never in a sub-MIP). Options: `mip_cover_ls` (default on), its work budget `mip_cover_ls_work`
(elementary operations), and the extension levers `mip_cover_ls_lagr` and
`mip_cover_ls_kernel` (default on), `mip_cover_ls_wls` (default off), `mip_cover_ls_stall` (each method gets its own share of
the work and a stall stop; order lagr, wls, kernel), `mip_cover_ls_kernel_pay` (the kernel
search runs its sub-MIPs only without an incumbent or while the gap from it to the LP or
Lagrangian bound is more than half of the incumbent, and stops at the bound),
`mip_cover_ls_sub_probing_off` (the restricted sub-MIPs skip presolve probing, which on dense
partition rows can cost more than a sub-MIP's time share),
`mip_cover_ls_negcost` (admits a negative-cost free column that only cover rows hold, fixed at
one) and `mip_cover_ls_pre` (the greedy and lagr on the original model before
presolve, the point set as the start after presolve; entry points `pre::before_presolve` and
`pre::after_presolve` in `mip_solver.rs`). Every lever here except `mip_cover_ls_wls` is on by default; a model the
detection declines is read once and left, and the decline reason is logged at `log_dev_level` 1. Log letter
`K`, solution source `kSolutionSourceCoverLs` (30), report line `Cover LS`.

## Which models it takes

Every column binary (a column the global domain fixes may have any cost; a free column needs a
cost `>= 0`); every row all `+1` or all `-1` and, after integer rounding of its bounds, a cover,
partition, packing or free row; at least one cover or partition row; minimisation. Declined:

- a maximisation. Presolve turns one into a minimisation with negated costs, so a
  maximisation with positive costs reaches the gate as negative costs and is declined by the
  cost rule; with presolve off it is declined as a maximisation.
- a free column with a negative cost (presolve fixes most of them at one already). With
  `mip_cover_ls_negcost` one that no partition or packing row holds is fixed at one in every
  point instead; one a partition or packing row holds still declines, with that reason. On
  air05, sppnw18 and sppnw41 presolve leaves the negative cost in partition rows (and, on
  air05 and sppnw41, rows with a coefficient of minus one), so the lever does not admit them;
- a continuous or general integer column, a coefficient other than one, mixed signs,
  `sum <= k` or `sum = k` with `k >= 2` (unless it binds nothing), a two-sided cover row.

The full rules and reasons are at the top of `gate.rs`. The gate reads the solver's arrays in
place (`O(n + nnz)`, no allocation); `detect.rs` runs the same function on the `ModelView` before
it builds the instance, so the two cannot disagree.

## Files

| File | What it holds |
|---|---|
| `mod.rs` | Header with the sources and the shared API, `Cfg` (the options, read once per call; the only place outside the report that reads the `mip_cover_ls*` fields), `Sink`, `Work` (budget and clock), `State` (point, per-row counts, objective, violation), `Run` (`spend`, `exhausted`, `delta`, `flip`, `offer`, `best`, `rng`), `cover_ls_if_new`, `methods` (the order the methods run in), the `cover_ls` driver and `submit` (`try_solution`, else one LP completion through `try_rounded_point`). |
| `gate.rs` | `Kind`, the `Src` trait (solver arrays or `ModelView`), `column`, `row`, `check` and `decline`. |
| `detect.rs` | `Cover` (rows as ranges `lo..=up`, incidence both ways, costs, fixings, `viol`) and `detect`. |
| `greedy.rs` | Chvatal's ratio greedy (lazy heap, never over-covers a partition or packing row), then redundant-column removal most expensive first. Submits nothing when a row stays short. |
| `submip.rs` | `model_lp`, `relaxation` (LP values, row duals, reduced costs, charged to the work) and `restricted` (a sub-MIP over an allowed set of columns, started from `Run::best`, cutoff at its objective, presolve probing off with `mip_cover_ls_sub_probing_off`; the pattern of `fcnd_ls/polish.rs`). |
| `lagr.rs` | `mip_cover_ls_lagr`: the Lagrangian heuristic of Caprara, Fischetti and Toth (1999): sign-correct multipliers per row kind, core pricing, subgradient with their step rule, their score greedy, column fixing (three phases) and the `delta`/`pi` refinement. The bound stays internal. Its header lists every extension and deviation. |
| `wls.rs` | `mip_cover_ls_wls`: weighting local search (Yagiura, Kishida and Ibaraki 2006; Umetani 2017): one weighted violation for cover, partition and packing rows, 1-flip and 2-flip moves over a violated row's columns, 2-flip pairs from a lazily built neighbour list, weights grown at local minima, the cost bound below the incumbent, tabu and restarts. Its header lists the deviations from the papers; its tests are in `wls/tests.rs`. |
| `kernel.rs` | `mip_cover_ls_kernel`: kernel search (Angelelli, Mansini and Speranza 2010): the LP support plus the incumbent as the kernel, the rest in buckets by reduced cost, restricted sub-MIPs over kernel plus bucket with the incumbent as cutoff; the header lists the deviations from the paper. |
| `pre.rs` | `mip_cover_ls_pre`: `search` (detection, greedy and lagr on a `ModelView` of the original model, read with `route_ls::orig::view_of`, work budget only), `complete` (the greedy from a given point, then the reduction), `before_presolve`, and `after_presolve`, which sets the point as the user-start fields only when its presolved image (`route_ls::orig::reduce`) is feasible with the same objective, else completes the image in the presolved space and postsolves it. Report line `Cover LS pre`. |
| `tests.rs` | Unit tests on `ModelView`s built with `prod_ls::test_util::Mb`: set covering against enumeration, multicover, set partitioning (completed and not), GUB packing rows, negated rows and fixed columns, declines, rounding, flip deltas, determinism, the LP and sub-MIP helpers. Every submitted point is checked against every row and bound. |

## Invariants

- **Option off, solve untouched.** With `mip_cover_ls` off, `cover_ls_if_new` returns before it
  reads anything but the option. With it on, the heuristic runs at most once per solve
  (`coverls_calls`).
- **Declined models are untouched.** A model the gate declines is read once in place and left:
  no copy, no random draw, no write to the solver except `coverls_calls`, `coverls_declined`
  and `coverls_s`.
- **Every row admitted is respected.** The instance keeps every row that can bind, and a
  feasible `State` (`viol == 0`) satisfies every one of them, so every point offered satisfies
  every row and bound of the presolved model. The MIP still checks every point
  (`try_solution`); a rejected last best is completed by one LP (`try_rounded_point`).
- **Only improving points leave.** `Run::offer` sends a state to the sink only when it is
  feasible and beats every point offered before; it recomputes the objective from scratch.
- **Determinism.** The work budget (`Run::spend`, one unit per elementary operation) and the
  seed decide the result; the clock stops the run at `TIME_SHARE` of the time left and is read
  at most once every `CLOCK_EVERY` units. Lanes draw randomness only from `Run::rng`.
- **No root LP.** The hook runs before the root, so there are no root LP values or duals.
  Lanes compute their own: Lagrangian multipliers by subgradient, the LP by
  `submip::relaxation`.
- **Lanes own only their file.** `lagr.rs`, `wls.rs`, `kernel.rs`, their tests and their design
  notes. They read no option fields: `Cfg` is read in `mod.rs`.

## Test

```
cargo test --release -p rusolve-ekk --lib cover_ls   # includes wls/tests.rs
cargo test --release -p rusolve-cli --test cover_ls
cargo test --release -p rusolve-cli --test cover_ls_lagr
cargo test --release -p rusolve-cli --test cover_ls_pre
```

With the option off nothing runs, so identity holds by construction; `tools/bench/identity.sh`
checks it.

## Extension recipe

1. Add a file with `run(r: &mut Run, sink: &mut Sink)` and call it from `methods` in `mod.rs`
   behind its own lever.
2. The API: `r.cv` (`n`, `m`, `row`, `col`, `lo`, `up`, `kind`, `cost`, `fixed`, `viol`);
   `State::new`, `State::from_x`, `State::from_point`; `r.delta(st, j)` and `r.flip(st, j)`;
   `r.offer(st, sink)`; `r.best`, `r.best_obj()`; `r.spend(units)`, `r.exhausted()`,
   `r.work.seconds_left()`; `r.rng`; `submip::relaxation(r)` and
   `submip::restricted(r, allowed, nodes, share)`.
3. Charge every loop to the work with `r.spend`, and test `r.exhausted()` between steps.
4. A column with `fixed == Some(v)` stays at `v` in every state you offer: `State::new` starts
   there, so never flip it.
5. Test with `Mb` models in `tests.rs` (or a test module in your file), and end to end in your
   own file under `crates/rusolve-cli/tests/`.
6. A new lever is a new option: register it, read it in `Cfg` (`mod.rs`) and regenerate the
   docs.
