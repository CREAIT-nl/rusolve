# Relax-and-fix start (`mip_relax_fix`)

A start heuristic for planning MIPs with a time axis (unit commitment, lot sizing, time-indexed
scheduling). The axis is declared through column names, not detected from the matrix: the period of
a column is a numeric token of its name. `mip_relax_fix_index` says which one, counted from the end
(1 = the last); tokens are the maximal digit runs, so `u_GEN7773_34`, `y0_8`, `x0_1_398`, `x_3_5`
and `x[3,5]` all work with the default. The point it finds is installed as a start through
`Highs::set_solution`, so every front end (CLI, Python, MCP) gets it, and the MIP adopts it only
if its own feasibility check accepts it. Off by default; with the option off nothing runs.

## What it does

1. Distinct periods among the integer columns are ranked; fewer than 2, or no column names, and it
   logs one line and does nothing. A start the user already set is left alone.
2. Relax-and-fix (Pochet and Wolsey, *Production Planning by Mixed Integer Programming*, 2006,
   ch. 3-4): consecutive windows of `mip_relax_fix_window` periods (0 = about eight windows), shifted
   by window minus `mip_relax_fix_overlap`. In window k the integer columns of earlier windows are
   fixed at the values found, those of window k are integer, later ones are continuous
   (`mip_relax_fix_future` = 0) or dropped with every row that touches them
   (`mip_relax_fix_future` = 1, for models whose root LP is the wall; rows that link a window to
   the future, such as stock balances at the window edge or horizon-wide totals, are dropped too,
   which relaxes the window). An infeasible window is retried once with the previous window
   unfixed; with `mip_relax_fix_future` = 1 a last retry keeps the future relaxed instead of
   dropped, since the dropped rows are where a window looks ahead. If that fails too, nothing is
   installed.
3. Fix-and-optimize (Helber and Sahling, Int. J. Production Economics 123, 2010): while its work budget remains,
   free the integers of one block of periods, then of two neighbouring blocks, fix the others at the
   incumbent, re-solve with the incumbent as start, and keep improvements.

Columns with no period token stay as they are in every window and are free in every improvement
sub-problem: a value chosen before the later periods are seen would only constrain them.

## Determinism

What ends each sub-problem and each phase is deterministic: a node limit per sub-problem (2000 for
a window, 500 for an improvement solve), a limit in the MIP's deterministic work units
(`src/work.rs`) per sub-problem, and one work budget per phase. The budget is 1e8 units per second
of the heuristic's share; 60 % of it is for the windows, which give a window a third of what is
left (a half, then all, for the last two), and 40 % for the fix-and-optimize passes, which also
end after two sweeps without improvement. The budgets of the two phases are separate. A window's
work limit ends its search only once it holds a point, so a window can overrun its limit (by its
root LP at least). The clock is only a backstop: every sub-solve gets the whole time the heuristic
has left as its time limit.

Guarantee: for a given `random_seed`, model and options, the sub-problems, their order and their
stopping points are the same on every machine and under any load, **as long as the clock backstop
does not bind**. `stats.phases.relax_fix.clock_bound` and the log line tell when it did (it is set whenever the deadline
passed during or between sub-solves, whatever status the sub-solve reported, because the MIP tests its work limit before its time
limit); then the start may depend on speed. Whether it binds depends on the model, because the budget does not control the
root LPs of the windows or how far a sub-solve runs past its work limit before the MIP first tests it. Measured on one machine
(`--seed 0 --threads 1`, `--node-limit 200`, one run alone and two copies pinned to one core, identical stats in both):

| instance | share | alone | two copies on one core | result |
|---|---|---|---|---|
| clst_12x15_test0351 | 7.5 s | 1.2 s | 2.3 s | same stats |
| clst_24x30_test0371 | 7.5 s | 1.3 s | 2.5 s | same stats |
| uc_rts_gmlc_20200127 | 90 s | 25 s | 55.5 s | same stats |
| uc_rts_gmlc_20200127 | 60 s | 25 s | 56 s | same stats, but only 4 s of margin |

With `mip_relax_fix_future` = 0 every window of a large unit-commitment model starts with the root
LP of the whole model (about 25 s for eight windows here), so such a model needs a share of at least 90 s
(`mip_relax_fix_time_frac` times `time_limit`) for the guarantee to hold under a 2x slowdown, or `mip_relax_fix_future` = 1.
Quality: on clst_24x30_test0371 the start is 27 % above the optimum (39 % after the windows, before the improvement passes; the windows stop at their first
incumbent once their work share is used); the MIP still proves the optimum. The heuristic is skipped
when `solve_relaxation` is on; nested solves run with one thread, no racing and no
improving-solution file.

## Time

The heuristic may use `mip_relax_fix_time_frac` (default 0.25) of `time_limit` (240 s when there is
none); its time is taken off the limit the MIP gets. Sub-problems are solved by nested instances with
the lever off, one thread, no output, and the run's seed.

## Report

A log line, and `stats.phases.relax_fix` in the JSON envelope: periods, windows, sub_solves,
construction_objective, objective, time_s, work (units of all sub-solves), clock_bound, installed, status. The other `phases` times (`total_time_s`,
`first_incumbent`) run on the MIP's clock, which starts after the heuristic; `stats.time_s` includes it.
The log line is printed only with `output_flag` and `log_to_console` on.
