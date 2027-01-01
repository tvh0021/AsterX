# How resistive mode solves and repairs a cell

This file describes two parts of resistive mode that no parameter controls, or controls only in part, and that a user of the results should know: the implicit solve for the electric field, and the repair at the end of each step. It describes version 0.3.0. The solve at held pressure (sections 2, 4, 10 and 11) is new in this version. So is the electric field that evolves in excised cells (sections 2 and 7). The releases 0.0.1 to 0.2.2 were published as 1.0.1 to 1.2.2; CHANGELOG-resistive.md has the table. The text follows the code in `AsterX/src/resistive/`; each section names the file.

Contents:

1. The equations of one implicit stage
2. The solve, step by step
3. Stiffness continuation
4. Tolerance and iteration limit
5. The implicit step at fourth order
6. The end of a step, in order
7. The tau clamp
8. The atmosphere reset
9. Caps
10. The stop after repeated failures
11. Log lines
12. What the literature supports

Units are those of the code (c = 1, and factors of 4 pi absorbed in the fields). Indices are moved with the spatial metric. D, S_i, tau, E^i and B^i are the undensitized conserved mass, momentum, energy, electric field and magnetic field; s is the square root of the determinant of the spatial metric, alpha the lapse, sigma the conductivity, and Gamma the adiabatic index of the `IdealGas` equation of state.

## 1. The equations of one implicit stage

Files: `resistive_ohm.hxx`, `resistive_implicit.hxx`.

The conduction current in Ohm's law is

    J = sigma W [ E + v x B - (E.v) v ]

It is stiff when sigma times the time step is large, so the IMEX integrators treat it implicitly and everything else explicitly. An implicit stage starts from the stage base (D, S_i, U_tot = tau + D, B^i, E_*^i) that the explicit part delivers. Mass, momentum, total energy and B do not change in the stage. Only E does:

    E = E_* - K W [ E + v x B - (E.v) v ],    K = h alpha sigma

where h is the time step times the diagonal coefficient of the integrator. At a fixed velocity this has a closed form. With lambda = K W, a = 1/(1 + lambda) and b = 1/(1 + lambda/W^2),

    E = a E_* - lambda a (v x B) + (b - a) (E_*.v) v / v^2

and the last term is absent at v = 0. For large lambda it goes over into E = -v x B, the ideal-MHD field, without a difference of large numbers.

The velocity is not known, because the split of the fixed momentum and energy into fluid and field parts depends on E. The unknown of the solve is w = W v, three numbers per cell. For a trial w the code computes E(w) from the closed form, then

    U_f = U_tot - (E^2 + B^2)/2                    energy of the fluid
    p   = k (U_f - D W)/(W^2 - k),  k = (Gamma - 1)/Gamma
    Z   = U_f + p
    F_i = Z w_i / W + (E x B)_i - S_i              residual

F = 0 says that fluid momentum and field momentum add up to S.

## 2. The solve, step by step

File: `resistive_implicit.hxx`, function `stage_solve`. Every cell that is not excised goes through these steps until one succeeds:

1. **Pre-check.** A state with E = E_* must be able to hold a fluid: D > 0 and U_f > sqrt(D^2 + S_f^2), where S_f is the momentum left after subtracting E x B. For the integrators whose first stage is explicit (`IMEX42L`, `ARK436L2SA`), the closed-form E at the starting velocity may pass the test in place of E_*. If the test fails and the ideal-MHD recovery of the same totals finds no solution either, the cell goes straight to step 5.
2. **Newton from the current velocity.** Newton iterations on F = 0 with the analytic 3 x 3 Jacobian, solved with pivoting. A step is at most 2 (1 + |w|) long, and it is halved, down to about a thousandth, until |F| gets smaller.
3. **Newton from the ideal-MHD velocity.** The same iterations, started from the velocity that an ideal-MHD recovery (Palenzuela) gives for the same totals.
4. **Stiffness continuation** (section 3), if K > 0.
5. **Last resort.** The cell is marked as failed, and the repair at the end of the step looks at it (section 6). The field it takes depends on the integrator:
   - With `IMEX32L` it keeps E_*.
   - With `IMEX42L` and `ARK436L2SA` the code solves a smaller problem, the solve at held pressure (function `implicit_stage_hold`). It keeps the pressure of the state that the solve starts from (0 if that is negative) and drops the energy equation. Newton iterations from the current velocity then solve F = 0 for w, with E(w) from the closed form and Z = D W + p W^2 / k. The result is accepted if |F| / U_tot is at most `AsterX::resistive_imp_tol`, and the cell takes its E. If the recovery at this E finds no fluid state, the recovery still counts as failed, and the cell takes the fluid state of the solve too. That state then also replaces the saved state, which a later recovery that fails falls back to. At fourth order every cell is recovered once more after the solve.
   - If D <= 0, or if the solve at held pressure fails too, the cell takes the closed-form E at the starting velocity. It does not keep E_*, which contains an explicit term of size sigma times the time step: the next step would multiply that term.

   The closed-form E at the starting velocity does not follow the change of the momentum in the stage, so it can be far from the field of the velocity that the recovery then finds. The explicit first stage of the next step multiplies this mismatch by about K W. The solve at held pressure avoids it.

A solution is accepted in steps 2 to 4 if |F| / U_tot is at most `AsterX::resistive_imp_tol`, p > 0, and D > 0 and U_f > sqrt(D^2 + S_f^2) hold at the new E.

With `AsterX::resistive_imp_fallback = "abort"` a cell that reaches step 5 stops the run with `RESISTIVE-RECOVERY-FAILED`. That value is meant for tests. The default, `"backup_chain"`, goes on.

An excised cell is not solved. It takes the closed-form E at the velocity of the black-hole interior state. By default (since 0.3.0) that is the drift velocity of its own E and B (section 7). With `AsterX::resistive_excised_drift_vw` = 0 it is zero, or the velocity of `Con2PrimFactory::vwlim_BH`.

## 3. Stiffness continuation

File: `resistive_implicit.hxx`, function `stage_continuation`. It has been part of resistive mode from the start and cannot be switched off.

The stiffness K decides how hard the solve is. At small K the field hardly changes and Newton starts close to the solution; at large K a poor starting velocity can send it astray. Continuation solves an easy problem first and follows its solution to the real one:

1. From the current velocity, solve with K/10, then K/100, and so on, at most 12 decades, until one solve is accepted. If none is, the cell goes to the last resort.
2. Climb back in log10(K). The first step is one decade. Each solve starts from the solution of the previous one, and the last one uses K itself.
3. If a solve on the way up fails, halve the step and try again. If the step falls below 1/64 of a decade, give up; the cell goes to the last resort.

Only the solution at the full K is used. The continuation changes how the solution is found, not the equation that it solves, and it meets the same acceptance test.

Following a parameter in this way is a general technique for nonlinear equations. We found no paper on resistive relativistic MHD that describes it for this solve (section 12).

How often it acts:

- In the test that solves 30,000 random admissible states, with conductivity times time step from 1e-3 to 1e8, 120 states (0.4%) needed step 3 or 4 and none failed. With the continuation switched off in a private build, step 3 alone solved 110 of them. The other 10, between 2 and 5 at each of Gamma = 4/3, 5/3 and 2, stayed unsolved. So about one state in 3,000 of this test is solved only by the continuation.
- Five short runs with v0.2.1 were made with the continuation on and off: a prepared cell that needs repair, the decay of E at conductivity 1e8, the Balsara 1 shock tube at 1e6 and 1e8, and an excised black hole. The output was the same bit for bit, apart from the timer files. In all of them together 7 solves failed for good, with and without it.
- The log of a run does not count successful continuations. `flagged` in `RESISTIVE-COUNTERS` counts the solves for which the whole chain, continuation included, found nothing. In a magnetically arrested torus at conductivity 1e4 (spin 0.9375, 16.8 million cells) the mean was at most 31 solves per step over the first 769 M (an upper bound, see "Totals on refined grids" in section 11).

Evidence: suite test `Census` and the five runs, on a Mac; torus run 154358. Project test records (not public).

## 4. Tolerance and iteration limit

`AsterX::resistive_imp_tol` (default 1e-12) is the tolerance on |F| / U_tot. `AsterX::resistive_imp_max_iter` (default 30) limits the Newton iterations of one attempt, that is, of one start in steps 2 and 3 or one value of K in step 4. The ideal-MHD recovery of steps 1 and 3 takes the same two numbers; there the tolerance is the relative width of the bracket around the root.

Reaching 30 is not a failure by itself: the next step of the chain takes over. **30 has not needed to be raised in any of our tests, but it is not proven that 30 is always enough.** A run may need more, which is why the limit stays a parameter. What we know:

| Runs | What the log shows |
|---|---|
| 30,000 random admissible states, conductivity times time step from 1e-3 to 1e8 | The largest number of iterations of an accepted attempt is 28 at Gamma = 4/3, 27 at 5/3 and 17 at 2. No state is left unsolved |
| The same states with a limit of 50 | 28, 27 and 40. The state that takes 40 iterations is solved from another start, in at most 17, when the limit is 30 |
| Second-order tests of the suite: decay of E at conductivity 0 to 1e8, Alfven waves, excision, mesh refinement, restart, blast wave | No returned interior attempt used all 30, except in the test that prepares cells which cannot be solved |
| Fourth-order tests of the suite, 143 GPU runs with the limit at 30 | No returned interior attempt used all 30 |
| Magnetically arrested torus, second order, conductivity 1e4, caps 100 and 200 | In a median of 24 solves per step, at most 167, out of 16.8 million cells, the returned attempt used all 30, over the first 769 M |
| The same torus for 50 M, conductivity 1e6, caps 100 and 1000 | The same for a median of 70 solves per step, at most 83 |

These rows, except the first two, come from `cap_hits` in the `RESISTIVE-COUNTERS` lines. The torus rows are upper bounds, because on a refined grid the counter includes covered coarse cells (section 11). For each interior cell the counter uses one number: the iteration count of the attempt that the solver returns, whether that attempt was accepted or failed. Every attempt that was discarded on the way is left out. A zero therefore means that no returned interior attempt reached the limit, not that no attempt did. For example:

- An attempt from the current velocity (step 2) or from the ideal-MHD velocity (step 3) that used all 30 and was replaced by a later start is not counted.
- If all 12 lowered values of K in the continuation fail, the solver returns the last failed attempt. It is counted if it used all 30; the others are not.
- If a lowered value of K succeeds but the way back up fails, the solver returns the last successful attempt. The failed attempts on the way up are not counted.

The counter also leaves out the ideal-MHD recoveries of steps 1 and 3, the solve at held pressure of step 5, which has the same limit, and the solves in the first ghost layer at fourth order (section 5).

A solve that fails for good is always counted in `flagged`. It is counted in `cap_hits` too only if the attempt it returns used all 30. The log does not hold the number of iterations of the other solves, so it cannot say how close to 30 a normal solve comes, and a limit below 30 was not tested.

Published solvers use tolerances of 1e-10 to 1e-14 with different error measures, and report 2 to 10 iterations for moderate fields and up to about 70 at high conductivity (section 12). Their iterations are not the same as ours, so the numbers do not carry over.

## 5. The implicit step at fourth order

Files: `resistive_implicit.cxx`; `AsterX/schedule.ccl`.

With `AsterX::use_ho_fv = yes` the code evolves cell averages but solves the stage on point values. The two are related by

    average = point value + (1/24) sum over directions (second difference of the point values)

The solve gives the change of the point value of E in each cell. The formula above turns these changes into the change of the cell averages. This works only if it undoes exactly what the earlier conversion from averages to point values did, and next to an outer boundary that conversion read the ghost cells. The ghost cell therefore needs the change that the same solve gives there:

- **Periodic faces and faces with a CarpetX boundary condition** get it from the synchronisation.
- **Faces where a scheduled routine fills the ghost cells** have no such source. There the code runs the same solve in the ghost cells too, in the same routine (`AsterX_Resistive_ImplicitStep_Solve`).

Up to v0.2.1 the change was extrapolated from the interior at the second kind of face. A part of an error in the last cell then stayed behind: about 0.15 of it next to one such face, and where two such faces meet about 0.3 of an error that is uniform along the edge and about 0.4 of one that varies along it. `IMEX42L` and `ARK436L2SA` multiply what stays behind by about sigma times the time step in the next step, so such runs stopped within a few steps when that product was large.

The conversion back reads only the neighbours across the faces of a cell, so the ghost cells at edges and corners need no solve. A ghost cell in which the solve fails follows the rule of step 5 in section 2. It is not counted in the log, and it does not stop a run with `resistive_imp_fallback = "abort"`.

The test for this is a charged vortex at rest, which is an exact solution, on 32 x 32 cells, with the exact values written into the ghost cells by a routine. The routine also writes the ghosts of the periodic z faces, and it has to: once one outer face has neither a symmetry nor a CarpetX boundary condition, a CarpetX sync leaves the ghosts of all outer faces invalid, the periodic ones included. A repeat in which the z ghosts of E kept their periodic values gave the same errors with the fixed code. The table gives the largest change of E in the corner cells, which should be zero up to the error of the scheme:

| Integrator | sigma times time step | v0.2.1 | v0.2.2 |
|---|---|---|---|
| `ARK436L2SA` | 94 | stopped in step 10 | not run |
| `ARK436L2SA` | 312 | stopped in step 7 | not run |
| `ARK436L2SA` | 3.1e3 | stopped in step 4 | 3.1e-8 after 16 steps |
| `ARK436L2SA` | 3.1e4 | not run | 3.1e-8 after 16 steps |
| `IMEX42L` | 94 | 3.2e-5 after 16 steps, and growing | not run |
| `IMEX42L` | 312 | stopped in step 12 | not run |
| `IMEX42L` | 3.1e3 | stopped in step 6 | 3.1e-8 after 16 steps |
| `IMEX42L` | 3.1e4 | not run | 3.1e-8 after 16 steps |
| `IMEX32L` | 3.1e3 | 7.4e-8 after 16 steps | 3.2e-8 after 16 steps |

Evolved charge gives the same picture for `ARK436L2SA` at 3.1e3. With zero-gradient faces the output of the two versions is the same bit for bit; the small mismatch that remains there is described in KNOWN-LIMITATIONS-resistive.md.

Evidence: runs of 16 steps on a Mac. Project test records (not public).

## 6. The end of a step, in order

File: `AsterX/schedule.ccl`, group `AsterX_Resistive_EndOfStepRepair`; `resistive_repair.cxx`. One routine does steps 1 to 4.

After the last stage every cell has been through the primitive recovery at fixed E. That recovery is a test only: it reports closed, adjusted (it met a floor) or failed, and it does not change the conserved state. The repair then acts once per step:

1. **Tau clamp** (section 7), on dense cells whose recovery failed or gave no more than the atmosphere density, or whose stage solve was flagged.
2. **Atmosphere reset** (section 8), on the cells that still fail or still give no more than the atmosphere density, and on cells below that density whose recovery did not close.
3. **Caps** (section 9), if they are on.
4. **Count of failures in a row** (section 10).

Steps 2 and 3 also run after a regrid and after restriction. There the caps act only on cells that the repair treats, that is, cells that it resets or recovers again. Excised cells take the black-hole interior state at every repair. E and B are never changed by the repair.

The repair changes the conserved mass, momentum and energy. It breaks exact conservation where it acts, and the log gives the amounts.

## 7. The tau clamp

File: `resistive_repair.cxx`, function `clamped_tau`. The clamp is new in 0.2.1 as an option and is always on from 0.2.2 on.

**Which cells.** A cell with D above the atmosphere cut, not excised, whose last recovery failed, or met the atmosphere floor, or whose implicit solve was flagged during the step. The recovery is run again from the saved state. If it does not fail, the cell is left alone.

**The test.** At given D, S, E and B a fluid state exists only if

    U_f > sqrt(D^2 + S_f^2)

with U_f = tau + D - (E^2 + B^2)/2 and S_f = S - E x B. In words: the energy left for the fluid must exceed what its mass and momentum need. In a cell where the field holds nearly all the energy, a small error in tau is enough to break this.

**What it does.** It keeps D, S, E and B and raises tau to

    tau_new = sqrt(D^2 + S_f^2) + delta + (E^2 + B^2)/2 - D

    delta = max( p_atm / (Gamma - 1),  1e-12 [ sqrt(D^2 + S_f^2) + (E^2 + B^2)/2 ] )

This is the smallest admissible energy plus a margin: the internal energy of the atmosphere pressure, or, if that is smaller than round-off would allow, 1e-12 of the energies whose difference counts. The recovery then runs once more. If it closes, or meets a floor and still gives a density above the atmosphere cut, the new tau is stored. If not, tau stays as it was and the cell takes the atmosphere reset. A cell that is admissible and still fails, or whose energy is not finite, also takes the reset.

**What it costs.** The added energy is heat that the equations do not give. The state of a clamped cell is not a result. The clamp is still the milder repair: the reset replaces mass, momentum and energy of a dense cell by those of the atmosphere, and in a strongly magnetized flow the same cell then fails again on the next step.

**How much it does.**

| Run | What the clamp did |
|---|---|
| Magnetically arrested torus, conductivity 1e4, caps 100 and 200, 1,000 M (run 154358) | It acted on 123 cells at step 1 and on up to 31 cells per step after that, about 25 on average over the first 769 M. After step 2 every printed cell lay next to the excised region, inside the horizon. Over steps 1 to 20,800, that is up to 650 M, it raised the stored energy tau by at most 85.2, which is 0.99% of the electromagnetic energy that passed through the horizon in that time (8,575, a surface integral over the horizon). 9 cells were reset at step 1 and none later |
| The same torus for 50 M with caps 100 and 1000, conductivity 1e6 | A median of 48 cells per step and 17.5 units of energy, against 23 cells and 5.2 units with caps 100 and 200 at 1e4. On one step (step 45) it clamped 14 cells beyond 2 M, the farthest at 29.7 M; otherwise all cells lay within 2 M. 9 cells were reset at step 1 and none later |
| Earlier torus at conductivity 1e6 without the clamp | One cell on the polar axis just outside the horizon failed on 8 steps in a row, and the run stopped after about 3,280 steps |

The numbers of cells and the energies in the torus rows are from the log. They are upper bounds, because the log of 0.2.2 and earlier, with which these runs were made, includes covered coarse cells (section 11).

**Why it acts next to an excised region, and what the code does against it.** Up to 0.2.3, and later with `AsterX::resistive_excised_drift_vw` = 0, an excised cell is at rest if `Con2PrimFactory::vwlim_BH` = 0. At high conductivity Ohm's law then takes its E to about zero while its B stays, and the evolved cell beside it sees a jump of E that no physics made. The flux across that jump drains the evolved cell until its recovery fails, and the clamp refills it, step after step. By default, since 0.3.0, an excised cell keeps its fixed density and pressure but takes the velocity

    v = E x B / B^2,   with |v| at most u_max / sqrt(1 + u_max^2)

in place of the one of `vwlim_BH`. The parameter `AsterX::resistive_excised_drift_vw` gives u_max; its default -1 stands for the value of `Con2PrimFactory::vw_lim`, at most 1e6. The field that enters Ohm's law, E + v x B, is then the part of E along B, with E and B as the grid observer sees them. So the closed-form solution relaxes only that part and leaves the part across B to Maxwell's equations. There are three exceptions. Where the limit acts, it also relaxes the excess of the part across B. Where B = 0 the velocity is zero and it relaxes all of E, as with the parameter at 0. And at fourth order with `IMEX42L` or `ARK436L2SA` the solve works on the point values of E: the small remainder of the cell average that these do not carry is relaxed in all directions, as in every other cell, because it would grow otherwise. How large that remainder is in excised cells was not measured. In a magnetized torus around a hole of spin 0.9375 at fourth order, the clamp then added 0.017 in 200 M in place of 150. The fields inside the excised region are not a result, and the clamp stays on for the cells that still need it. KNOWN-LIMITATIONS-resistive.md, section 5, has the measurements and what was not tested.

Evidence: log lines `RESISTIVE-TAU-CLAMP` and `RESISTIVE-TAU-CLAMP-CELL`; KNOWN-LIMITATIONS-resistive.md, section 5; project test records (not public).

## 8. The atmosphere reset

File: `resistive_repair.cxx`. A cell takes the reset if it lies below the atmosphere cut and its recovery did not close, if the recovery at the stored E fails, or if that recovery only returns the atmosphere. The new state is the atmosphere at that radius, at rest, with E and B kept:

    D = rho_atm,  tau = rho_atm eps_atm + (E^2 + B^2)/2,  S = E x B

If the caps are on and B^2 is above one of the ceilings for this atmosphere, the cell takes a capped state that moves with the drift velocity E x B / B^2 instead, limited to W v at most `Con2PrimFactory::vw_lim`. Each repair that resets a cell prints one `RESISTIVE-REPAIR` line with the number of evolved cells, the mass, energy and momentum it added to them (at fourth order, to their point values), and apart from these the number, mass and energy for covered coarse cells. What a cap adds to such a cell on top of the reset is in the `RESISTIVE-CAP` line.

## 9. Caps

File: `resistive_c2p.hxx`, functions `magnetization_cap` and `capped_reset_state`.

Two ceilings, both off by default:

| Parameter | Quantity | Value to use | What it does where the ceiling is exceeded |
|---|---|---|---|
| `AsterX::resistive_sigma_max` | b^2/rho | 100 | raises the density to b^2/100: adds mass |
| `AsterX::resistive_inv_beta_max` | b^2/(2p) | 1000 | raises the pressure to b^2/2000: adds pressure, that is, heat |

b^2 is the ideal-MHD expression. After the raise, the velocity along B is reduced so that the added mass does not add momentum along the field (the drift floor of Ressler et al. 2017), the speed is limited, and the conserved state is rebuilt from the new fluid state with E and B unchanged. The caps make one pass; README-resistive.md, section "Magnetization cap", gives the case in which a cell can end above them.

**When a run needs them.** In a region that is nearly empty and strongly magnetized, such as the funnel of an accreting black hole, a jet or a magnetosphere. There the energy of the fluid is a tiny difference between two large numbers, and the recovery fails.

- With both caps off, the torus of run 154358 stopped at 37.7 M (step 1,206) with `RESISTIVE-FAIL-STREAK`, in a cell on the axis at 1.94 M. Until then the tau clamp had acted on a median of at most 3,257 cells per step (section 11, "Totals on refined grids"), up to 476 M away, and 13 cells had been reset after step 1. The tau clamp does not replace the caps.
- With caps of 100 and 1000 it ran its planned 50 M, and the horizon rates stayed within 0.5% of those with 100 and 200. Longer runs with 1000 have not been made; the run to 1,000 M used 100 and 200.
- The density cap adds mass. In runs of 50 M, the pair 100 and 200 gave an accretion rate about 4% higher than ceilings of 1000 on b^2/rho or no caps.

**Why they are not on by default.** A run that does not need them would get mass and heat added without asking. In a standard magnetized blast wave the surrounding gas has b^2/rho = 100 from the start. With both caps built in, they acted on every step of that test, and the density changed by more than 1% in 10% of the cells, by a factor of 3.5 in the worst one.

**At fourth order.** With `AsterX::use_ho_fv = yes` a cell has two sets of conserved values, the average over the cell and the value at its centre. The recovery and the caps work with the value at the centre. `AsterX_Resistive_RepairApplyHO` then adds to the average the change d of the centre value plus a 24th of the sum of the three second differences of d (without that term in cells at low order), so the next step starts from averages that hold the capped state. This is the scheme's own conversion from point values to averages, applied to the change. We found no published rule for carrying a cap from point values to averages. In our tests the change of the averages agrees with this formula to 4e-16: on one level in the suite's test `C-repair`, and on two levels around an excised hole in every cell that is not covered by a finer level, counting the change in ghost cells beyond a level edge as the code fills it, by interpolation from the coarser level.

A run with both caps off prints `RESISTIVE-NOTE-CAPS-OFF` once at the start.

Evidence: log lines `RESISTIVE-CAP` and `RESISTIVE-FAIL-STREAK`; project test records (not public), jobs 156222, 156285 and 156432 and the blast-wave runs.

## 10. The stop after repeated failures

File: `resistive_repair.cxx`. Each cell has a counter, `resistive_fail_streak`. At the end of a step it goes up by one in a cell above the atmosphere cut in two cases:

- The recovery that the repair runs again still fails after the tau clamp.
- A stage left the cell with an electric field that is not the field of its velocity. Under `IMEX32L` this is a flag of the first stage, whose solve starts from the repaired state of the last step. A later stage that fails keeps the field of its base and does not count. Under `IMEX42L` and `ARK436L2SA` it is a flag of any stage in which the solve at held pressure (section 2) did not succeed.

A stage in which the solve at held pressure succeeded does not count. The repair still treats the cell.

In any other step the counter goes back to 0, and so it does in cells below the cut and in excised cells. On refined grids it stays at 0 in a coarse cell that a finer level covers, because the values there are replaced by averages from that level. The code asks CarpetX for the boxes of the finer level at every step, so nothing has to be updated after a regrid or a restart. When it reaches `AsterX::resistive_fail_streak_limit` (default 8), the run stops with `RESISTIVE-FAIL-STREAK`, the position of one such cell, and |E| and |B| there.

One failure is repaired and forgotten. A cell that counts on every step is kept going by the repair alone, and its state means nothing; in our torus runs the failing cells then spread. We found no paper with such a limit, and 8 is our choice.

To see a stop coming, read the `RESISTIVE-STREAK` lines: `max` is the longest streak, and the run stops when it reaches the limit. `r_max` and `r_min` give the range of radii of the cells that took the solve at held pressure, so they show whether these cells stay next to an excised region or also lie farther out.

## 11. Log lines

| Tag | When | What it says |
|---|---|---|
| `RESISTIVE-COUNTERS` | after each stage of the integrator, and once at the end of the step | `flagged`: solves that failed for good. `adjusted`: cells whose recovery met a floor, and cells below the atmosphere cut. `cap_hits`: interior cells whose returned attempt used all `resistive_imp_max_iter` iterations; section 4 says what it leaves out. It has nothing to do with the caps of section 9 |
| `RESISTIVE-HELD` | after a stage, only if `held` is not zero | `held`: flagged cells in which the solve at held pressure (section 2) succeeded at this stage, cells below the atmosphere cut included |
| `RESISTIVE-STREAK` | at the end of a step, only if `counted` or `held_cells` is not zero | `counted`: evolved cells whose counter of section 10 went up in this step. `max`: the largest counter among them, 0 if none. `held_cells`: evolved cells above the atmosphere cut in which the solve at held pressure succeeded at one stage or more. A cell counts once per step here; `RESISTIVE-HELD` counts it once per stage and also counts covered cells and cells below the cut. `r_max`, `r_min`: largest and smallest coordinate radius of the `held_cells`, -1 if none |
| `RESISTIVE-TAU-CLAMP` | every step | `n_clamp`, `dT`: evolved cells clamped and the change of tau (see below the table). `n_left`: failed dense cells left to the reset, without those whose energy is not finite. `cum_clamp`, `cum_dT`: totals since the start or restart. `r_max`, `r_min`: largest and smallest coordinate radius of the clamped evolved cells, -1 if none. `dT_clamp_cap`: change of tau by clamp and caps together, covered cells included. `n_clamp_covered`, `dT_covered`, `n_left_covered`, `cum_dT_covered`: the same for coarse cells that a finer level covers |
| `RESISTIVE-TAU-CLAMP-CELL` | steps that clamp an evolved cell | one of these cells: position, `D`, `q_before` (U_f minus sqrt(D^2 + S_f^2) before the clamp) and `dtau` |
| `RESISTIVE-REPAIR`, `RESISTIVE-REPAIR-REGRID`, `RESISTIVE-REPAIR-RESTRICT` | when a cell is reset at the end of a step, after a regrid, after restriction | `n_reset` and the changes `dD`, `dT` and `dS` of the stored D, tau and S in evolved cells; `n_reset_covered`, `dD_covered` and `dT_covered` for coarse cells that a finer level covers |
| `RESISTIVE-CAP`, `RESISTIVE-CAP-REGRID`, `RESISTIVE-CAP-RESTRICT` | with a cap on: every step; after a regrid or restriction only if a cell was capped | `n_cap`, `dD`, `dT`, `dS` for recovered cells. The same with `_reset` for cells that took the capped drift state in place of the atmosphere at rest; there the amounts are the difference between these two states |
| `RESISTIVE-NOTE-CAPS-OFF` | once at the start of a run | both caps are off |
| `RESISTIVE-EXCISED-DRIFT` | once at the start of a run or restart, with `AsterX::excise = yes` and a speed limit above 0 | the largest W v of the excised cells (section 7) |
| `RESISTIVE-FAIL-STREAK` | stops the run | section 10 |
| `RESISTIVE-RECOVERY-FAILED` | stops the run after a stage, a step, a regrid or restriction, only with `resistive_imp_fallback = "abort"` | number of cells that failed the solve or the recovery |
| `RESISTIVE-STAGEDIAG` | before each implicit solve, with `AsterX::debug_mode = yes` | distance of E from the ideal field, and the number of stage bases that fail the pre-check of section 2 |

**Totals on refined grids.** `RESISTIVE-REPAIR` and `RESISTIVE-TAU-CLAMP` count evolved cells and print coarse cells that are covered by a finer level apart, in the fields that end in `_covered`. `RESISTIVE-STREAK` counts evolved cells only. The totals in the `RESISTIVE-CAP`, `RESISTIVE-COUNTERS` and `RESISTIVE-HELD` lines, and `dT_clamp_cap`, include the covered cells, so with mesh refinement they over-count; `adjusted` also includes ghost cells. What such a total means depends on the sign of its terms:

- The numbers of cells are upper bounds, because no cell lowers them.
- `dD` and `dT` of the caps, and with them `dT_clamp_cap`, are not bounds, because a cell can contribute with either sign. The pressure cap, for example, lowers D: it slows the gas along B at fixed density.

CarpetX's own reductions, as in the norm files, leave covered cells out. A logged total that includes covered cells, divided by a total from a norm file, therefore mixes two kinds of sum. With `AsterX::use_ho_fv = yes` there is a second difference: the log adds up the changes of the point values, and the norm of a conserved variable adds up cell averages (section 9, "At fourth order").

The log does not show how much too large such a total is. The same holds for the clamp and repair totals of 0.2.2 and earlier, which included covered cells. In run 154358 (8 levels) the clamp acted on 31,919 steps, and on all of them the outermost and the innermost clamped cell were on the finest level, which is never covered. One clamped cell on a covered level is known, at step 1. The clamp totals of that run are therefore probably close to the true ones. This is not proven, because the log does not give the level of every clamped cell.

**What the logged amounts are.** `dD`, `dT` and `dS` are signed sums of (new minus old value) times the cell volume, for the stored (densitized) conserved quantities D, tau and S. They can cancel between cells. tau leaves out the rest mass, and it contains the kinetic energy of the gas. So `dT` is not the heat that a repair adds: a cap can raise the pressure of a cell while its tau falls, because the cap also slows the gas along B and limits its speed. In run 154358 the sum of `dT` over all capped cells was negative on every step.

**Excised cells are not in these sums.** At the end of every step the repair overwrites D, tau and S of each excised cell with the fixed state of the hole's interior and leaves the cell before any sum is taken. The mass, energy and momentum that this adds or removes is not logged.

## 12. What the literature supports

| Part | Support | Sources |
|---|---|---|
| Implicit treatment of the conduction current with an IMEX integrator | established | Palenzuela et al. 2009 (arXiv:0810.1838); Dionysopoulou et al. 2013 (arXiv:1208.3487); Ripperda et al. 2019 (arXiv:1907.07197); Mignone et al. 2019 (arXiv:1904.01530) |
| Stiffness continuation in this solve | none found | |
| Tolerance 1e-12 | between published values of 1e-10 and 1e-14 | Dionysopoulou et al. 2013; Mignone et al. 2019; Ripperda et al. 2019; Mignone et al. 2024 (arXiv:2407.08519) |
| Limit of 30 iterations | none found. Published counts: 2 to 5; below 10; up to about 70 at high conductivity; one cap of 100 | Mignone et al. 2019; Palenzuela et al. 2009; Dionysopoulou et al. 2013; Azizi et al. 2025 (arXiv:2510.18968); Ripperda et al. 2019 |
| Tau clamp | partial, from ideal MHD: changing only the energy at fixed D and S; limits on conserved variables before the recovery; the exact condition without fields | Kastaun et al. 2021 (arXiv:2005.01821); Etienne et al. 2012 (arXiv:1112.0568); Wu and Tang 2015 (arXiv:1504.07707) |
| Reset of failed cells to the atmosphere | established | Dionysopoulou et al. 2013; Ripperda et al. 2019 |
| Repair only at the end of the step | none found; published codes recover after every substep | Dionysopoulou et al. 2013; Radice et al. 2014 (arXiv:1312.5004) |
| b^2/rho at most 100 | established, also for a resistive run | Ripperda et al. 2020 (arXiv:2003.04330); Athena++ in Porth et al. 2019 (arXiv:1904.04923), Sec. IV.1.1 |
| b^2/(2p) at most 1000 | established for ideal codes; the one resistive run used 10 | Athena++ in Porth et al. 2019, Sec. IV.1.1, which states beta > 1e-3 (beta = 2p/b^2); H-AMR, iharm3D and KORAL in the same paper limit b^2/u, which we convert to 1125, 3750 and 1.5e5; Ripperda et al. 2020 |
| Carrying a cap from point values to cell averages (fourth order) | none found | |
| Stop after 8 failures in a row | none found | |

"None found" means that a search of the resistive relativistic MHD papers above and of the web did not find it. It does not prove that nobody has done it.
