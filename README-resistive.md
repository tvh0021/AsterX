# AsterX resistive mode

Author: Trung Ha (Rochester Institute of Technology), ORCID [0000-0001-6600-2517](https://orcid.org/0000-0001-6600-2517)

Resistive mode is an option of the AsterX GRMHD code, which runs on the CarpetX driver in the Einstein Toolkit family. In ideal MHD the electric field is not a variable: the code sets it from the fluid velocity and the magnetic field. Resistive mode evolves the electric field with the fluid and ties it to the fluid through Ohm's law at one constant conductivity, so magnetic field lines can slip through the fluid.

The mode is one setting, `AsterX::use_resistive`, inside the AsterX thorn. It is not a separate thorn. A resistive run also needs an implicit integrator, `ODESolvers::method` set to `IMEX32L`, `IMEX42L`, or (on `resistive/next`) `ARK436L2SA`, and a conductivity you choose on purpose. This README and the documentation are written for Einstein Toolkit users who want a finite conductivity in place of ideal MHD; the "AsterX for Einstein Toolkit users" page maps the names you know onto AsterX.

## Development branch `resistive/next` (ahead of 1.1.0)

This branch (`resistive/next`) carries unreleased post-1.1.0 work on top of `resistive/v1.1.0`. For the released 1.1.0 code and documentation, check out branch `resistive/v1` (tag `resistive/v1.1.0`). All new switches below are off by default, so default 1.1.0 parameter files keep their behaviour.

- **Fourth-order IMEX integrator:** `ODESolvers::method = "ARK436L2SA"` (Kennedy & Carpenter ARK4(3)6L[2]SA, requires the matching `CarpetX` `resistive/next` branch). Recommended for validated fourth-order unigrid runs; `IMEX32L` remains recommended for second-order runs, and `IMEX42L` stays available through 1.x.
- **Fourth-order resistive HOFV upgrades (opt-in):** `AsterX::metric_interp_order = 4`, `AsterX::hofv_source_quadrature = "pointwise"` (including the fourth-order correction of the charge-cleaning source), `AsterX::hofv_ghost_faceB_pv = yes`, `AsterX::hofv_ghost_conversion = "onesided"`, `AsterX::resistive_stage_diag`, and `ODESolvers::imex_stage_base_poststep = "light"` (fixed spacetimes only; evolving spacetimes use `"full"`).
- **Explicit stage-0 handling and atmosphere fail streaks:** `ARK436L2SA` shares the `IMEX42L` explicit-stage-0 admissibility check and frozen-velocity fallback (`ODESolvers_IMEXImplicitDiagonal(0) == 0`), and cells below the atmosphere density cut no longer increment `resistive_fail_streak` from an implicit stage flag.
- **Verification:** passes Mac CPU (`BI1`, `BI2`, 1.1.0 regression rows, fourth-order `divB` check, and 8-rank vs 1-rank ghost agreement to exact `0.0`) and NVIDIA GB200 GPU checks (fourth-order space-time `G4-*` suite through `N = 128` plus 1.1.0 GPU smoke). See [CHANGELOG-resistive.md](CHANGELOG-resistive.md) and [KNOWN-LIMITATIONS-resistive.md](KNOWN-LIMITATIONS-resistive.md) for details.

## Version 1.1.0 at a glance

| Item | Value |
|---|---|
| Version | 1.1.0, tag `resistive/v1.1.0` in AsterX, CarpetX and the SpacetimeX fork |
| AsterX commit | `fe9d7afc`, branch `resistive/v1` (development continues on `resistive/next`) |
| CarpetX commit | `9433113c`, branch `resistive/v1` (same code as 1.0.1) |
| SpacetimeX commit | `00ca4279`, branch `resistive/next` of the fork (Z4cow thorn for evolving-spacetime runs) |
| Driver | CarpetX, on AMReX |
| Time integrators | ODESolvers `IMEX32L` and `IMEX42L` |
| Licence | GNU LGPL v3 (the Z4cow thorn of SpacetimeX: GNU GPL v2) |
| Documentation | https://tvh0021.github.io/asterx-resistive-docs/ |

## What v1.1.0 contains

| Feature | Setting | Documentation page |
|---|---|---|
| Resistive mode switch | `AsterX::use_resistive` | Turn it on |
| Ohm's law, one constant conductivity | `AsterX::conductivity_sigma` | Ohm's law and the conductivity model |
| Implicit conduction term | `ODESolvers::method` (`IMEX32L`, `IMEX42L`) | Stiffness and the IMEX split |
| Charge density derived from the field (default) or evolved | `AsterX::resistive_charge_mode` | Charge mode |
| Initial electric field | `AsterX::initial_E_type` | Initial electric field |
| Primitive recovery at fixed electric field, failure handling, end-of-step repair | `AsterX::resistive_imp_fallback`, `AsterX::resistive_fail_streak_limit` | Atmosphere and end-of-step repair |
| Edge EMF by flux-CT at second order; upwind constrained transport with the fourth-order option | `AsterX::use_ho_fv`, `AsterX::use_uct` | Fourth-order option |
| Speed switch, off by default | `AsterX::resistive_use_speed_switch` | Conductivity and the time step |
| Projected output, off by default | `AsterX::resistive_output_projection` | Output and diagnostics |
| Magnetization cap in the end-of-step repair, off by default | `AsterX::resistive_sigma_max`, `AsterX::resistive_inv_beta_max` | Magnetization cap (below); parameter reference |
| Start-up and runtime refusals of unsupported settings | several | Turn it on; Known limits |
| Refined-mesh checks at start-up and during the run (no subcycling) | `CarpetX::do_reflux`, `AsterX::restrict_fluxes`, `CarpetX::restrict_during_sync` | CHANGELOG-resistive.md |
| Per-step damping-bound log line (evolved charge mode) | `RESISTIVE-GLM-BOUND` | CHANGELOG-resistive.md |
| Black-hole excision, off by default | `AsterX::excise`, `AsterX::use_mask`, `Con2PrimFactory::alp_thresh`, `rho_BH`, `eps_BH`, `vwlim_BH` | CHANGELOG-resistive.md |
| Second-order upwind constrained transport, off by default | `AsterX::resistive_upwind_ct_2nd` | CHANGELOG-resistive.md |
| Evolving spacetime with Z4cow (SpacetimeX fork) | `Z4cow::set_initial_lapse_to_W` | CHANGELOG-resistive.md |

## Status and evidence

| Check | Result | Evidence |
|---|---|---|
| Acceptance suite | All 40 tests pass at AsterX `fe9d7afc` and CarpetX `9433113c`: 33 kept from 1.0.1 and 7 new. 14 tests of the 1.0.1 suite were retired from the active table, with their files kept, and 2 became runs of a kept test. The one test that uses Z4cow ran at SpacetimeX `00ca4279` | Section "Acceptance suite" below |
| Suite platforms | CPU: a Linux cluster with 64-bit Arm processors, GCC 14.2.0 and MPICH 5.0.2. GPU: a Linux cluster with 64-bit Arm processors and NVIDIA GPUs of compute capability 10.0, GCC 15.3.0, CUDA 13.3 and Open MPI 5.0.11. Mac: Apple silicon, for the CPU evidence of the 4 bit-identity tests. Each cluster used its own option list, not the steps under "Build" | Project test records (not public) |
| New tests against 1.0.1 | Each of the 7 new tests fails on 1.0.1, as predicted when the test was written; one run was added later (section "Acceptance suite") | Project test records (not public) |
| Two further acceptance tests | Written separately from the implementation; their contents were not shown to its developers. Both passed on the code before the magnetization cap was added. One passed under the tolerance rule stated in its own README, not the rule its checker coded | Project test records (not public) |
| Magnetization cap off | Checked for 1.0.1: with the cap off, which is the default, the Balsara 1 output is byte-identical to that of the code without the cap, on one and on four ranks | Project test records (not public) |
| Build and first run | Checked for 1.0.1 on one Mac (Apple silicon, Homebrew GCC 15.3.0, Open MPI 5.0.9), without a GPU: on 15 and 16 December 2026 for the code before the cap, and on 17 December 2026 at `d3d27309`. The steps were not re-checked for 1.1.0 | "Get the code and build" and "Run a first problem" pages |
| Ideal runs unchanged | For 1.1.0, the ideal-mode output test compared 2333 files on the Mac CPU run, all byte-identical to the output of a build from before resistive mode existed. On the GPU build the same test compared 2310 files, with a largest difference of 2.2e-15 | "AsterX for Einstein Toolkit users" page; project test records (not public) |
| Balsara 1 at conductivity 1e6 | Measured for 1.0.1: differs from the ideal run by up to 0.055 in density and 0.026 in B_y. The cause, found after the 1.0.1 release tests, is how the resistive flux is built at cell faces. 1.1.0 does not change it | "Run a first problem" page, section "Compare with the ideal run" |
| One and four ranks | Checked for 1.0.1: the conductivity 1e6 run gave bit-identical output on one and four ranks | "Run a first problem" page |

## Acceptance suite

For 1.1.0 the acceptance suite has 40 active tests: 33 kept from the 1.0.1 suite and 7 new tests, one per claim of this release. 14 tests of the 1.0.1 suite were retired from the active table; their files are kept. 2 more, both start-up refusal tests, became runs of a kept test, which accounts for the 49 tests of 1.0.1. Each new test fails on 1.0.1, as predicted when the test was written. One run of the refined-mesh test is an exception: the recovery with `Cactus::recovery_mode = strict`, which is the run that separates 1.1.0 from 1.0.1 for the checkpoint-recovery fix, was added after a trial on both versions and runs on the Mac only. Thresholds were fixed before any run on the release candidate; the changes made after that are recorded in the project test records. All 40 tests pass. 36 tests pass on a CPU cluster build and, where the test needs one, a GPU cluster build. The other 4 tests have their CPU evidence from a Mac (Apple silicon) run, by the owner's decision: the CPU cluster used for this release is accepted in place of the earlier ones for the 36 tests only. The 4 are the comparisons of ideal-mode output and of the schedule tree with the code from before resistive mode existed, a CarpetX presync validity check on ideal and resistive schedules, and a frozen-evolution test of the implicit integrators. The ideal-mode output comparison also passes on the GPU build. Every resistive run must also finish with finite output and no failed primitive recovery, with four exceptions. Tests of refusals stop by design. The evolving-spacetime test allows a bounded count of flagged implicit stages in the cold atmosphere. The control arm of the Schwarzschild excision test runs without excision and allows flagged cells that the repair resolves. On the GPU build the pointwise recovery test at fixed electric field accepts 2 failed samples of 10,000 at each of the adiabatic indices 4/3 and 5/3, all at Lorentz factor above 5.

| Group | Tests | What passing means |
|---|---|---|
| Pointwise formulas | Ohm's-law current; electromagnetic stress-energy; the implicit stage; primitive recovery at fixed electric field; face fluxes; implicit and explicit source terms on curved metrics; the edge-field helpers of second-order upwind constrained transport (8 tests) | Agreement with an independent implementation, to between 1e-10 and 1e-14 relative depending on the test, on random states and random curved metrics; the upwind helpers pass 89 checks ported from their standalone unit tests |
| Recovery robustness | A census of 100,000 random admissible states with conductivity times time step from 1e-3 to 1e8 | No recovery failure in the census |
| Smooth problems with exact solutions | Uniform electric field decaying by Ohm's law; telegraph waves, travelling (1D and oblique 2D) and slowly diffusing; the circularly polarized Alfvén wave on a uniform grid and on two refinement levels; resistive damping of an Alfvén wave; the `IMEX42L` integrator on these problems; second-order upwind constrained transport on the oblique 2D telegraph mode | Agreement with the exact discrete solution to 1e-12, or a measured convergence order of at least 1.9 to 1.95 (lower bounds for a few stiff cases, and 0.8 with the `minmod` limiter); at least 3.9 in space for the fourth-order option where it applies |
| Shocks and strong fields | The Balsara 1 shock tube along x, y and z at conductivity 1e2 to 1e8; Balsara 1 with `IMEX42L` at conductivity 1e6 (50, 100 and 200 cells) and 2e6 (200 cells); a magnetic rotor and a cylindrical blast wave in 2D; a magnetized TOV star on a fixed metric with two refinement levels | The run finishes; at conductivity 1e8 the Balsara 1 error, measured against a fine ideal run, stays within 1.5 times the ideal code's own error at the same resolution; `IMEX42L` matches `IMEX32L` from the same build within fixed thresholds; div B at most 1e-12; the star's central-density drift within 1.5 times the ideal drift |
| Evolving spacetime | A magnetized TOV star with Z4cow and `IMEX42L` at conductivity 1e6 for 800 steps, to t = 200 M | Agreement with a stored `IMEX32L` reference within fixed thresholds; every `RESISTIVE-GLM-BOUND` maximum stays below 1.95 |
| Excision | Uniform electric field on a flat metric for 20 steps, with every cell excised by a uniform lapse below `Con2PrimFactory::alp_thresh`, with parameter refusals; a two-level Schwarzschild box for 10 steps with lapse-threshold and mask excision and second-order upwind constrained transport | The electric field in excised cells follows the exact decay; excised cells hold the black-hole interior state; `RESISTIVE-REFUSE-EXCISE-PARAMS` stops the refused settings; div B at most 1e-12 relative. Long-time excision on Kerr-Schild data is not covered |
| Charge | Charge carried by the flow in 1D, obliquely, on a curved metric and across a refinement boundary | Charge conserved to round-off and charge errors converge |
| Speed switch | One test of the optional speed switch | The test's own fixed criterion |
| Refined mesh, repair, restart and run safety | Refined-mesh refusals and the `CarpetX::restrict_during_sync = no` warning; checkpoint recovery of a refined run with `CarpetX::restrict_during_sync = no` and `yes`; checkpoint and restart, bit-identical at constant conductivity and correct across a conductivity change; end-of-step entropy reset and repair totals; detection of non-finite values | `RESISTIVE-REFUSE-AMR-REFLUX`, `RESISTIVE-REFUSE-AMR-NO-RESTRICT-FLUXES` and `RESISTIVE-WARN-AMR-NO-RESTRICT-SYNC` appear as expected; a recovered run equals the uninterrupted run byte for byte; bit-identity or agreement to the stated tolerance |
| Ideal mode unchanged, and driver checks | Ideal-mode output and schedule tree compared with a build from before resistive mode; a CarpetX presync validity check on ideal and resistive schedules; a frozen-evolution test of the implicit integrators (4 tests) | Byte-identical ideal output on the Mac CPU run; on the GPU build, ideal output within 1e-12 of a build from before resistive mode; no presync validity error; state unchanged from iteration 0 to the last with `freeze_evolution = yes` |
| Refusals | Unsupported combinations (equation of state, integrator, subcycling with refinement, fourth order without upwind constrained transport, upwind constrained transport at second order through `AsterX::use_uct`, and others); the refusals of second-order upwind constrained transport (`RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON`, `RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS`) | The run stops at start-up or at runtime with the named `RESISTIVE-REFUSE-` tag |

Two tests of the 1.0.1 suite, shown below from the run in which the 1.0.1 suite passed. The Balsara 1 figure adds one run from outside the suite:

![Balsara 1 shock tube at t = 0.4: B^y and density for conductivity 0 and for 1e2 to 1e8 at 400 cells, with an ideal run at 1600 cells as reference](Docs/figures/resistive-balsara1.png)

*Balsara 1 shock tube.* B^y (left) and density (right) at t = 0.4 on 400 cells, for conductivity 0 and for 1e2 to 1e8. The dashed line is an ideal-MHD run on 1600 cells. At conductivity 0 no current flows, so the field does not act on the fluid. The B^y jump splits into two fronts that move at the speed of light and stand at x = ±0.4, and the density shows a shock tube without magnetic pressure. Between each light front and the nearest fluid wave the density is off its initial value by up to 0.025. At conductivity 1e2 resistivity broadens the waves; from 1e4 up the curves follow the ideal run, including the density wiggles between the contact and the slow shock. The conductivity-0 run was added for this figure: it uses the suite's Balsara 1 setup and the 1.0.1 code, but it is not an acceptance test, and nothing checks it.

![Self-similar current sheet: B^y from the code against the erf solution of the diffusion limit at four times, conductivity 100, 400 cells](Docs/figures/resistive-current-sheet.png)

*Self-similar current sheet.* B^y at conductivity 100 on 400 cells, at t = 1, 3.25, 5.5 and 10. Circles are the code (every 6th cell); lines are the erf solution of the diffusion limit (Bucciantini and Del Zanna 2013, on the "References" page). The 1.0.1 suite gated this test on self-convergence, with a measured order of at least 1.9 on 400, 800 and 1600 cells; the comparison with erf was recorded only. The 1.1.0 suite does not run this test.

The suite's scripts and run records are not part of this release.

## Get the code

| Repository | Address | Branch | Commit |
|---|---|---|---|
| AsterX | `https://github.com/tvh0021/AsterX` | `resistive/v1` (tag `resistive/v1.1.0`) | `fe9d7afca953131a88450f780be09e0b581dfe8e` |
| CarpetX | `https://github.com/tvh0021/CarpetX` | `resistive/v1` (tag `resistive/v1.1.0`) | `9433113c75a2c6ccda49de6788315ded85f49cb0` |
| SpacetimeX | `https://github.com/tvh0021/SpacetimeX` | `resistive/next` (tag `resistive/v1.1.0`) | `00ca4279bee3a15b7e9a0865f3185ca2c79c87b6` |

In your Cactus tree, fetch the branch into each checkout and check out the pinned commit:

```bash
cd "$CACTUS/repos/AsterX"
git remote add resistive https://github.com/tvh0021/AsterX
git fetch resistive resistive/v1
git checkout --detach fe9d7afca953131a88450f780be09e0b581dfe8e

cd "$CACTUS/repos/CarpetX"
git remote add resistive https://github.com/tvh0021/CarpetX
git fetch resistive resistive/v1
git checkout --detach 9433113c75a2c6ccda49de6788315ded85f49cb0

cd "$CACTUS/repos/SpacetimeX"
git remote add resistive https://github.com/tvh0021/SpacetimeX
git fetch resistive resistive/next
git checkout --detach 00ca4279bee3a15b7e9a0865f3185ca2c79c87b6
```

The AsterX commit above is the tested code; its copy of this file still describes 1.0.1. The 1.1.0 release notes (this file, the changelog and the known-limits file) are at the tag `resistive/v1.1.0`, which differs from that commit only in these three files. The CarpetX tag differs from the CarpetX commit above only in its `README-resistive.md`.

A thornlist given to GetComponents downloads the upstream AsterX, CarpetX and SpacetimeX, which do not hold resistive mode or this port of Z4cow. You can still use GetComponents to make the tree, but the checkout above is what puts the pinned code in place.

## Build

The mode is part of one Cactus executable built from the checkouts above, with the usual `gmake` call, a thornlist and an option list. Three things differ from a stock build:

- Add `-I<Cactus>/arrangements/CarpetX/CarpetX/src` to `CXXFLAGS` in the option list. Without it the compile stops with `schedule.hxx: No such file or directory`.
- Name an AMReX install built with the same compiler in `AMREX_DIR`. Without one, `AMREX_DIR = BUILD` makes the thorn `ExternalLibraries/AMReX` build the AMReX release it carries; that route was not checked.
- Point the Open MPI compiler wrappers at the compilers of your option list, and set `CC`, `CXX` and `FC` to the wrappers, as in the lines below. Without this, the CMake step of the ADIOS2 library that Cactus builds calls the Homebrew `mpicc` with its default compiler, Apple clang, which has no `-fopenmp`, and the build stops.

```bash
cd "$CACTUS"
export OMPI_CC=/opt/homebrew/bin/gcc-15 OMPI_CXX=/opt/homebrew/bin/g++-15 OMPI_FC=/opt/homebrew/bin/gfortran-15
export CC="$(command -v mpicc)" CXX="$(command -v mpicxx)" FC="$(command -v mpifort)"
export F90="$FC"
gmake <config> THORNLIST=<your thornlist> options=<your option list> PROMPT=no -j8
```

- Checked for 1.0.1: macOS on Apple silicon, Homebrew GCC 15.3.0, Open MPI 5.0.9, GNU Make 4.4.1. The build took about 10 to 12 minutes on 8 jobs. The steps were not re-checked for 1.1.0.
- Not checked with these steps: Linux, clusters, clang, other GCC and Open MPI versions, ccache, a shorter thornlist. The acceptance suite's cluster builds used their own option lists ("Suite platforms" above).
- Cactus reads the option list when it creates a configuration. After a failed build, remove `configs/<config>` before you build again.
- The thornlist, the option list and the environment of the check are on the "Get the code and build" page.

## Enable and run

Set these three parameters in your parameter file, replacing any `ODESolvers::method` line it already has:

```
AsterX::use_resistive = yes
ODESolvers::method = "IMEX32L"
AsterX::conductivity_sigma = 1e6
```

- `AsterX::use_resistive`: default `no`. With `no`, nothing resistive is stored, scheduled or checked.
- `ODESolvers::method`: must be `IMEX32L`, `IMEX42L`, or (on `resistive/next`) `ARK436L2SA`. The default RK2 is refused.
- `AsterX::conductivity_sigma`: zero or positive, default 0.0. Leave the line out and the run uses zero conductivity without a message, which is a different physical problem. The value 1e6 is the one the first-run check used; choose yours for your problem.

```bash
export OMP_NUM_THREADS=1
mpirun -np 1 --bind-to none "$CACTUS/exe/cactus_<config>" my-resistive.par > run.out 2> run.err
echo "exit status: $?"
```

- The first-run check used one OpenMP thread per rank. If `OMP_NUM_THREADS` is not set, OpenMP usually starts one thread per core in every rank, so several ranks on one machine compete for the same cores.
- A run that passes the start-up checks prints `INFO (AsterX): RESISTIVE-CFL` and `INFO (ODESolvers): ODE integrator is IMEX32L` near its start.
- A refused setting stops the run with exit status 1 and a `RESISTIVE-REFUSE-` tag that names the setting.
- The electric field is not in the default output. To write it, add `AsterX::Evec` to `CarpetX::out_tsv_vars`.
- The "Convert an ideal parfile" and "Run a first problem" pages run the Balsara 1 shock tube both ways and show what to expect.
- `AsterX/par/Balsara1_shocktube_xdir_resistive.par` is the resistive file of the "Run a first problem" page: the test file `AsterX/test/Balsara1_shocktube_xdir_ppm.par` with the two `AsterX` lines above added and its `ODESolvers::method` line changed from `RK4` to `IMEX32L`.

## Known limits in brief

Read KNOWN-LIMITATIONS-resistive.md before you rely on a result. It gives evidence for each item.

- One constant conductivity for the whole grid and the whole run.
- Only the `IdealGas` equation of state and the `IMEX32L`, `IMEX42L` and (on `resistive/next`) `ARK436L2SA` integrators. Other settings are refused at start-up.
- Refined runs without subcycling must set `CarpetX::do_reflux = no` and `AsterX::restrict_fluxes = yes` (refused otherwise); `CarpetX::restrict_during_sync = no` prints a warning. Subcycling with more than one refinement level is refused.
- The suite's two excision tests are short: 20 steps with a uniform electric field on a flat metric, and 10 steps on a two-level Schwarzschild box. Long-time behaviour of resistive runs with excision on Kerr-Schild data is not covered by the suite, and no test measures the electric field in excised cells when `Con2PrimFactory::vwlim_BH` is positive on a curved metric.
- At conductivity 1e6 the Balsara 1 shock tube does not reproduce the ideal result, because of how the resistive flux is built at cell faces. Both runs approach the same solution as cells are added.
- With 400 cells the published resistive Balsara 1 file stops at iteration 527 on a non-finite flux value, while the suite's Balsara 1 setup in the figure above runs to t = 0.4 at 400 cells. A diagnosis after the 1.0.1 release tests traced it to a disturbance at the outer x boundary that grows only with resistivity on, through the linearly extrapolated corner ghost cells the file uses in x and y. Setting the y and z boundaries to `"neumann"` avoided it. 1.1.0 has no code fix.
- With `IMEX42L`, in cold-atmosphere cells where a stage has no admissible solution, 1.1.0 takes the closed-form electric field at the velocity the solve starts from and counts the cell as flagged in `RESISTIVE-COUNTERS`.
- In a magnetized torus around a spinning black hole at conductivity 1e6, run with the magnetization cap on, one cell on the polar axis failed the resistive recovery on 8 consecutive steps after about 3280 steps, and the default action stopped the run.
- Fourth-order `use_ho_fv = yes` with excision was not run.
- The documentation runs did not cover mesh refinement, restarts, the fourth-order option or `IMEX42L`.
- The acceptance suite runs with the magnetization cap off.
- Not in 1.1.0: multi-GPU runs, and work to show fourth-order convergence of the fourth-order option in space and time together. The acceptance suite measured an order of at least 3.9 in space alone, on smooth one- and two-dimensional test problems.

## Magnetization cap

Two optional ceilings act in the resistive end-of-step repair. `AsterX::resistive_sigma_max` bounds the magnetization b²/ρ: where it is exceeded, the density is raised to b²/`resistive_sigma_max`. `AsterX::resistive_inv_beta_max` bounds b²/(2p): where it is exceeded, the pressure is raised to b²/(2 `resistive_inv_beta_max`). In a cell the recovery solved, the cap makes one pass, like the ceilings in Con2PrimFactory: it raises the density or pressure from the entering b², updates the velocity along B, which leaves b² unchanged up to round-off, and then limits W v to `Con2PrimFactory::vw_lim`. If that last limit acts on a velocity with a component across B, b² grows (b² = B²(1 − v⊥²), and the limit shrinks v⊥) and the ratios can end well above the ceilings: a constructed cell entering at W = 16 with `vw_lim = 8` ends about four times above both. In a cell the repair resets, the drift speed is limited first, so the ceilings hold there. Both default to 1e100, which keeps the cap off. With the cap on, each repair reports the number of capped cells and the conserved mass, energy and momentum it added in a `RESISTIVE-CAP` line. Turning the cap on together with the fourth-order option (`AsterX::use_ho_fv`) is refused at start-up with the tag `RESISTIVE-REFUSE-CAP-HOFV`. The black-hole torus runs used `resistive_sigma_max = 100` and `resistive_inv_beta_max = 10`.

## Documentation

- Start: "AsterX for Einstein Toolkit users", "Get the code and build", "Turn it on", "Convert an ideal parfile", "Run a first problem".
- Method: "How it is built" and the methods pages.
- Reference: parameters, variables, schedule, functions, files, messages, notation.
- Project: "Known limits", "Versions", "References".
- Site: https://tvh0021.github.io/asterx-resistive-docs/

## Licence

AsterX, CarpetX and the SpacetimeX fork are licensed under the GNU Lesser General Public License, version 3, except where a thorn's README says otherwise. The README of the Z4cow thorn in SpacetimeX lists the GNU General Public License, version 2. Each repository carries the licence text in `LICENSE.md` at its root.

## How to cite

- Resistive mode: T. Ha, "AsterX resistive mode", version 1.1.0 (2026), https://github.com/tvh0021/AsterX, tag `resistive/v1.1.0`. Cite it together with the AsterX paper below.
- AsterX: J. V. Kalinani, L. Ji, L. Ennoggi, F. G. Lopez Armengol, L. Timotheo Sanches, B.-J. Tsao, S. R. Brandt, M. Campanelli, R. Ciolfi, B. Giacomazzo, R. Haas, E. Schnetter, Y. Zlochower, "AsterX: a new open-source GPU-accelerated GRMHD code for dynamical spacetimes", Classical and Quantum Gravity 42, 025016 (2025), doi:10.1088/1361-6382/ad9c11, arXiv:2406.11669.

Other papers cited in the documentation include Ji et al. 2025 (subcycling in CarpetX), Shankar et al. 2023 (GRaM-X) and Cheong et al. 2022 (constrained transport). The full list is on the "References" page.

## AI assistance

The resistive mode was developed with AI assistants: Claude (Anthropic), GPT (OpenAI) and Gemini (Google). Under the author's direction, they wrote code, tests and documentation and reviewed one another's work. The author directed the work and made the release decisions.

## Acknowledgements

We thank the AsterX and CarpetX developers. The methods follow the resistive MHD literature listed on the "References" page of the documentation.
