# AsterX resistive mode

Author: Trung Ha (Rochester Institute of Technology), ORCID [0000-0001-6600-2517](https://orcid.org/0000-0001-6600-2517)

Resistive mode is an option of the AsterX GRMHD code, which runs on the CarpetX driver in the Einstein Toolkit family. In ideal MHD the electric field is not a variable: the code sets it from the fluid velocity and the magnetic field. Resistive mode evolves the electric field with the fluid and ties it to the fluid through Ohm's law at one constant conductivity, so magnetic field lines can slip through the fluid.

The mode is one setting, `AsterX::use_resistive`, inside the AsterX thorn. It is not a separate thorn. A resistive run also needs an implicit integrator, `ODESolvers::method` set to `IMEX32L` or `IMEX42L`, and a conductivity you choose on purpose. This README and the documentation are written for Einstein Toolkit users who want a finite conductivity in place of ideal MHD; the "AsterX for Einstein Toolkit users" page maps the names you know onto AsterX.

## Version 1.0.1 at a glance

| Item | Value |
|---|---|
| Version | 1.0.1, tag `resistive/v1.0.1` in both repositories |
| AsterX commit | `d3d27309`, branch `resistive/v1` |
| CarpetX commit | `80388943`, branch `resistive/v1` |
| Driver | CarpetX, on AMReX |
| Time integrators | ODESolvers `IMEX32L` and `IMEX42L` (`IMEX42L` is accepted but was not run in the documentation checks, and it can stop at high conductivity: see KNOWN-LIMITATIONS-resistive.md) |
| Licence | GNU LGPL v3 |
| Documentation | https://tvh0021.github.io/asterx-resistive-docs/ |

## What v1.0.1 contains

| Feature | Setting | Documentation page |
|---|---|---|
| Resistive mode switch | `AsterX::use_resistive` | Turn it on |
| Ohm's law, one constant conductivity | `AsterX::conductivity_sigma` | Ohm's law and the conductivity model |
| Implicit conduction term | `ODESolvers::method` (`IMEX32L`, `IMEX42L`) | Stiffness and the IMEX split |
| Charge density derived from the field (default) or evolved | `AsterX::resistive_charge_mode` | Charge mode |
| Initial electric field | `AsterX::initial_E_type` | Initial electric field |
| Primitive recovery at fixed electric field, failure handling, end-of-step repair | `AsterX::resistive_imp_fallback`, `AsterX::resistive_fail_streak_limit` | Atmosphere and end-of-step repair |
| Edge EMF by flux-CT at second order; upwind constrained transport with the fourth-order option | `AsterX::use_ho_fv`, `AsterX::use_uct` | Fourth-order option |
| Upwind constrained transport on every edge at second order, off by default | `AsterX::resistive_upwind_ct_2nd` | `param.ccl` only (not yet in the documentation) |
| Speed switch, off by default | `AsterX::resistive_use_speed_switch` | Conductivity and the time step |
| Projected output, off by default | `AsterX::resistive_output_projection` | Output and diagnostics |
| Magnetization cap in the end-of-step repair, off by default | `AsterX::resistive_sigma_max`, `AsterX::resistive_inv_beta_max` | Magnetization cap (below); parameter reference |
| Start-up refusals of unsupported settings | several | Turn it on; Known limits |

## Status and evidence

| Check | Result | Evidence |
|---|---|---|
| Acceptance suite | All 49 tests passed, 85 checks in all across the CPU and GPU builds, at AsterX `d3d27309` with CarpetX `80388943` | Section "Acceptance suite" below |
| Suite platforms | CPU: two Linux clusters with 64-bit Arm processors, one with GCC 12.2.0 and Open MPI 4.0.6 built by Cactus, the other with GCC 14.2.0 and MPICH 5.0.2, both from the same thornlist. GPU: a Linux cluster with NVIDIA GPUs of compute capability 10.0, GCC 15.3.0, CUDA 13.3 and Open MPI 5.0.11. Each cluster used its own option list, not the steps under "Build" | Project test records (not public) |
| Two further acceptance tests | Written separately from the implementation; their contents were not shown to its developers. Both passed on the code before the magnetization cap was added. One passed under the tolerance rule stated in its own README, not the rule its checker coded. | Project test records (not public) |
| Magnetization cap off | With the cap off, which is the default, the Balsara 1 output is byte-identical to that of the code without the cap, on one and on four ranks | Project test records (not public) |
| Build and first run | Checked on one Mac (Apple silicon, Homebrew GCC 15.3.0, Open MPI 5.0.9), without a GPU: on 15 and 16 December 2026 for the code before the cap, and on 17 December 2026 at `d3d27309` | "Get the code and build" and "Run a first problem" pages |
| Ideal runs unchanged | The ideal Balsara 1 run is bit-identical to the same run with an executable built before resistive mode existed | "AsterX for Einstein Toolkit users" page |
| Balsara 1 at conductivity 1e6 | Differs from the ideal run by up to 0.055 in density and 0.026 in B_y. The cause, found after the release tests, is how the resistive flux is built at cell faces; v1.0.1 does not change it. | "Run a first problem" page, section "Compare with the ideal run" |
| One and four ranks | The conductivity 1e6 run gave bit-identical output on one and four ranks | "Run a first problem" page |

## Acceptance suite

The tests and their pass thresholds were written down before the resistive code was written, and changed afterwards only by recorded decision. A test passes only if its checker exits with success on both a CPU and a GPU build of the same commit, except for the few tests that need only one kind of machine. Each test's CPU runs came from one of the two CPU clusters named under "Suite platforms" above. Every resistive run must also finish with no failed primitive recovery and finite output.

| Group | Tests | What passing means |
|---|---|---|
| Pointwise formulas | Ohm's-law current; electromagnetic stress-energy; the implicit stage; primitive recovery at fixed electric field; face fluxes; implicit and explicit source terms on curved metrics (7 tests) | Agreement with an independent implementation, to between 1e-10 and 1e-14 relative depending on the test, on random states and random curved metrics |
| Recovery robustness | A census of 100,000 random admissible states with conductivity times time step from 1e-3 to 1e8; a count of the states that the ideal-MHD first guess alone does not recover | No recovery failure in the census; the count is recorded |
| Smooth problems with exact or self-similar solutions | Uniform electric field decaying by Ohm's law; telegraph waves, travelling (1D and oblique 2D) and slowly diffusing; the self-similar current sheet; the circularly polarized Alfvén wave on a uniform grid, on two refinement levels and with a constant lapse and shift; resistive damping of an Alfvén wave; a stationary charged vortex; the `IMEX42L` integrator | Agreement with the exact discrete solution to 1e-12, or a measured convergence order of at least 1.9 to 1.95 (lower bounds for a few stiff cases); at least 3.9 in space for the fourth-order option where it applies |
| Shocks and strong fields | The Balsara 1 shock tube along x, y and z at conductivity 1e2 to 1e8; a magnetic rotor and a cylindrical blast wave in 2D; a magnetized TOV star on a fixed metric with two refinement levels | The run finishes; at conductivity 1e8 the Balsara 1 error, measured against a fine ideal run, stays within 1.5 times the ideal code's own error at the same resolution; div B at most 1e-12; the star's central-density drift within 1.5 times the ideal drift |
| Charge | Charge carried by the flow in 1D, obliquely, on a curved metric and across a refinement boundary; a charge-budget check on the Balsara 5 shock tube; a charge-bookkeeping test over a range of stiffness | Charge conserved to round-off and charge errors converge; the Balsara 5 budget is recorded but not gated at conductivity 1e6 and above (see KNOWN-LIMITATIONS-resistive.md) |
| Speed switch and fourth-order option | Two tests of the optional speed switch; four tests of the fourth-order option (a jump detector for the electric field, bit-identity at zero conductivity, residual of the rebuilt state, recoverability after the implicit stage) | Each test's own frozen criterion |
| Repair, restart and run safety | End-of-step entropy reset and repair totals; checkpoint and restart, bit-identical at constant conductivity and correct across a conductivity change; detection of non-finite values | Bit-identity or agreement to the stated tolerance |
| Ideal mode unchanged | Ideal-mode output, schedule tree and object code compared with a build from before resistive mode; a CarpetX consistency check; a frozen-evolution test of the implicit integrators | Bit-identical ideal output; differences in schedule and object code only where the test allows them |
| Refusals | Unsupported combinations (equation of state, integrator, subcycling with refinement, fourth order without upwind constrained transport, and others) | The run stops at start-up with the named `RESISTIVE-REFUSE-` tag |

Two of the tests, shown below from the run in which the suite passed. The Balsara 1 figure adds one run from outside the suite:

![Balsara 1 shock tube at t = 0.4: B^y and density for conductivity 0 and for 1e2 to 1e8 at 400 cells, with an ideal run at 1600 cells as reference](Docs/figures/resistive-balsara1.png)

*Balsara 1 shock tube.* B^y (left) and density (right) at t = 0.4 on 400 cells, for conductivity 0 and for 1e2 to 1e8. The dashed line is an ideal-MHD run on 1600 cells. At conductivity 0 no current flows, so the field does not act on the fluid. The B^y jump splits into two fronts that move at the speed of light and stand at x = ±0.4, and the density shows a shock tube without magnetic pressure. Between each light front and the nearest fluid wave the density is off its initial value by up to 0.025. At conductivity 1e2 resistivity broadens the waves; from 1e4 up the curves follow the ideal run, including the density wiggles between the contact and the slow shock. The conductivity-0 run was added for this figure: it uses the suite's Balsara 1 setup and the release code, but it is not an acceptance test, and nothing checks it.

![Self-similar current sheet: B^y from the code against the erf solution of the diffusion limit at four times, conductivity 100, 400 cells](Docs/figures/resistive-current-sheet.png)

*Self-similar current sheet.* B^y at conductivity 100 on 400 cells, at t = 1, 3.25, 5.5 and 10. Circles are the code (every 6th cell); lines are the erf solution of the diffusion limit (Bucciantini and Del Zanna 2013, on the "References" page). The suite gates this test on self-convergence, with a measured order of at least 1.9 on 400, 800 and 1600 cells; the comparison with erf is recorded only.

The suite's scripts and run records are not part of this release.

## Get the code

| Repository | Address | Branch | Commit |
|---|---|---|---|
| AsterX | `https://github.com/tvh0021/AsterX` | `resistive/v1` | `d3d273095c948b18ed62f3179d96616b443b04ed` |
| CarpetX | `https://github.com/tvh0021/CarpetX` | `resistive/v1` | `8038894375449618dec2cf4930cee2a91d91c20a` |

In your Cactus tree, fetch the branch into each checkout and check out the pinned commit:

```bash
cd "$CACTUS/repos/AsterX"
git remote add resistive https://github.com/tvh0021/AsterX
git fetch resistive resistive/v1
git checkout --detach d3d273095c948b18ed62f3179d96616b443b04ed

cd "$CACTUS/repos/CarpetX"
git remote add resistive https://github.com/tvh0021/CarpetX
git fetch resistive resistive/v1
git checkout --detach 8038894375449618dec2cf4930cee2a91d91c20a
```

A thornlist given to GetComponents downloads the upstream AsterX and CarpetX, which do not hold resistive mode. You can still use GetComponents to make the tree, but the checkout above is what puts the pinned code in place.

## Build

The mode is part of one Cactus executable built from both checkouts, with the usual `gmake` call, a thornlist and an option list. Three things differ from a stock build:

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

- Checked: macOS on Apple silicon, Homebrew GCC 15.3.0, Open MPI 5.0.9, GNU Make 4.4.1. The build took about 10 to 12 minutes on 8 jobs.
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
- `ODESolvers::method`: must be `IMEX32L` or `IMEX42L`. The default RK2 is refused.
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
- `AsterX/par/Balsara1_shocktube_xdir_resistive.par` is the resistive file of the "Run a first problem" page: the test file `AsterX/test/Balsara1_shocktube_xdir_ppm.par` with the two `AsterX` lines above added and its `ODESolvers::method` line changed from `RK4` to `IMEX32L`. The file is on the branch `resistive/v1` and at the tag, one commit above the pinned commit, which does not have it; at the pinned commit, make it from the test file in the same way.

## Known limits in brief

Read KNOWN-LIMITATIONS-resistive.md before you rely on a result. It gives evidence for each item.

- One constant conductivity for the whole grid and the whole run.
- Only the `IdealGas` equation of state and the `IMEX32L` and `IMEX42L` integrators. Other settings are refused at start-up.
- Subcycling with more than one refinement level is refused.
- At conductivity 1e6 the Balsara 1 shock tube does not reproduce the ideal result, because of how the resistive flux is built at cell faces. This was found after the release tests and v1.0.1 does not change it. Both runs approach the same solution as cells are added.
- With 400 cells the published resistive Balsara 1 file (the documentation's first-run file) stops at iteration 527 on a non-finite flux value, while the suite's Balsara 1 setup in the figure above runs to t = 0.4 at 400 cells. An 800-cell resistive baseline run completed on a development build on a second machine. This was found after the release tests. The later diagnosis on the second machine traced it to a disturbance at the outer x boundary that grows only with resistivity on, through the linearly extrapolated corner ghost cells the file uses in x and y. In that diagnosis, setting the y and z boundaries to "neumann" avoided it; v1.0.1 has no code fix.
- With `IMEX42L` in place of `IMEX32L`, the published resistive Balsara 1 file (50 cells, conductivity 1e6) stops at iteration 4 on a non-finite flux value, while with `IMEX32L` it runs to the end. On a second machine a magnetized star at conductivity 1e6 also stopped with `IMEX42L`. The acceptance suite runs `IMEX42L` only on smooth problems, at conductivities up to 5.6e6. This was found after the release tests; use `IMEX32L` at high conductivity.
- In a magnetized torus around a spinning black hole at conductivity 1e6, run with the magnetization cap on, one cell on the polar axis failed the resistive recovery on 8 consecutive steps after about 3280 steps, and the default action stopped the run.
- The documentation runs did not cover mesh refinement, restarts, the fourth-order option or `IMEX42L`.
- The magnetization cap was used only in the black-hole torus runs; the acceptance suite runs with it off.
- Not in v1.0.1: multi-GPU runs, and work to show fourth-order convergence of the fourth-order option in space and time together. The acceptance suite measured an order of at least 3.9 in space alone, on smooth one- and two-dimensional test problems.

## Magnetization cap

Two optional ceilings act in the resistive end-of-step repair. `AsterX::resistive_sigma_max` bounds the magnetization b²/ρ: where it is exceeded, the density is raised to b²/`resistive_sigma_max`. `AsterX::resistive_inv_beta_max` bounds b²/(2p): where it is exceeded, the pressure is raised to b²/(2 `resistive_inv_beta_max`). In a cell the recovery solved, the cap makes one pass, like the ceilings in Con2PrimFactory: it raises the density or pressure from the entering b², updates the velocity along B, which leaves b² unchanged up to round-off, and then limits W v to `Con2PrimFactory::vw_lim`. If that last limit acts on a velocity with a component across B, b² grows (b² = B²(1 − v⊥²), and the limit shrinks v⊥) and the ratios can end well above the ceilings: a constructed cell entering at W = 16 with `vw_lim = 8` ends about four times above both. In a cell the repair resets, the drift speed is limited first, so the ceilings hold there. Both default to 1e100, which keeps the cap off. With the cap on, each repair reports the number of capped cells and the conserved mass, energy and momentum it added in a `RESISTIVE-CAP` line. Turning the cap on together with the fourth-order option (`AsterX::use_ho_fv`) is refused at start-up with the tag `RESISTIVE-REFUSE-CAP-HOFV`. The black-hole torus runs used `resistive_sigma_max = 100` and `resistive_inv_beta_max = 10`.

## Documentation

- Start: "AsterX for Einstein Toolkit users", "Get the code and build", "Turn it on", "Convert an ideal parfile", "Run a first problem".
- Method: "How it is built" and the methods pages.
- Reference: parameters, variables, schedule, functions, files, messages, notation.
- Project: "Known limits", "Versions", "References".
- Site: https://tvh0021.github.io/asterx-resistive-docs/

## Licence

AsterX and CarpetX are licensed under the GNU Lesser General Public License, version 3, except where a thorn's README says otherwise. Each repository carries the licence text in `LICENSE.md` at its root.

## How to cite

- Resistive mode: T. Ha, "AsterX resistive mode", version 1.0.1 (2026), https://github.com/tvh0021/AsterX, tag `resistive/v1.0.1`. Cite it together with the AsterX paper below.
- AsterX: J. V. Kalinani, L. Ji, L. Ennoggi, F. G. Lopez Armengol, L. Timotheo Sanches, B.-J. Tsao, S. R. Brandt, M. Campanelli, R. Ciolfi, B. Giacomazzo, R. Haas, E. Schnetter, Y. Zlochower, "AsterX: a new open-source GPU-accelerated GRMHD code for dynamical spacetimes", Classical and Quantum Gravity 42, 025016 (2025), doi:10.1088/1361-6382/ad9c11, arXiv:2406.11669.

Other papers cited in the documentation include Ji et al. 2025 (subcycling in CarpetX), Shankar et al. 2023 (GRaM-X) and Cheong et al. 2022 (constrained transport). The full list is on the "References" page.

## AI assistance

The resistive mode was developed with AI assistants: Claude (Anthropic), GPT (OpenAI) and Gemini (Google). Under the author's direction, they wrote code, tests and documentation and reviewed one another's work. The author directed the work and made the release decisions.

## Acknowledgements

We thank the AsterX and CarpetX developers. The methods follow the resistive MHD literature listed on the "References" page of the documentation.
