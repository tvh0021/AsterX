# Known limitations of resistive mode v1.0.1

Read this before you rely on v1.0.1. The items follow the order in which a new user meets them: the build and start-up, stops during a run, limits of the model, what was not checked, what long runs showed, and what is still in development. Each item says what happens in one sentence and gives one line of evidence: a message tag, a setting, or a page of the documentation at https://tvh0021.github.io/asterx-resistive-docs/, named by its title. "Run" means the documentation check triggered the case on its test machine; "not run" means the evidence is the source code only. Unless an item says otherwise, every number was measured on the code of the internal release 1.0 (see CHANGELOG-resistive.md), which differs from v1.0.1 by the magnetization cap, off by default, by the sync fix in CarpetX and AsterX (see CHANGELOG-resistive.md, "Fixed"), and by comments. The Balsara 1 output is byte-identical with and without the sync fix, on 1 and 4 ranks.

## 1. Build and start-up

A refusal stops the run before the first step, with exit status 1 and a tag that names the setting.

- **The build needs an extra include path.** Without `-I<Cactus>/arrangements/CarpetX/CarpetX/src` in `CXXFLAGS` the compile stops with `schedule.hxx: No such file or directory`, because AsterX does not declare that it uses this CarpetX header.
  Evidence: "Get the code and build" page, section "Why the build needs the include path".
- **A GetComponents thornlist fetches upstream code.** The thornlist downloads the upstream AsterX and CarpetX, which do not hold resistive mode, at their newest commits, so you must move both checkouts to the pinned commits.
  Evidence: "Get the code and build" page, section "Get the two checkouts".
- **Only the IdealGas equation of state.** A run with `EOSX::evolution_eos` other than `IdealGas` is refused (run: `Hybrid`).
  Evidence: message `RESISTIVE-REFUSE-EOS`.
- **The adiabatic index must lie in (1, 2].** With `IdealGas`, `EOSX::gl_gamma` outside (1, 2] is refused (run: 2.5 and 1.0), where 1.0 first prints nan and inf values from the con2prim unit test and 0.9 stops earlier on an assertion in the equation-of-state code with exit status 134 and no resistive tag.
  Evidence: message `RESISTIVE-REFUSE-GAMMA`; "Turn it on" page, section "What the checks refuse".
- **Only IMEX32L and IMEX42L.** Any other `ODESolvers::method`, including the default RK2, is refused (run: RK4, RK2 and IMEX122), so every resistive run must set it. At high conductivity use `IMEX32L` (see section 2).
  Evidence: message `RESISTIVE-REFUSE-INTEGRATOR`; setting `ODESolvers::method`.
- **No subcycling with more than one refinement level.** `CarpetX::use_subcycling = yes` with more than one refinement level is refused, while refinement without subcycling is not (not run).
  Evidence: message `RESISTIVE-REFUSE-SUBCYCLE-AMR`.
- **The fourth-order option has preconditions.** `AsterX::use_ho_fv` and `AsterX::use_uct` must be set together (run), and the option also needs at least three ghost zones and a reconstruction other than `eppm` (not run).
  Evidence: messages `RESISTIVE-REFUSE-UCT-2ND`, `RESISTIVE-REFUSE-HOFV-NO-UCT`, `RESISTIVE-REFUSE-GHOSTS`, `RESISTIVE-REFUSE-RECON-EPPM-HOFV`.
- **No entropy recovery, low-order flux fallback or interpolation of failed recoveries.** A con2prim slot set to `Entropy`, or `AsterX::use_entropy_fix`, `AsterX::loworder_flux` or `AsterX::interpolate_failed_c2p` set to yes, is refused (only the last was run).
  Evidence: messages `RESISTIVE-REFUSE-ENTROPY`, `RESISTIVE-REFUSE-LOWORDER-FLUX`, `RESISTIVE-REFUSE-INTERP-FAILED-C2P`.
- **Speed-switch shape values must be positive.** A zero or negative `AsterX::resistive_speed_switch_pi0` or `AsterX::resistive_speed_switch_p` is refused (not run).
  Evidence: message `RESISTIVE-REFUSE-SPEEDSWITCH`.
- **A missing conductivity line runs at zero, silently.** `AsterX::conductivity_sigma` defaults to 0.0 and no check reports it; on the Balsara 1 file such a run finished with no warning and its transverse magnetic field differed from the ideal run by up to 1.0.
  Evidence: setting `AsterX::conductivity_sigma`; "Turn it on" page, section "The smallest change and the silent default".
- **A conductivity above 1e8 is accepted with a warning.** The run prints `RESISTIVE-WARN-SIGMA-LARGE` and goes on (run: 1e9 finished normally).
  Evidence: message `RESISTIVE-WARN-SIGMA-LARGE`.
- **A negative or non-finite conductivity never reaches the resistive check.** Cactus rejects it with a range error when it reads the parameter file, so `RESISTIVE-REFUSE-SIGMA-NONFINITE` cannot be triggered from a parameter file (run).
  Evidence: "Turn it on" page, section "The smallest change and the silent default".
- **The flux setting is ignored.** A resistive run does not use `AsterX::flux_type` for its fluxes, and with `LxF`, the default, it prints one INFO line and uses the light-cone HLLE solver instead of refusing (run).
  Evidence: "Convert an ideal parfile" page; "Known limits" page, section "Where the code and its own descriptions disagree".

## 2. Stops during a run

- **Settings are checked again during the run.** The parameter checks repeat at every step, after each regrid and after a restart, so a value steered, or changed in the parameter file of a restart, into a refused value stops the run at that point with its start-up tag (restarts were not run).
  Evidence: "Turn it on" page, section "What the checks refuse".
- **A cell that fails on 8 consecutive steps stops the run.** When one cell fails the resistive recovery on `AsterX::resistive_fail_streak_limit` consecutive steps (default 8), the default action stops the run (not run on the test machine; seen in the torus runs of section 5).
  Evidence: message `RESISTIVE-FAIL-STREAK`.
- **The relax action is not implemented.** `AsterX::resistive_fail_streak_action = relax_E_to_ohm` stops the run at the first repair, although the setting's description offers a relax-and-warn action (not run).
  Evidence: message `RESISTIVE-NOT-IMPLEMENTED`; "Known limits" page, section "Stops during a run".
- **The abort fallback stops on any failed solve.** With `AsterX::resistive_imp_fallback = abort`, any cell that fails an implicit stage solve, or fails recovery after a regrid or restriction, stops the run, while the default `backup_chain` keeps going (not run).
  Evidence: message `RESISTIVE-RECOVERY-FAILED`.
- **Switching the shock detector stops a fourth-order run.** With the fourth-order option and its shock fallback on, changing the shock-detector setting during a run stops it (not run).
  Evidence: message `RESISTIVE-REFUSE-STEER-SHOCK`.
- **The evolved charge mode has a damping bound.** With `AsterX::resistive_charge_mode = evolved`, the largest value of lapse times (trace of the extrinsic curvature plus `AsterX::resistive_glm_kappa`) times the time step gives a warning above 1.70 with `IMEX32L` or 1.95 with `IMEX42L` and stops the run above 2.50 or 2.75, checked at the end of initialisation and after each regrid, not every step (not run).
  Evidence: messages `RESISTIVE-WARN-GLM-BOUND` and `RESISTIVE-REFUSE-GLM-BOUND`; "Parameter checks, mesh bounds and counters" page.
- **The published resistive Balsara 1 file stops at 400 cells.** The published resistive Balsara 1 file with 400 cells (conductivity 1e6, 4 ranks) stops at iteration 527 on both v1.0.1 and the internal release 1.0, when CarpetX finds a NaN, infinity or poison value in `ASTERX::fzdens` after `AsterX_Resistive_Fluxes`, in a corner ghost cell at x = 0.506, y = 1.75; `RESISTIVE-COUNTERS` stays at zero until then. On a development build on a second machine every resistive variant in the first set of 400-cell runs stopped at iterations 489-530, on 1 and 4 ranks, while 800 cells and the ideal runs at 400 cells completed. The acceptance suite's own Balsara 1 setup runs to t = 0.4 at 400 cells (README, Balsara 1 figure). The two iteration-527 runs of the published file were made on the test machine after the release tests, not in the documentation check. Cause, from the later diagnosis on the second machine: a disturbance that differs between the two y cells starts at the outer boundary x = +0.5 and grows about 7% per step, only with resistivity on, until the corner ghost cell holds negative density and pressure and a speed above 1. It needs the linear extrapolation that the file sets in both x and y. CarpetX extrapolates a corner ghost cell along each axis separately (`CarpetX/src/boundaries_impl.hxx:405-420`), and the flux-CT electric field on the y = ±0.5 edges (`AsterX/src/fluxes.cxx:667-671`), which resistive runs use unless the fourth-order option is on (`fluxes.cxx:778`, `schedule.ccl:1491-1492`), reads fluxes computed from those corner ghost cells. Which resistive term makes the disturbance grow, and why 800 cells complete, is not known. Workaround: set `CarpetX::boundary_y`, `boundary_upper_y`, `boundary_z` and `boundary_upper_z` to `"neumann"`. On the development build the 400-cell resistive baseline run then completes (the y boundaries alone are enough), and at 50 cells the change alters the output by at most 1.8e-10. v1.0.1 has no code fix. A second, minor defect: with `Con2PrimFactory::vw_lim = 1e8`, as in the file, the face speed limit `vw_lim/sqrt(1 + vw_lim^2)` (`fluxes.cxx:119-120`) is exactly 1 in double precision, so the bad state gives an infinite Lorentz factor and the NaN. It does not cause the stop: on the development build, with `vw_lim = 10` the run still stopped at iteration 527, in a different variable.
  Evidence: CarpetX message `Grid function "ASTERX::fzdens" contains nans, infinities, or poison`; "Known limits" page, section "Stops during a run".
- **`IMEX42L` can stop at high conductivity.** The published resistive Balsara 1 file with 50 cells and `ODESolvers::method = "IMEX42L"` (conductivity 1e6, 1 rank) stops at iteration 4 on v1.0.1, when CarpetX finds a NaN, infinity or poison value in `ASTERX::fxdens` after `AsterX_Resistive_Fluxes`, while the same file with `IMEX32L` runs to the final time. This was found after the release tests. On a v1.0.1 build on a second machine, a magnetized star on a fixed spacetime at conductivity 1e6 also stopped with `IMEX42L`, at iteration 11. The acceptance suite runs `IMEX42L` only on smooth problems: a sine-wave charge test that completes at conductivities up to 5.6e6, and other tests at 1e4 and below. The cause has not been confirmed, and v1.0.1 does not change this; use `IMEX32L` at high conductivity.
  Evidence: CarpetX message `Grid function "ASTERX::fxdens" contains nans, infinities, or poison`; "Known limits" page, section "Stops during a run".

## 3. Limits of the model

- **One constant conductivity.** `AsterX::conductivity_sigma` is one value for the whole grid and the whole run, and no setting makes it vary in space or time.
  Evidence: setting `AsterX::conductivity_sigma`; "Ohm's law and the conductivity model" page.
- **No magnetization or speed ceilings in the resistive recovery.** At fixed electric field the resistive recovery switches off the magnetization and speed ceilings that the ideal recovery applies.
  Evidence: "Known limits" page, section "What the model does not cover".
- **A large conductivity does not give the ideal Balsara 1 result.** At conductivity 1e6 and 50 cells the largest differences from the ideal RK4 run are 0.055 in density and 0.026 in B_y, conductivity 1e8 gives the same, and at 200 cells they are 0.046 and 0.058. The cause was found after the release tests, with a development build on a second machine: at cell faces the resistive flux uses a reconstructed electric field rather than −v×B from the face velocity and magnetic field, so at high conductivity it does not reduce to the ideal flux, and its light-cone wave speeds add dissipation. Both runs approach the same solution at the same rate as cells are added; the largest difference stays flat at these discontinuities even between two ideal schemes. v1.0.1 does not change this.
  Evidence: "Run a first problem" page, table "Compared with the ideal RK4 run".
- **The time step ignores the conductivity, and the CFL number is only reported.** The step is `CarpetX::dtfac` (default 0.5) times the smallest cell width, and `RESISTIVE-CFL` prints the light-cone CFL number at start-up and after each regrid without comparing it with any limit (0.27 on the Balsara 1 file).
  Evidence: message `RESISTIVE-CFL`; "Conductivity and the time step" page.
- **The speed switch was not run in the documentation checks.** No documentation run had `AsterX::resistive_use_speed_switch` on, and at the default of `AsterX::resistive_E_flux_speeds` the electric-field flux keeps light-cone speeds although the setting's description says it blends them.
  Evidence: "Conductivity and the time step" page, section "The speed switch".
- **Two counter fields do not mean what their names suggest.** In `RESISTIVE-COUNTERS` the `after_repair` field is always 0, and `cap_hits` counts stage solves that reached `AsterX::resistive_imp_max_iter`, not hits of a magnetization cap.
  Evidence: message `RESISTIVE-COUNTERS`; "Known limits" page, section "Where the code and its own descriptions disagree".
- **The schedule describes the code wrongly in two places.** The schedule declares that `AsterX_Resistive_RepairCells` writes `dEvec` and `Evec`, which the repair code does not, and a comment above the resistive block says a resistive run stops at parameter check, which it does not.
  Evidence: "Known limits" page, section "Where the code and its own descriptions disagree".

## 4. What was not checked

- **The build and first run were checked on one Mac.** The check used macOS on Apple silicon with Homebrew GCC 15.3.0 and Open MPI 5.0.9, and did not cover Linux, clusters, GPUs, clang, other GCC and MPI versions, ccache, a shorter thornlist, or an AMReX built by the Cactus build (`AMREX_DIR = BUILD`).
  Evidence: "Get the code and build" page, section "What the build used" and the closing "Not checked" note.
- **Most of the run range was not exercised by the documentation runs.** They did not cover more than four ranks, mesh refinement, subcycling, restarts, the fourth-order option, `IMEX42L`, the evolved charge mode beyond one short output run, `update_tmunu = yes` with the mode on, any curved or evolving spacetime, or any problem other than the Balsara 1 shock tube.
  Evidence: "Known limits" page, section "What the checks did not cover".
- **The charge-defect comparison is not gated at high conductivity.** On the Balsara 5 test at conductivity 1e6 and above, the grid comparison of the charge defect is recorded but not gated, because the resistive layer is narrower than a cell and the smooth-region mask does not exclude the fronts.
  Evidence: project test records (not public).
- **The shipped Balsara 1 reference output does not match even the ideal run.** The ideal run differs from it by up to 7.1e-5 (in `eps` at iteration 80), above the test tolerance of 1e-8, and an executable built before resistive mode gives the same ideal output, so resistive mode is not the cause.
  Evidence: "Run a first problem" page, caution note in section "Compare with the ideal run".
- **AsterX changes reach every run.** The AsterX build always compiles the resistive source folder, and some schedule ordering clauses and header declarations apply with the mode off, though the ideal Balsara 1 output is bit-identical to a build from before resistive mode.
  Evidence: "What changes in stock AsterX" page.
- **CarpetX and ODESolvers changes reach runs without the mode.** Prolongation refills ghost cells across periodic faces in any refined run with periodic boundaries, a run that starts at a nonzero initial time now starts there instead of at zero, and the ODE solve skips groups without storage and subtracts before it scales, which changes round-off in runs with an implicit method.
  Evidence: "Known limits" page, section "Changes that reach runs without resistive mode".
- **The sync fix reaches runs without the mode.** SYNC and prolongation now give each point shared by two boxes one value, so runs with more than one box on a level and vertex-, edge- or face-centred variables change wherever the two copies of a point still differ when SYNC runs, whatever the size of the difference. One refined test differs from the build before the fix by 1.0e-9 in B; in another, restriction had already made the copies equal and the output was identical. The two copies of a point on a periodic boundary are not merged, so a deliberate jump across it survives SYNC. The exception is AsterX's own sync of the vector potential in resistive mode with the fourth-order option: as in 1.0, it gives the two seam copies one value (the copy at the lower end of the domain), so a vector potential that is not periodic must still be wrapped around it, even on a single level.
  Evidence: CHANGELOG-resistive.md, section "Fixed".
- **A field that is not periodic still needs its own handling on a refined periodic grid.** SYNC keeps a jump across a periodic boundary, but prolongation, regridding and a new refined level still fill points there from the periodic image, as in 1.0. With `AsterX::restrict_aux_terms = yes`, no subcycling, the generalized Lorenz gauge and `mag_correction_order` above 2, AsterX's ghost exchange after restriction also merges the seam copies of the gauge scalar G = αΨ/√γ − βⁱAᵢ on every level that has a finer level, wherever the finer boxes sit. With α, Ψ and γ periodic, G jumps across the seam when βⁱAᵢ does, for example with a constant β^y and A_y = x on a grid periodic in x. 1.0 did not merge these copies (its exchange filled ghost points only), so in that case results differ from 1.0 even when the refined boxes are away from the seam.
  Evidence: project test records (not public).
- **PDESolvers solves that SYNC their unknowns no longer match their Jacobian.** A SYNC in a residual or Jacobian routine gives each shared point one value while the Jacobian still treats each copy as its own unknown, so in tests a linear Poisson problem still converged in one step, a nonlinear problem converged with the copies still different, and a periodic problem whose source differs between the two copies of the seam stalled in an earlier version of the change that also merged the seam copies; the released change leaves them apart, and that case has not been rerun (the acceptance suite does not build PDESolvers).
  Evidence: project test records (not public).

## 5. Seen in long black-hole torus runs

These runs used the magnetization cap at `AsterX::resistive_sigma_max = 100` and `AsterX::resistive_inv_beta_max = 10`. They ran on clusters, not on the test machine of the documentation check.

- **At conductivity 1e6 one polar-axis cell stops the run after about 3280 steps.** In a magnetized torus around a spinning black hole (spin 0.9375), the cell at (x, y, z) = (-0.125, -0.125, 1.375), on the polar axis just outside the horizon, fails the resistive recovery on 8 consecutive steps, and the default action stops the run.
  Evidence: message `RESISTIVE-FAIL-STREAK`; "Known limits" page, section "Seen in long black-hole torus runs".
- **The failure repeats and spreads.** A repeat of the run fails in the same cell at nearly the same step, and left running, the failing cells climb the axis to z = 5.375 within about 400 more steps.
  Evidence: "Known limits" page, section "Seen in long black-hole torus runs".
- **Two local treatments did not delay it.** A density floor and relaxing the electric field toward its Ohm's-law value, tested on a development branch and not part of v1.0.1, each reached 8 failed steps in the same cell at the same step as the untreated run; a lower resistivity near the axis, an ideal atmosphere and a vacuum outside the torus were not tried.
  Evidence: "Known limits" page, section "Seen in long black-hole torus runs".
- **At conductivity 100 a torus run stopped after about 11000 steps.** It stopped the same way at one cell next to the outer boundary, for a cause that was not established, while a run with ideal MHD reached 50000 steps.
  Evidence: project test records (not public).

## 6. In development, not in v1.0.1

- **Multi-GPU runs.** Running resistive mode across several GPUs is not part of v1.0.1.
  Evidence: "Versions" page, section "In development, not merged".
- **Fourth-order convergence.** The acceptance suite measured a spatial convergence order of at least 3.9 for the fourth-order option on smooth one- and two-dimensional tests (telegraph waves, the circularly polarized Alfvén wave, the charged vortex, charge advection), in runs with a small time step and a check that halving it barely changes the result. Fourth-order convergence in space and time together, and on other problems, has not been shown; that work is in development.
  Evidence: "Versions" page, section "In development, not merged".
