# Changelog

Changes to resistive mode in AsterX, newest first. Versions are tags on the `resistive/v1` branch of AsterX and CarpetX and, from 1.1.0, on branch `resistive/next` of the SpacetimeX fork. Known limits are in KNOWN-LIMITATIONS-resistive.md.

## Unreleased (branch `resistive/next`)

Changes on `resistive/next` ahead of 1.1.0. All new parameters default to their 1.1.0 values; default ideal and resistive schedules (`BI2`) and ideal output (`BI1`) remain unchanged.

### Added

- Fourth-order IMEX integrator `ODESolvers::method = "ARK436L2SA"` (Kennedy & Carpenter ARK4(3)6L[2]SA, 6 stages, explicit stage 0, stiffly accurate implicit part) in CarpetX `ODESolvers`, admitted by AsterX resistive mode with GLM damping bounds (warn 3.40, refuse 4.20). `IMEX32L` remains recommended for second-order runs and `IMEX42L` stays available through 1.x.
- Opt-in fourth-order resistive HOFV upgrades:
  - `AsterX::metric_interp_order = 4` (default `2`): fourth-order vertex-to-cell, vertex-to-face and vertex-to-edge metric interpolation at HOFV call sites (prints `RESISTIVE-WARN-METRIC-PARTIAL` at start-up).
  - `AsterX::hofv_source_quadrature = "pointwise"` (default `"product"`): split pointwise HOFV source quadrature and the fourth-order correction of the charge-cleaning (GLM) source (refused when `use_ho_fv = no`).
  - `AsterX::hofv_ghost_faceB_pv = yes` and `AsterX::hofv_ghost_conversion = "onesided"` (defaults `no` and `"local"`): one-sided fourth-order physical outer ghost stencils with single-owner inter-box boundary synchronization (`AsterX_SyncPhysicaldB`).
  - `AsterX::resistive_stage_diag` (default `no`): per-stage implicit solve diagnostic hook.
- Opt-in `ODESolvers::imex_stage_base_poststep = "light"` (default `"full"`) in CarpetX `ODESolvers`, with matching AsterX `ODESolvers_PreImplicitStep` hooks, for Cowling and other fixed-spacetime runs only. Evolving spacetimes (`Z4cow`, `Z4c`) must use `"full"`.

### Changed

- Generalized explicit-stage-0 handling (`explicit_stiff_stage0`) from `IMEX42L`-only to `ODESolvers_IMEXImplicitDiagonal(0) == 0`, so `ARK436L2SA` shares the stage-0 admissibility check and frozen-velocity fallback field.
- Updated `AsterX_Resistive_RepairCells` (`resistive_repair.cxx`) so atmosphere cells below the density cut (`D <= sqrt(g) * rho_cut`) no longer increment `resistive_fail_streak` from an implicit stage flag (matching the documented atmosphere rule; applies to `ARK436L2SA` stage 1 and `IMEX32L` stage 0).

## 1.1.0 (tag `resistive/v1.1.0`), 2026-12-21

Changes since 1.0.1. Pins: AsterX `fe9d7afc`, CarpetX `9433113c` and SpacetimeX `00ca4279`. CarpetX `9433113c` has the code of the 1.0.1 pin `80388943`; the two differ only in a README file. SpacetimeX `00ca4279` is on branch `resistive/next` of the SpacetimeX fork, which carries the Z4cow thorn. After the release, AsterX `resistive/v1` moves to the release commit, and development continues on `resistive/next`.

The acceptance suite has 40 tests: 33 kept from 1.0.1 and 7 new. Of the other 16 tests of the 1.0.1 suite, 14 were retired from the active table, with their files kept, and 2 start-up refusal tests became runs of a kept test. All 40 pass at the AsterX and CarpetX pins above. The one test that uses Z4cow, a magnetized star with an evolving spacetime, ran at SpacetimeX `00ca4279`. 36 passed on a CPU cluster build and, where the test needs one, a GPU cluster build. The other 4 have their CPU evidence from a Mac (Apple silicon) run: the comparisons of ideal-mode output and of the schedule tree with the code from before resistive mode, a CarpetX presync validity check on ideal and resistive schedules, and a frozen-evolution test of the implicit integrators. The ideal-mode output comparison also passes on the GPU build.

Outside the suite, excision ran for 10 steps on a 2-level Kerr-Schild M87 setup in ideal, `derived` and `evolved` modes. Second-order upwind constrained transport ran on the same setup on CPU, and for 320 steps on an 8-level Kerr-Schild M87 setup on CUDA GPUs with `divB h/B* <= 4.0e-14`; its 95 standalone unit tests pass. Fourth-order `use_ho_fv = yes` with excision was not run. The detailed results of these runs are in this file as of AsterX `fe9d7afc`.

### Added

- Checks for runs with more than one refinement level and no subcycling. The two refusals act at start-up and during the run.
  - `RESISTIVE-REFUSE-AMR-REFLUX` refuses `CarpetX::do_reflux = yes`. That is the CarpetX default, so a refined resistive run must now set `CarpetX::do_reflux = no`. On 1.0.1 such a run stopped at iteration 1 inside CarpetX.
  - `RESISTIVE-REFUSE-AMR-NO-RESTRICT-FLUXES` refuses `AsterX::restrict_fluxes = no`. The electric field, the evolved charge and its cleaning scalar have no flux registers, so only flux restriction keeps them conserved across a refinement boundary.
  - `RESISTIVE-WARN-AMR-NO-RESTRICT-SYNC` warns once at start-up when `CarpetX::restrict_during_sync = no`, and the run goes on.
- A log line after every step in the evolved charge mode, `RESISTIVE-GLM-BOUND it=<iteration> level=<level> max=<value> min=<value>`. It gives the largest and smallest value of the damping bound on each level. The line only reports: the warning and refusal thresholds apply, as before, at the end of initialisation and after each regrid. With an evolving spacetime it shows how far the run is from the thresholds.
- Black-hole excision in resistive mode, off by default (`AsterX::excise = yes`, using `AsterMasks::aster_mask_vc` when `AsterX::use_mask = yes` and/or `Con2PrimFactory::alp_thresh > 0`, with `rho_BH`, `eps_BH` and `vwlim_BH`). With `AsterX::excise = no`, resistive behaviour is unchanged.
  - `RESISTIVE-REFUSE-EXCISE-PARAMS` refuses `AsterX::excise = yes`, at start-up and during the run, unless `Con2PrimFactory::rho_BH` is in `(0, 1e90)`, `eps_BH` in `[0, 1e90)` and `vwlim_BH` in `[0, 1e6]`. The `1e100` defaults are refused, so an excision run must set all three.
  - Primitive recovery and the end-of-step repair reset the thermodynamic state of excised cells as in the full reset of `Con2PrimFactory::c2p::bh_interior`. The resistive reset computes the velocity from the fluid momentum and leaves `E` and `B` unchanged.
  - The implicit stage (`IMEX32L` and `IMEX42L`) skips the Newton solve in excised cells and advances `E` with the closed-form fixed-velocity update at the interior velocity.
  - Excised cells are not counted as adjusted recoveries or in `RESISTIVE-REPAIR`. Excised vertices are left out of `RESISTIVE-GLM-BOUND` and kept in `RESISTIVE-CFL`.
  - In evolved charge mode, `psi_E` in a cell with an excised corner vertex is frozen, not damped, and still enters the electric-field flux of adjacent active cells. The charge is still updated there.
- Upwind constrained transport for second-order resistive runs, off by default (`AsterX::resistive_upwind_ct_2nd`).
  - Without the switch, a second-order resistive run uses flux-CT, which gives each of the four face induction fluxes around an edge a weight of 1/4. At a face where the light cone points one way, toward an excised cell, flux-CT still takes 1/4 of the excised side's flux into each edge of that face.
  - With the switch on, every interior edge takes the Cheong 2022 eq. 85 field, built from a reconstruction of the electric field on the 4x4 cells around the edge. An edge whose speed envelopes are both zero in either direction keeps its flux-CT value.
  - It acts only with `AsterX::use_resistive = yes` and `AsterX::use_ho_fv = no`. It needs `ReconX::reconstruction_method` = `Godunov`, `minmod` or `monocentral` (otherwise `RESISTIVE-REFUSE-UPWIND-CT-2ND-RECON`) and at least 2 ghost zones in each direction, set with `CarpetX::ghost_size` or its per-direction settings (otherwise `RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS`). Both refusals act at start-up and during the run. `RESISTIVE-UPWIND-CT-2ND active recon=<method>` reports the switch at start-up, and `RESISTIVE-WARN-UPWIND-CT-2ND-INACTIVE` warns when it is on with `use_ho_fv = yes`. `RESISTIVE-REFUSE-UCT-2ND` still refuses `AsterX::use_uct = yes` at second order.
- Runs with an evolving spacetime. Resistive mode ran with the Z4cow thorn of SpacetimeX on a magnetized neutron star, with and without a refined box around it. AsterX needed no source change for this except the log line above. The SpacetimeX fork branch `resistive/next` holds Z4cow as imported from the upstream branch `lwji/dev` (commit `98adaaaa`, author Liwei Ji), one commit that ports it to this CarpetX and to C++20, and commit `00ca4279` (see Fixed below). The port adds `Z4cow::set_initial_lapse_to_W`, on by default because upstream Z4cow always replaces the initial lapse. A run on neutron-star or linear-wave data must set it to `no`, so that Z4cow keeps the lapse of the initial data.

### Fixed

- `IMEX42L` at high conductivity. `IMEX42L` takes the conduction term explicitly in its first stage, so the starting electric field of a later stage can be far from the solved field. Two parts of the stage solve treated that starting field as if it were the answer.
  - The check before the solve now also tests the field at the velocity the solve starts from, and the solve runs when either test passes.
  - A cell whose solve fails now takes the closed-form field at that velocity instead of keeping the starting field. `RESISTIVE-COUNTERS` still counts it as flagged.

  The published resistive Balsara 1 file with 50 cells and `IMEX42L` (conductivity 1e6) stopped at iteration 4 on 1.0.1 and now runs to the final time with every counter at zero. A magnetized star with Z4cow at conductivity 1e6 stopped at iteration 5 and now runs 800 steps. `IMEX32L` and the ideal integrators do not use the new code.
- Checkpoint recovery of a refined run with `CarpetX::restrict_during_sync = no` stopped in CarpetX on `ASTERX::resistive_step_flagged`, which a checkpoint does not store. Recovery now resets it and the conduction-current accumulator before the first step.
- The warning from `AsterX_CheckRedundantReflux` and the description of `AsterX::restrict_fluxes` wrongly said that `CarpetX::do_reflux` is off by default or has no effect without subcycling. Both are corrected. The warning also reaches ideal runs: an ideal refined run without subcycling must set `CarpetX::do_reflux = no` too, or it still stops at iteration 1 in CarpetX.
- SpacetimeX `00ca4279`: on a CUDA build the magnetized-star run with Z4cow stopped at start-up (CUDA error 715), because `Z4cow/src/initial2.cxx` chose the finite-difference order through a host function pointer called inside a GPU kernel. The order is now a template parameter. CPU results are unchanged on the measured fields, with one exception: on one CPU machine, two components of the initial conformal connection differ by at most 4 units in the last place, on values near 1e-16.

### Known limits

- See KNOWN-LIMITATIONS-resistive.md for the limits of 1.1.0, and its section 7 for limits of 1.0.1 that this release removes.

## 1.0.1 (tag `resistive/v1.0.1`), 2026-12-18

The first public release of resistive mode. Pins: AsterX `d3d27309` and CarpetX `80388943`, both on branch `resistive/v1`. The acceptance suite (49 tests, 85 checks in all) passed on CPU and GPU builds at these pins.

### Added

- The switch `AsterX::use_resistive`, off by default.
- Ohm's law with one constant conductivity, `AsterX::conductivity_sigma`.
- Implicit solution of the conduction term with the `IMEX32L` and `IMEX42L` integrators, selected with `ODESolvers::method`. The default RK2 is refused.
- Charge density taken from the electric field by default, or evolved, with `AsterX::resistive_charge_mode`.
- The initial electric field, set with `AsterX::initial_E_type`.
- Primitive recovery at a fixed electric field, with failure handling and an end-of-step repair.
- Flux-CT edge electromotive force at second order, and upwind constrained transport with the fourth-order option, which needs both `AsterX::use_ho_fv` and `AsterX::use_uct`.
- Speed switch, `AsterX::resistive_use_speed_switch`, off by default.
- Projected output, `AsterX::resistive_output_projection`, off by default.
- A magnetization cap in the end-of-step repair, `AsterX::resistive_sigma_max` and `AsterX::resistive_inv_beta_max`, off by default (both `1e100`). Turning it on together with the fourth-order option is refused with the tag `RESISTIVE-REFUSE-CAP-HOFV`.
- Start-up checks that stop a run with a `RESISTIVE-REFUSE-` tag when a setting is not supported.

### Changed

- CarpetX: prolongation refills ghost cells across periodic faces in refined runs with periodic boundaries. This reaches runs without resistive mode.
- CarpetX: a run that starts at a nonzero initial time starts there, not at zero. This reaches runs without resistive mode.
- ODESolvers: the ODE solve skips groups without storage, and the implicit increment subtracts before it scales. This changes round-off in runs with an implicit method.
- AsterX: the resistive source folder is built in every build, and some schedule clauses name resistive groups in every run.

### Fixed

- CarpetX: SYNC and prolongation give each point shared by two boxes one value, the copy held by the lowest-numbered box, for vertex-, edge- and face-centred variables. Before this, a rounding difference between the copies survived every sync and could grow. The change reaches every CarpetX user with such variables, not only resistive runs:
  - runs with more than one box on a level change wherever the two copies still differ when SYNC runs, whatever the size of the difference (one refined test differs from the build before the fix by 1.0e-9 in B; in another, restriction had already made the copies equal and the output was identical);
  - the two copies of a point on a periodic boundary are not merged, so a field with a deliberate jump across it keeps the jump through SYNC, at the cost of two extra ghost exchanges per SYNC on a periodic grid;
  - cell-centred variables are unaffected;
  - `SyncGroupsByDirIGhostOnly`, which fills ghost points without prolongation or restriction, now also gives each shared point one value.
- PDESolvers: the two syncs it uses to classify and number grid points still fill ghost points only, so the two copies of a shared point stay separate unknowns.
- AsterX: the ghost exchange after restriction from aligned children now also gives each shared point one value, so two boxes use one restricted flux on a face they share.
- Two resistive log counters are reset after a checkpoint recovery.

### Known limits

- See KNOWN-LIMITATIONS-resistive.md. In particular, the build needs an extra include path, and a large conductivity does not reproduce the ideal Balsara 1 result.
- PDESolvers: a SYNC in a solver's residual or Jacobian routine now gives each shared point one value, but the Jacobian still treats each copy as its own unknown, so for the copy that SYNC overwrites the Jacobian no longer matches the residual. The tests of this are in KNOWN-LIMITATIONS-resistive.md, section 4. The acceptance suite does not build PDESolvers.

## 1.0 (internal, not published)

An internal release without the magnetization cap. On the public branch it corresponds to AsterX `28862cd2` with CarpetX `117a62d2`, which differ from it only in comments and in 14 description strings in AsterX `param.ccl` and `schedule.ccl`. The two further acceptance tests described in the README ran on the internal release.
