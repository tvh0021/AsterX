# Changelog

Changes to resistive mode in AsterX, newest first. Versions are tags on the `resistive/stable` branch of AsterX and CarpetX and, from 0.1.0, on branch `resistive/next` of the SpacetimeX fork. Known limits are in KNOWN-LIMITATIONS-resistive.md.

## Old and new version numbers

The releases up to 1.2.2 were renumbered on 2026-12-27, because version 1.0 is kept for the release that is merged into upstream AsterX.

| New | Old |
|---|---|
| 0.0 (internal, not published) | 1.0 |
| 0.0.1 | 1.0.1 |
| 0.1.0 | 1.1.0 |
| 0.2.0 | 1.2.0 |
| 0.2.1 | 1.2.1 |
| 0.2.2 | 1.2.2 |
| branch `resistive/stable` | branch `resistive/v1` |

The tags `resistive/v0.0.1` to `resistive/v0.2.2` are on the same commits as the old tags, which are withdrawn. The files and messages of those commits still use the old numbers. If you follow the README of an older release, put the new names in its `git fetch` and `git checkout` commands, because AsterX no longer has the old branch and tags. The first commit with the texts of 0.2.3, `7c400dc6`, calls it 1.2.3; no such version was released. CarpetX keeps the branch `resistive/v1` at the commit of 0.2.2, because the thornlists of 0.1.0 to 0.2.2 take CarpetX from it.

## Unreleased

### Fixed

- **A low-order method that needs more ghost zones than the grid has is refused.** The flux routine checked the number of ghost zones for `ReconX::reconstruction_method` only. With a `ReconX::loworder_method` that needs more, it read outside the array wherever a face at the edge of a grid box fell back to the low-order method. The run now stops at the first flux computation and names the method and the number it needs: one for `Godunov`, two for `minmod` and `monocentral`, three for `ppm`, and with `AsterX::use_ho_fv = no` one more at `AsterX::hydro_correction_order = 4` and two more at 6.
  - Affected: ideal and resistive runs, for example `reconstruction_method = "minmod"` with `loworder_method = "ppm"` on two ghost zones. Such a run stops even if no face would have fallen back. Raise `CarpetX::ghost_size`, or choose a low-order method that needs fewer.
  - Not affected: runs with the default `loworder_method`, `Godunov`, and every run whose low-order method needs no more ghost zones than `reconstruction_method`.

### Changed

- **The HLL flux of the resistive mode is rounded differently.** It is now the weighted sum `w+ F_L + w- F_R - w+ a- (U_R - U_L)` with `w+ = a+ / (a+ + a-)` and `w- = a- / (a+ + a-)`, not one quotient. The formula is the same, so results differ from 0.2.3 by rounding only. `AsterX::Resistive::hll_component` returns the new form.

- **Fourth-order resistive runs get other values next to the outer boundary and next to a refinement boundary.** Turning cell and face averages into point values takes several passes, and each pass reads the neighbouring cells. Up to 0.2.3 the ghost zones were exchanged only after every third pass. In between, the outer two or three cells of a level were computed from old ghost values, and more passes did not remove the error. The ghost zones now follow every pass.
  - Affected: runs with `AsterX::use_resistive = yes` and `AsterX::use_ho_fv = yes`. Second-order runs and ideal runs do not change. Ideal fourth-order runs keep the exchange after every third pass.
  - Largest relative difference from 0.2.3 after one step, in a run of a magnetized torus around a hole on two levels, with 40 passes in both codes:

    | Cells | Internal energy | B | E |
    |---|---|---|---|
    | Outer boundary, first two cells | 7.9e-4 | 6.7e-5 | 4.2e-3 |
    | Outer boundary, next two cells | 7.2e-5 | 2.2e-5 | 7.4e-5 |
    | Edge of the finer level, first three cells | 3.1e-3 | 2.6e-4 | 1.6e-2 |
    | Edge of the finer level, next three cells | 2.3e-4 | 2.3e-5 | 5.1e-5 |
    | Finer level, farther inside | 3.4e-6 | 1.9e-7 | 2.3e-6 |

    0.2.3 changed to exchange after every pass agrees with the new code to 5e-12 in all of these cells except the last row, where the hole is.
  - The new values are the better ones at the outer boundary. The start of the same run turns the given fluid state into averages and back. The largest error of the state that comes back:

    | Quantity | Outer boundary, two cells: 0.2.3 | New | Finer level, first cell: 0.2.3 | New |
    |---|---|---|---|---|
    | Density | 6.5e-6 | 1.3e-12 | 1.3e-4 | 9.2e-5 |
    | Velocity | 1.2e-4 | 1e-10 | 7.1e-4 | 5.1e-4 |
    | Internal energy | 4.9e-5 | 1.6e-10 | 5.5e-4 | 5.8e-4 |

    In the second cell of the finer level the error of the density falls from 1.5e-5 to 4.4e-6. E has no such test, because the run computes it.
- **`AsterX::n_conspv_iters` and `AsterX::n_dBstagpv_iters` set an accuracy in resistive runs.** The conversion uses a faster iteration, with as many passes as it needs to be at least as accurate as the given number of old ones: 6 for the default 5, 13 instead of 22 for the cells, 12 instead of 18 for the faces. Ideal runs make the given number of passes, as before.
- **The tau clamp is part of the repair routine.** Which cells are clamped, reset or capped, and the state they get, do not change apart from rounding. At second order the clamp stays a pass of its own ahead of the repair, with its sync. At fourth order the arrays are no longer synced between the two, and the change of the point values is carried to the cell averages once per step and not twice.
- **One reduction per repair.** The log lines of the end of a step come from a single MPI reduction. `RESISTIVE-FAIL-STREAK` now prints the same cell and the largest streak on every process. The last digits of the logged sums can differ on more than one process.
- **The parameter checks run before the equation of state is set up.** Tags and conditions of the refusals are the same; some messages are shorter.

### Removed

- **The evolved charge mode is gone.** `AsterX::resistive_charge_mode = "evolved"`, deprecated since 0.2.2, evolved the charge density `Qcons` and a damping field `psi_E` for the Gauss constraint. Every resistive run now derives the charge from the divergence of the electric field, which was the default. Results of runs with the default do not change, apart from rounding: the compiler groups the shorter expressions differently.
  - `AsterX::resistive_charge_mode` keeps the single value `"derived"` for one release, so that parameter files that set it still run. A file that sets `"evolved"` stops at start-up.
  - `AsterX::resistive_glm_kappa` is removed, and with it the lines `RESISTIVE-GLM-BOUND`, `RESISTIVE-WARN-GLM-BOUND` and `RESISTIVE-REFUSE-GLM-BOUND`. Delete the parameter from files that set it.
  - The code with the mode stays on branch `resistive/evolved`.
- **The projected output is gone.** `AsterX::resistive_output_projection`, off by default, wrote the arrays `vel_proj`, `Evec_proj`, `prims_proj`, `Ediag_fluxdiv` and `Ediag_glm` and the count `resistive_proj_nfail`, and printed `RESISTIVE-PROJ` and `RESISTIVE-WARN-PROJ-WEAKLY-STIFF`. Nothing was fed back into the run, so its results do not change.
  - Delete the parameter from files that set it; Cactus stops on a parameter that does not exist.
  - Use `AsterX::Ediag` for an electric field that satisfies Ohm's law, and `AsterX::QJoule` for the heating. Both are written as before. The divergence of `Eflux_x`, `Eflux_y` and `Eflux_z` gives what `Ediag_fluxdiv` held.
  - The code stays on branch `resistive/evolved`.

## 0.2.3 (tag `resistive/v0.2.3`), 2026-12-27

Changes since 0.2.2: resistive runs ignore `AsterX::use_uct`, two refusals are gone, the low-order reconstruction at shocks covers a flagged region as a whole, an electron fraction of 0 no longer makes a run first order, a reset cell above a magnetization cap stays finite for a very large `vw_lim`, and two log lines count evolved cells apart from covered ones. No parameter is added or removed.

Pins: AsterX at the tag, CarpetX `6f3772812` and SpacetimeX `6295b052`. The tests ran on AsterX `9f7c8b9f` and CarpetX `684efae3d`. The AsterX tag differs from the tested code only in release text, one parameter description, one comment and the CarpetX branch name in a thornlist. The CarpetX commit differs from `684efae3d`, the commit of 0.2.2, only in two README files. SpacetimeX has the commit of 0.2.2.

### Changed

- **`AsterX::use_uct` has no effect in a resistive run.** The edge electric field follows from two other settings:

  | `AsterX::use_ho_fv` | `ReconX::reconstruction_method` | Edge field | Start-up line |
  |---|---|---|---|
  | `yes` | any that the option accepts | upwind constrained transport | `RESISTIVE-HOFV` |
  | `no` | `Godunov` (the default), `minmod`, `monocentral` | upwind constrained transport | `RESISTIVE-UPWIND-CT-2ND` |
  | `no` | `ppm`, `eppm`, `wenoz`, `wenozp`, `mp5` | flux-CT, because no upwind form exists for these at second order | `RESISTIVE-FLUX-CT` |

  0.2.2 already chose the field this way, but it stopped a run whose `use_uct` did not match `use_ho_fv`. Such a run now starts. A parameter file that sets `use_uct` still works, and the line can be deleted. Ideal runs still use the parameter; its default stays `no`.
- **The refusals `RESISTIVE-REFUSE-UCT-2ND` and `RESISTIVE-REFUSE-HOFV-NO-UCT` are gone.** Nothing replaces them.
- **Two start-up lines say more.** `RESISTIVE-HOFV` names the edge field and the reason for it, and `RESISTIVE-FLUX-CT` says that `use_uct` has no effect. The warning about flux-CT with `AsterX::use_ho_fv = yes` and `AsterX::use_uct = no` appears only in ideal runs.
- **`RESISTIVE-TAU-CLAMP` and `RESISTIVE-REPAIR` count evolved cells.** With mesh refinement, 0.2.2 and earlier added up coarse cells that a finer level covers together with the cells that the run evolves, so the logged energy and mass were not those of the evolved cells alone. Covered cells are now in fields of their own at the end of the line:

  | Line | Evolved cells | Covered cells |
  |---|---|---|
  | `RESISTIVE-TAU-CLAMP` | `n_clamp`, `dT`, `n_left`, `cum_clamp`, `cum_dT`, `r_max`, `r_min` | `n_clamp_covered`, `dT_covered`, `n_left_covered`, `cum_dT_covered` |
  | `RESISTIVE-REPAIR`, also `-REGRID` and `-RESTRICT` | `n_reset`, `dD`, `dT`, `dS` | `n_reset_covered`, `dD_covered`, `dT_covered` |

  - If a script reads these lines of a refined run: `n_reset + n_reset_covered` is the number that 0.2.2 printed as `n_reset`, and the same holds for the other fields that have a covered partner.
  - `RESISTIVE-TAU-CLAMP-CELL` names an evolved cell and is no longer printed on a step that clamps only covered cells.
  - `dT_clamp_cap`, `RESISTIVE-CAP` and `RESISTIVE-COUNTERS` still include covered cells (KNOWN-LIMITATIONS-resistive.md, "With mesh refinement, some logged totals include covered cells").
  - On one level the new fields are 0 and the others are as before. The change acts on the log only.

### Fixed

- **With `AsterX::shock_recon_fallback = yes`, every face of a flagged cell is reconstructed at low order.** The flag is `AsterX::LOflag`. With `AsterX::use_deriv_shock_detector = yes` it is set at steep gradients and the cells next to them, in the atmosphere, and where the density is below `AsterX::loworder_rho_thresh`. In 0.2.2 and earlier the flag sent a face to low order (`ReconX::loworder_method`) only if it differed between the two cells of the face, as at the edge of a flagged region. A face between two cells with the same flag, inside the region, kept the high-order values unless one of them was unphysical, for example a pressure that is not positive. The edge electric field changes with the faces where it is made from face values: flux-CT averages the magnetic face fluxes, and the upwind form of ideal runs takes the face velocities and wave speeds. The upwind form of resistive runs is as before: at fourth order it already used low order at every flagged cell, and at second order it does not follow the flag (KNOWN-LIMITATIONS-resistive.md, section 6).
  - Affected: resistive and ideal runs, at any order, that set `shock_recon_fallback` and `use_deriv_shock_detector` to `yes`. Their results can change where cells are flagged, and the change can be large on a coarse grid.
  - Check `ReconX::loworder_method` in such a run. Its default is `Godunov`, which is first order, and it now acts in the whole flagged region. `minmod` is less diffusive. In our rotor test (below), where about a fifth of the cells are flagged, D, tau and the momentum came out nearly equal to those of a run that uses the low-order method everywhere, with either choice.
  - Why it matters for a black-hole torus: in a cut-out around the hole at fourth order (`wenoz`), with the detector and both fallbacks on, the energy that the tau clamp adds beside the hole ran away on the code of 0.2.2. With this change it stays small, and the torus has run to 100 M (KNOWN-LIMITATIONS-resistive.md, section 4).
  - Not affected: runs with `shock_recon_fallback = no`, the default.
- **An electron fraction of 0 no longer makes a run first order.** In 0.2.2 and earlier, a face where the reconstructed electron fraction was 0 or less was reconstructed again with `ReconX::loworder_method`, and if it was still 0 or less, the face took the values of the two cells next to it, which is first order. The ideal gas law does not use the electron fraction. A run whose start data left `HydroBaseX::Ye` at 0 was therefore first order there, at any order that its parameter file asked for, and no message said so. Now only the tabulated gas law makes this test.
  - Affected: resistive and ideal runs with `EOSX::evolution_eos = "IdealGas"` in which the electron fraction is 0 in part of the grid, or falls to 0 at a face. **Their results change**, because they now use the reconstruction that the parameter file names.
  - Such a run can also stop where it did not before, if the low order kept it stable. On 0.2.2 a strongly magnetized blast wave (`ARK436L2SA`, `wenoz`) with an electron fraction of 0 reached its end after 80 steps, and the same run with 0.5 stopped at step 15.
  - Not affected: runs in which the electron fraction is above 0 everywhere. The thorn AsterSeeds sets it to `Con2PrimFactory::Ye_atmo` (default 0.5) in all cells at the start, unless `AsterSeeds::set_Ye_postinitial = no`. Look at `HydroBaseX::Ye` in the output if you are not sure.
- **A reset cell above a magnetization cap stays finite for a very large `Con2PrimFactory::vw_lim`.** Where |E| is not smaller than |B|, the repair limits the drift speed of such a cell to W v = `vw_lim`. It then computed the Lorentz factor W from that speed. With `vw_lim = 1e8` the speed rounds to 1, W became infinite or not a number, and two steps later every cell of a blast wave was. W now follows from `vw_lim` directly.
  - Affected: resistive runs with a cap on and a `vw_lim` near 1e8. With the default 10, or 19.97 as in our accretion runs, the state of such a cell changes by rounding only.
  - The blast wave still fails with `vw_lim = 1e8`: the reset cells of step 4 now add a finite but very large energy, the fields grow without bound, and `RESISTIVE-FAIL-STREAK` stops the run at step 12 (before: step 9, with fields that are not a number). Leave `vw_lim` near its default of 10 (KNOWN-LIMITATIONS-resistive.md, section 6).

### Tests

- Short runs of a 2D magnetic rotor (40 x 40 x 2 cells, 24 steps, one process, one level, Mac) with `use_uct = yes` and with `no` give the same checkpoint bit for bit, at fourth order (`wenoz`) and at second order (`minmod` and `ppm`). Each equals 0.2.2 with the setting that 0.2.2 accepts. Ideal runs also equal 0.2.2: at second order (`ppm`) with `yes` and with `no`, at fourth order (`wenoz`) with `no`.
- The 27 suite tests that run on a Mac pass. Their data files and `RESULT` lines equal those of 0.2.2 bit for bit, except in `C5`, which writes neither, and in two runs of `C1b`. Nine of the 27 write no data files and are compared on their `RESULT` lines only. The two runs of `C1b` set `use_uct` against `use_ho_fv`: 0.2.2 refuses them, and the test now requires that they start.
- The change of `shock_recon_fallback`, on the same rotor at fourth order (`wenoz`) with the shock detector and `AsterX::shock_pv_fallback` on. With `shock_recon_fallback = no`, the checkpoint equals that of the code before the change bit for bit. With `yes` it differs, in a resistive and in an ideal run. In the resistive runs D, tau, S_x and S_y are then within 0.2% of the largest value of each, B^x within 3% and B^y within 8%, of a second-order run with the same low-order method everywhere, `Godunov` or `minmod`. In these runs 20 to 23% of the cells are flagged at the last step. No suite test sets the parameter to `yes`.
- The new log fields, in a two-level run in which up to 957 covered cells per step fail: evolved plus covered cells equal the count of the code before the change on every step, on one and on two processes. The data files of the suite tests that run on a Mac (17 of the 27 write some) do not change. Nor do their other `RESISTIVE-` lines, apart from the start-up lines with new wording and the two runs of `C1b` that now start. The excision test `BH-EXC` now reads `n_reset_covered`.
- The electron fraction, with the ideal gas law, in short runs of a magnetic rotor (ideal and resistive, second and fourth order, two of them with temperature reconstruction) and of a black hole on two levels with caps (second and fourth order), all on one process: with a fraction of 0.5 the checkpoint equals that of the code before the fix bit for bit. With 0 it now equals the run with 0.5 in every variable except those of the electron fraction; before the fix it did not, in any of the eight cases. With a jump from 0 in the gas to 0.5 in the atmosphere, a resistive fourth-order run again differs in the electron fraction only. An ideal fourth-order run also differs elsewhere, by up to 0.14% of the largest value of each variable; KNOWN-LIMITATIONS-resistive.md, section 6, names the likely cause.
- The reset cell above a cap, in the blast wave with `vw_lim = 1e8` on four processes: the resets of step 4 add an energy of 1.7e8 where the sum was not a number before.
- On one GB200 GPU the short rotor runs give the same picture. In resistive runs (`wenoz` at fourth order, `minmod` and `ppm` at second order) `use_uct = yes` and `no` give the same checkpoint bit for bit, and each equals 0.2.2 with the setting that 0.2.2 accepts. Three ideal runs also equal 0.2.2 bit for bit. At fourth order, a run with an electron fraction of 0 equals the run with 0.5 in every variable except those of the electron fraction, resistive and ideal.
- Not tested: `use_uct` set against `use_ho_fv` on a refined mesh or on several processes, and a run in which a finer level moves while covered cells are clamped.

## 0.2.2 (tag `resistive/v0.2.2`), 2026-12-26

Changes since 0.2.1: 17 AsterX parameters are removed and none is added, the magnetization caps work with the fourth-order option, two faults are fixed, one in the fourth-order implicit step and one in the count that stops a run after repeated failures, and one start-up message and one refusal are new. METHODS-resistive.md is a new file: it describes the implicit solve and the end-of-step repair, two parts that now have fewer settings or none.

Pins: AsterX at the tag, CarpetX `684efae3d` (one commit after `f869a64ce` of 0.2.0) and SpacetimeX `6295b052`, the commit of 0.2.0, which carries this tag too. The tests ran on the code of AsterX `5a9ef239`; the tag differs from it only in release text.

Search your parameter files for the names in the table and delete those lines, or write what the last column says. A parameter file that still sets a removed parameter stops in Cactus at start. The resistive lines that a run needs are `AsterX::use_resistive = yes`, an IMEX integrator such as `ODESolvers::method = "IMEX32L"`, and `AsterX::conductivity_sigma`. A second-order run with Godunov (the default), minmod or monocentral reconstruction also needs `CarpetX::ghost_size = 2` or more. For an accretion flow, also set `AsterX::resistive_sigma_max = 100` and `AsterX::resistive_inv_beta_max = 1000`, the pair that Athena++ uses (README-resistive.md, section "Upgrading from 0.2.1").

### Removed parameters

All of them belong to the thorn AsterX. HOFV is the fourth-order finite-volume option, `AsterX::use_ho_fv = yes`.

| Removed parameter | Old default | What the code does now | What to write in the parameter file instead |
|---|---|---|---|
| `resistive_use_speed_switch` | `no` | All resistive fluxes use light-cone wave speeds, as before by default | Delete the line |
| `resistive_speed_switch_pi0` | `1.0` | Nothing; it shaped the speed switch | Delete the line |
| `resistive_speed_switch_p` | `2.0` | Nothing; it shaped the speed switch | Delete the line |
| `resistive_E_flux_speeds` | `"light_cone"` | The E flux uses light-cone speeds | Delete the line |
| `resistive_repair_mode` | `"final"` | The repair runs at the end of the step, after a regrid and after restriction | Delete the line |
| `resistive_fail_streak_action` | `"abort"` | At `resistive_fail_streak_limit`, which stays, the run always stops with `RESISTIVE-FAIL-STREAK`. The other value, `"relax_E_to_ohm"`, was never implemented | Delete the line |
| `resistive_charge_ejump_trigger` | `no` | A jump in E no longer switches the charge flux to low order. Shock faces and faces whose stencil leaves the box still use the low-order form (HOFV) | Delete the line |
| `resistive_charge_ejump_threshold` | `0.25` | Nothing; it belonged to the trigger above | Delete the line |
| `resistive_stiffness_continuation` | `yes` | The implicit solve always has this fallback, which lowers the stiffness until a solve succeeds and raises it back in steps (METHODS-resistive.md, section 3) | Delete the line |
| `resistive_charge_diag_arrays` | `no` | `resistive_output_projection` also computes `Ediag_fluxdiv` and `Ediag_glm` | `AsterX::resistive_output_projection = yes` if you want the arrays; else delete the line |
| `resistive_stage_diag` | `no` | `debug_mode` also prints the `RESISTIVE-STAGEDIAG` line before each implicit solve | `AsterX::debug_mode = yes` at the start of the run if you want the log line; else delete the line |
| `resistive_upwind_ct_2nd` | `no` | Second-order resistive runs use upwind constrained transport with Godunov, minmod or monocentral reconstruction. Other reconstructions keep flux-CT and print `RESISTIVE-FLUX-CT` | Delete the line. `ReconX::reconstruction_method` decides |
| `resistive_repair_tau_clamp` | `no` | The tau clamp is always on (METHODS-resistive.md, section 7) | Delete the line |
| `hofv_ghost_faceB_pv` | `no` | Resistive HOFV runs always use point values of face B in the physical outer ghost zones. Ideal runs do not | Delete the line |
| `hofv_ghost_conversion` | `"local"` | Resistive HOFV runs always use the one-sided fourth-order conversion in the physical outer ghost zones. Ideal runs do not | Delete the line |
| `hofv_source_quadrature` | `"product"` | Resistive HOFV runs always use the pointwise quadrature. Ideal runs use the product form | Delete the line |
| `metric_interp_order` | `2` | Resistive HOFV runs interpolate the metric at fourth order, all other runs at second order | Delete the line. An ideal run or a second-order run that set `4` has no replacement and goes back to second order |

### Caps at fourth order

- **The magnetization caps work with `AsterX::use_ho_fv = yes`.** 0.2.1 refused a run that set `AsterX::resistive_sigma_max` or `AsterX::resistive_inv_beta_max` at fourth order (`RESISTIVE-REFUSE-CAP-HOFV`). The refusal is gone and nothing replaces it. The caps change the point values at the end of the step, and the repair carries each change over to the cell averages, as it already did for resets and the tau clamp: an average changes by the change d of the centre value plus a 24th of the sum of the three second differences of d (without that term in cells at low order). In our tests the change of the averages agrees with this formula to 4e-16: on one level in the suite's test `C-repair`, and on two levels around an excised hole in every cell that is not covered by a finer level, counting the change in ghost cells beyond a level edge as the code fills it, by interpolation from the coarser level.
- **Fourth-order resistive runs exchange data between levels at higher order.** A flow that needs the caps usually needs mesh refinement too, and at refinement boundaries 0.2.1 fell to about second order. In 0.2.2 the largest error falls at order 3.1 to 4.6 from 64 to 128 cells, depending on the field (test below). The starting magnetic field is what still limits it (KNOWN-LIMITATIONS-resistive.md, section 6). With `AsterX::use_resistive = yes`, `AsterX::use_ho_fv = yes` and more than one level:
  - Fine ghost cells are filled by conservative interpolation of order 5 for cell averages and by Lagrange interpolation of order 5 for point values. Neither has a limiter. For these groups the code sets the operators itself, so `CarpetX::prolongation_type` and `CarpetX::prolongation_order` do not act on them.
  - Coarse point values are no longer replaced by the mean of the fine ones, which is an average and not a point value. The same now holds for the electric field set at the start (`AsterX::Evec`). No row of the acceptance suite exercises that part. The evidence is the smooth wave on two levels described below, run with 32, 64 and 128 cells on a Mac and on a GPU cluster (project test records, not public).
  - The magnetic field in the fine ghost faces is converted to point values, and the edge electric field that the fine level computes there is kept.
  - The levels exchange face averages of the fluxes, so mass, momentum and energy that leave one level arrive in the other.
  - The fields do not depend on how a level is divided into boxes. Printed sums and norms still can, in their last digits, because they are added up box by box. The metric interpolation is of order 4 except in the outermost ghost layer of a box, where it is of order 2. A ghost cell beyond the edge of a finer level can be outermost in one box and not in its neighbour, and the two boxes then recovered different states there. Now all boxes take the state of a box in which the cell is not outermost. This does not raise the order in ghost cells that are outermost in every box. In our tests, runs with the finer level in 1, 2, 8, 16, 32 and 64 boxes, and on one and two processes, give the same fields bit for bit. They were made on CPUs with two levels that do not move. One test is a periodic wave with 1 and 16 boxes for 32 steps. The others are magnetized gas around a hole without spin, with an excised region inside the hole and both caps on, for 5 steps or fewer. There the outer faces were `neumann` or linearly extrapolated, and the finer level lay inside the domain, at one outer face, at two, or in a corner. On a GPU cluster, runs of the hole with 1 and 8 boxes, and on one and four GPUs, give the same fields bit for bit too, for 5 steps with the finer level inside the domain. Not tested: more than two levels, levels that move, a finer level that spans a whole axis between two non-periodic faces, and other outer boundary conditions. In 0.2.1 the dependence appeared only with `AsterX::metric_interp_order = 4`, the order that 0.2.2 always uses in these runs.
  Test: a smooth periodic wave with E and B crossing the edges of a finer level, 32, 64 and 128 cells across the coarse level. From 32 to 64 cells, the error at the end of the run against the exact solution falls at order 4.4 to 4.9 in the mean of every field that is not zero (density, pressure, x- and y-velocity, Bz, Ex and Ey; 4.0 to 4.8 next to the level edges; 4.8 to 5.0 on one level) and at order 3.6 to 4.9 in its largest value. From 64 to 128 cells the orders are 4.3 to 4.8 in the mean, 3.4 to 5.0 next to the level edges and 3.1 to 4.6 in the largest value (4.8 to 5.0 on one level), so next to the edges the error of most fields falls more slowly than at order 4. From the first output to the end of the run, mass and energy change by at most 4e-16 of their totals.
- Not affected, and unchanged bit for bit in our comparison runs: second-order runs with and without the caps, fourth-order runs on one level, and ideal runs. Ideal runs with `use_ho_fv = yes` and mesh refinement keep the behaviour of 0.2.1 at refinement boundaries.

### CarpetX

- With `CarpetX::restrict_during_sync = yes`, the CarpetX default, a sync also replaced covered coarse cells by the mean of the fine ones in groups that carry the tag `restrict="no"`. A sync now leaves those groups alone. Fourth-order resistive runs with mesh refinement rely on this. In all other AsterX runs only one synced group carries the tag, `AsterX::IG`, and our comparison runs did not change. If a thorn of your own syncs a group with `restrict="no"`, its covered coarse cells now keep their own values.

### Fixed

- **Fourth-order runs next to ghost cells that a scheduled routine fills.** With `AsterX::use_ho_fv = yes`, the implicit step solves for point values of E and turns the change back into cell averages. At an outer face with neither a symmetry nor a CarpetX boundary condition, 0.2.0 and 0.2.1 extrapolated that change into the ghost cells. A part of an error of E in the last cell then stayed behind at each stage: about 0.15 of it next to one such face, and 0.3 to 0.4 where two such faces meet. `IMEX42L` and `ARK436L2SA` multiply what stays behind by about conductivity times time step in the next step, so the error grew from step to step and the run stopped. In our test, a charged vortex on 32 x 32 cells, that happened after 3 to 9 steps with `ARK436L2SA` at a product of 94 to 3e3, and after 5 to 11 steps with `IMEX42L` at 312 to 3e3. The code now solves the same stage in the first ghost layer of such a face.
  - Affected: runs with `use_ho_fv = yes`, one of these two integrators, and ghost cells set by a routine of your own. With `IMEX32L` the leftover error grew only slowly, by about the same small amount in each step.
  - Not affected, and unchanged bit for bit: second-order runs, periodic boxes, and boxes with a CarpetX boundary condition on every outer face. If you set boundary conditions per variable (`CarpetX::neumann_x_vars` and similar) and not with `CarpetX::boundary_x`, a face counts as covered only if the list names `AsterX::dEvec_imp_tmp`.
  - With the fix the same test runs all its 16 steps with both integrators at products of 3e3 and 3e4, and the error in the corner cells stays at 3e-8. Numbers: METHODS-resistive.md, section 5.
- **A failing coarse cell under a finer level no longer stops the run.** With mesh refinement, 0.2.1 and earlier also counted failed steps in coarse cells that a finer level covers. The values there are replaced by averages from the finer level, but on the 8th failed step in a row (`AsterX::resistive_fail_streak_limit`) the run stopped with `RESISTIVE-FAIL-STREAK`. In our test, gas falling onto a non-spinning excised black hole on two levels, 0.2.1 stopped at step 8 because of two covered coarse cells at the edge of the excised region, while no cell on the finer level failed. The code no longer counts covered cells.
  - Not affected, and unchanged bit for bit: runs on one level. On refined grids only the counter `AsterX::resistive_fail_streak` in covered cells changes, and with it whether the run stops there. A cell that no finer level covers still stops the run, on every level.
  - The totals in the log still include covered cells (KNOWN-LIMITATIONS-resistive.md, "With mesh refinement, some logged totals include covered cells").

### New start-up message

- A resistive run with both caps off prints `RESISTIVE-NOTE-CAPS-OFF` once at the start. The message names `AsterX::resistive_sigma_max = 100` and `AsterX::resistive_inv_beta_max = 1000` and points to the section "Caps" of README-resistive.md, which says which runs need them. It is a message only; results do not change.

### New refusal

- A resistive run in which an MPI process owns no grid box stops with `RESISTIVE-REFUSE-EMPTY-RANK`, and the message names the process. In 0.2.1 a new run of this kind, or a restart with `Cactus::recovery_mode = "relaxed"`, stopped at the start with `Grid array "ASTERX::resistive_nflag_stage" has 1 nans on time level 0`. A restart with `"strict"` went on, and so did a run with `CarpetX::poison_undefined_arrays = no`; both are now refused too. Ideal runs are not checked.

### Deprecated

- `AsterX::resistive_charge_mode = "evolved"` is deprecated and is planned for removal in 0.3, together with its damping constant `AsterX::resistive_glm_kappa`. The mode still works, but the results of a run that uses it can differ from 0.2.1:
  - At second order with Godunov, minmod or monocentral reconstruction it now takes upwind constrained transport, and the tau clamp is always on, as in the default mode ("What changes for a run on the old defaults" below).
  - At fourth order it takes the fourth-order forms that every resistive HOFV run now uses. For this mode they include one more, a correction of the metric source of `psi_E` in the equation for E, which 0.2.1 applied only with `hofv_source_quadrature = "pointwise"`.
  - The trigger that switched the charge flux to low order at a jump in E is gone (`resistive_charge_ejump_trigger`, off by default).

  Use the default, `"derived"`, in new parameter files. In our comparison runs of an accreting spinning black hole (conductivity 1e3 and 1e2, 256 cells per level, to 100 M) the electric field, the charge and the horizon rates of the two modes agreed within the limits set before the runs.

### What changes for a run on the old defaults

- A second-order resistive run with Godunov (the default), minmod or monocentral reconstruction takes the electric field on the cell edges from upwind constrained transport. In 0.2.1 it took the plain average of the face fluxes (flux-CT) unless `resistive_upwind_ct_2nd = yes` was set, so the magnetic field, and with it the whole solution, differs from 0.2.1 on the same file. For a file that already set it to `yes`, nothing changes here. The run needs at least 2 ghost zones and stops with `RESISTIVE-REFUSE-UPWIND-CT-2ND-GHOSTS` if it has fewer.
- The end-of-step repair raises the energy tau of a dense cell whose energy is too low, where it used to reset the cell to the atmosphere. The reset stays the fallback. Results change only in runs in which such a cell appears. Every resistive run prints one `RESISTIVE-TAU-CLAMP` line per step.
- A resistive HOFV run uses point values of face B and one-sided conversions in the physical outer ghost zones, pointwise sources and fourth-order metric interpolation. Start-up prints `RESISTIVE-HOFV active`. The metric in the Lorenz gauge and in the initial-data check stays at second order. Runs with `use_ho_fv = no` are not touched: they keep the second-order metric interpolation and the product form of the sources, the defaults of 0.2.1.

The other removals do not change the results of a run on the old defaults. Ideal runs on the old defaults do not change.

### Tests

- All 49 active tests of the suite were run: 27 on a Mac and 29 on a GPU cluster build, seven of them on both. 48 pass. The other one, `G4-S-ghost`, meets its limits on the GPU build but fails there for the same reason as in 0.2.0: its comparison of one and eight ranks was not run.
- One test is new, `G4-S-ghost-stiff`, for the fault of the fourth-order implicit step; 0.2.1 fails it. The Schwarzschild excision test gained two runs for the failing cells under a finer level; 0.2.1 fails both. That test and the repair test gained one run each for the caps at fourth order; 0.2.1 refuses both. The test of the speed switch is archived with the switch.
- Not tested: the change for covered cells on several GPUs or in a long run, and the recommended caps of 100 and 1000 beyond 50 M.

## 0.2.1 (tag `resistive/v0.2.1`), 2026-12-25

Changes since 0.2.0: one new option in AsterX, off by default. With the option off, results do not change. Pins: AsterX at the tag, CarpetX `f869a64ce` and SpacetimeX `6295b052`, the commits of 0.2.0, which carry both tags. The tests ran on the code of AsterX `73368fed`; the tag differs from it only in release text.

### Added

- `AsterX::resistive_repair_tau_clamp` (default `no`), the tau clamp. At the end of each step the repair recovers the fluid state of the flagged and failed cells again, and resets a cell that still fails to the atmosphere. One cause of a failure in a dense cell is an energy too low for its mass, momentum, E and B. With the option on, such a cell keeps mass, momentum, E and B, and its conserved energy tau is raised to just above the smallest admissible value. The margin is the internal energy of the atmosphere pressure, or 1e-12 of the sum of the smallest admissible fluid energy, sqrt(D^2 + S_f^2), and the electromagnetic energy if that is larger. If the recovery still fails, the cell takes the reset as before. Vacuum cells always take the reset. The option also acts with `AsterX::use_ho_fv = yes`.
  - When to switch it on: in a black-hole run with excision that stops with `RESISTIVE-FAIL-STREAK`. The option can be changed at a restart, so the run can continue from its last checkpoint. Leave it off otherwise.
  - What it costs: the added energy is fluid energy that the equations do not give. In the first torus run it was tested on (spin 0.9375, conductivity 1e4, speed switch on, stopped at 243.0 M without the option), the run went from 200 M to 400 M with no reset. The clamp added 5e-7 of the domain's energy in two cells inside the horizon and did not act after 299 M. KNOWN-LIMITATIONS-resistive.md, section 5, gives the limits.
  - Log lines: every step prints `RESISTIVE-TAU-CLAMP` with the number of clamped cells (`n_clamp`), the energy added (`dT`), the failed dense cells left to the reset (`n_left`; a cell whose energy is not finite is reset without being counted), the totals since the start or restart (`cum_clamp`, `cum_dT`), the largest and smallest coordinate radius of the clamped cells (`r_max`, `r_min`; -1 if there are none) and the energy added by clamp and magnetization cap together (`dT_clamp_cap`). A step that clamps also prints one of the cells in `RESISTIVE-TAU-CLAMP-CELL`. As in `RESISTIVE-REPAIR`, the counts and energies include coarse cells that lie under a finer level. With `AsterX::use_ho_fv = yes` the energies are sums of point values; the change of the cell averages differs from them by 1/24 of the cell's change for each neighbour that differs from the cell in its use of the shock fallback.
  - `RESISTIVE-REFUSE-TAU-CLAMP-MODE` refuses the option with `AsterX::resistive_repair_mode = "all"`, which resets a failed cell before the clamp runs.

### Tests

- The 25 active tests of the suite's quick group were run again on a Mac and all pass. The repair test and the refusal test gained three runs for the option; no test was added. The repair test was also run on a GPU build of this code and passes. The other 24 active tests were not run again. README-resistive.md, section "Status and evidence", gives the comparisons with 0.2.0 and with the earlier test build.
- The two archived tests that had not finished when 0.2.0 was released, the Balsara 5 shock tube and a convergence study of a vortex, both pass on the 0.2.0 code. Of the 14 archived tests 13 now pass; the one that fails is the comparison of compiled code described under 0.2.0.

### Known limits

- Keep `AsterX::resistive_use_speed_switch` off, its default, in black-hole accretion runs: the tau clamp does not make it safe. With both on, a magnetically arrested torus run was stopped at 34 M, because the clamp acted on every step in cold disk cells at radius 11.5 to 13.4, far outside the horizon.
- With the switch off and the clamp on, the same torus ran its planned 1,000 M with no reset after the first step. The clamp still acts at the excision edge, and the magnetic flux on the horizon, averaged over the run, is lower than in an ideal-MHD run of the same torus with another code; KNOWN-LIMITATIONS-resistive.md, section 5, gives the numbers.

## 0.2.0 (tag `resistive/v0.2.0`), 2026-12-23

Changes since 0.1.0. Pins: AsterX at the tag, CarpetX `f869a64ce` and SpacetimeX `6295b052`. The tests ran on AsterX `822a6a48`, CarpetX `23c728657` and SpacetimeX `173f809e`, and the Mac build differs from these only in documentation, one comment and test files. The AsterX tag differs from its tested commit in documentation and in one thornlist line (it adds `CarpetX/TestODESolversIMEX` to `scripts/asterx.th`), the CarpetX tag only in README files, and the SpacetimeX tag holds the same files. After the release, `resistive/stable` (then `resistive/v1`) of AsterX and CarpetX moves to the release commits, and development continues on `resistive/next`. All new parameters default to their 0.1.0 behaviour. The fixes marked "also ideal" below reach runs without resistive mode. Apart from the opt-in fourth-order settings below, the evolved charge mode is unchanged.

The acceptance suite has 63 tests: 49 active and 14 archived. The 49 are the 40 tests of 0.1.0 and 9 new ones for fourth order. 48 pass, 27 on a GPU cluster build and 24 on a Mac (Apple silicon), with three tests passing on both. One fourth-order test fails: it meets its convergence limits on the GPU build, but its comparison of one and eight ranks was not run there; on the Mac build the two agree exactly. README-resistive.md, section "Acceptance suite", gives the details. Result of the 14 archived tests on the 0.2.0 code: 11 pass, 1 fails and 2 had not finished at the release. The one that fails compares the compiled code of ideal-mode routines with 0.1.0 and reports the rewrite of the source-term file; the owner accepted that result.

### Added

- Fourth-order IMEX integrator `ODESolvers::method = "ARK436L2SA"` (Kennedy & Carpenter ARK4(3)6L[2]SA, 6 stages, explicit stage 0, stiffly accurate implicit part) in CarpetX `ODESolvers`, admitted by AsterX resistive mode with GLM damping bounds (warn 3.40, refuse 4.20). `IMEX32L` remains recommended for second-order runs and `IMEX42L` stays available through 0.x.
- Opt-in fourth-order resistive HOFV upgrades:
  - `AsterX::metric_interp_order = 4` (default `2`): fourth-order vertex-to-cell, vertex-to-face and vertex-to-edge metric interpolation, with or without `use_ho_fv` and `use_resistive`; the Lorenz-gauge metric and the initial-data check stay second order (prints `RESISTIVE-WARN-METRIC-PARTIAL` at start-up).
  - `AsterX::hofv_source_quadrature = "pointwise"` (default `"product"`): split pointwise HOFV source quadrature and the fourth-order correction of the charge-cleaning (GLM) source (refused when `use_ho_fv = no`).
  - `AsterX::hofv_ghost_faceB_pv = yes` and `AsterX::hofv_ghost_conversion = "onesided"` (defaults `no` and `"local"`): one-sided fourth-order physical outer ghost stencils with single-owner inter-box boundary synchronization (`AsterX_SyncPhysicaldB`).
  - `AsterX::resistive_stage_diag` (default `no`): per-stage implicit solve diagnostic hook.
- Opt-in `ODESolvers::imex_stage_base_poststep = "light"` (default `"full"`) in CarpetX `ODESolvers`, with matching AsterX `ODESolvers_PreImplicitStep` hooks, for Cowling and other fixed-spacetime runs only. Evolving spacetimes (`Z4cow`, `Z4c`) must use `"full"`.

### Changed

- Generalized explicit-stage-0 handling (`explicit_stiff_stage0`) from `IMEX42L`-only to `ODESolvers_IMEXImplicitDiagonal(0) == 0`, so `ARK436L2SA` shares the stage-0 admissibility check and frozen-velocity fallback field.
- Updated `AsterX_Resistive_RepairCells` (`resistive_repair.cxx`) so atmosphere cells below the density cut (`D <= sqrt(g) * rho_cut`) no longer increment `resistive_fail_streak` from an implicit stage flag (matching the documented atmosphere rule; applies to `ARK436L2SA` stage 1 and `IMEX32L` stage 0).
- AsterX asks CarpetX for the headers it includes, so the build no longer needs `-I<Cactus>/arrangements/CarpetX/CarpetX/src`.
- `ODESolvers::imex_stage_base_poststep = "light"` with an active Z4cow is refused at start-up (`RESISTIVE-REFUSE-LIGHT-Z4COW`). It used to stop in the first step.
- CarpetX rejects settings that never worked: the parameters `out_openpmd_2d_vars`, `out_openpmd_2d_every`, `out_silo_2d_vars`, `out_silo_2d_every` and `rechop_on_recovery`, which no code read, and the `prolongation_type` values `poly-cons3lfb-hermite` and `poly-eno3lfb-hermite`, which stopped the driver. Remove them from old parameter files (also ideal).
- Silo checkpoints (CarpetX, also ideal): a Silo checkpoint, or a recovery from one, stops with a message if a checkpointed group has more than one time level, which Silo files cannot hold. AsterX has such groups, so AsterX runs cannot use Silo checkpoints; before, the same run stopped on an assertion in the Silo writer. Where the checkpoint is written, it and the recovery warn that Silo files leave out grid scalars and grid arrays. With subcycling, a Silo checkpoint waits until all levels are aligned. Use openPMD for checkpoints.

### Fixed

- Growth of the vector potential in periodic boxes on GPUs (CarpetX, also ideal). A ghost point on a periodic boundary plane that is also outside the domain in a second direction could take its value from either stored copy of the boundary point, depending on the order of the GPU threads. With the generalized Lorenz gauge this made A and Ψ grow from rounding errors until B was lost. Such a ghost point now always takes the copy on its own side. In a forced reproduction on a CPU (oblique charged wave, 32 cells, conductivity 1e8) A grew by 4.7% per step and the run stopped at step 1065; with the fix it does not grow in 1500 steps. On CPUs the fix changes the ideal output of a periodic run at rounding level: the suite's Alfvén-wave run differs from 0.1.0 by at most 5.3e-15. The ghost fill of a periodic domain now takes 2, 4 or 8 passes for face-, edge- and vertex-centred fields. New CarpetX tests: `TestSymmetries/periodic_jump` and `periodic_jump_boxes`.
- `IMEX42L` and `ARK436L2SA` with `use_ho_fv = yes` at high conductivity. The stage solve works on point values of E, and the part of the cell average that the conversion to point values leaves out was never relaxed. It grew without bound once σ times the time step was about 1e3 or more. That part now takes the linear part of the same implicit solve, the explicit first stage has the matching source, and `Ediag` and `QJoule` include its current. `IMEX32L` and second-order runs are unchanged.
- NaN in the resistive flux near a black-hole horizon. The velocity limiter computed W from the velocity and the metric at the face, which fails where that metric gives a speed above 1. It now starts from W v of the cell (`zvec`).
- `AsterX::metric_interp_order = 4` next to a puncture or inside a horizon. The 4-point interpolation can return a metric that is not positive definite. Such a point now uses the 2-point mean, and the source terms use second-order gradients and the 2-point extrinsic curvature there. AsterAnalysis now uses the same metric as the evolution when this parameter is 4.
- `AsterX::hydro_correction_order` with too few ghost zones read outside the array. It now stops the run at the first flux computation with a message (also ideal). The correction needs (order - 2)/2 ghost zones more than the reconstruction, for example 3 with minmod and 4 with PPM at order 4. With `use_ho_fv = yes`, which does not use the parameter, it no longer widens the flux loops.
- `magnetic_energy`, the Poynting flux outputs of AsterAnalysis and `b2small` used the ideal electric field in resistive runs. The AsterAnalysis outputs now use `AsterX::Ediag`, the electric field of Ohm's law, where the lapse times `conductivity_sigma` times the time step is at least 1, and the evolved `AsterX::Evec` elsewhere. `b2small` uses `Evec`. Ideal output is unchanged.
- `AsterX::resistive_stage_diag` counted cells as inadmissible that the solve accepts, and counted excised cells.
- `AsterX_Prim2Con_Initial` declares the ghost layer of the metric that it reads (also ideal; no change to results).
- CarpetX, with subcycling (also ideal): a run that starts at a nonzero `Cactus::cctk_initial_time` keeps it in the first step.
- Checkpoints of subcycled runs between aligned iterations (CarpetX, also ideal). An earlier merge had dropped the code for them, so a checkpoint written while the refinement levels were at different times recovered without a message and gave wrong results. Such a checkpoint again holds the iteration of each level and the time interpolation data at fine boundaries. Every openPMD checkpoint, with or without subcycling, now holds all time levels of each group and not only the current one, so checkpoints of groups with several time levels are larger; a checkpoint from 0.1.0 or earlier still recovers, with a warning for each missing time level. In tests the recovered run equals the uninterrupted run bit for bit (2 and 3 levels; RK4, SSPRK3, `IMEX32L`, `IMEX42L`; 1 and 2 ranks). With 4 levels, three of four cases were bit-identical and one differed by 2e-22 in boundary ghost points at one iteration. Three cases wait for a later iteration: a run that refluxes waits until all levels are aligned, a run with Silo checkpoints does too (AsterX itself cannot write Silo checkpoints), and any run waits while the levels are at three or more different times. A run that ends while it waits writes no final checkpoint and says so. Recovery stops at a checkpoint that it cannot continue from.
- Subcycling with a refined level at a periodic boundary (CarpetX, also ideal). The data for time interpolation at the fine boundary were collected without the periodic images, so the ghost points of the fine level beyond the boundary were never set and the run stopped at once with a NaN, infinity or poison value in them. They now include the images, also in checkpoints. In tests a run with the refined box across the boundary equals the same run shifted by half a domain to 3e-14.
- Restriction at a periodic boundary (CarpetX, also ideal, with or without subcycling). Where a refined level ended exactly on a periodic boundary, restriction set the coarse boundary points on that side only. Their copies on the opposite side kept their own values, the two drifted apart, and the coarse level next to the boundary was wrong (by 0.5 after 2 steps of a wave of amplitude 1 in a test). After restriction, a copy that is not under the finer level now takes the restricted value of its image, for vertex-, edge- and face-centred variables. In tests such runs agree with the same run shifted by half a domain to 3e-14, and runs whose refined level is away from the boundary, or covers the same boundary points on both sides of it, are byte-identical to before. A field that is not periodic loses its jump at the copied points (see the known limits).
- With subcycling, an interpolation whose points lie on refinement levels at different times stops the run (CarpetX, also ideal). It used to mix data from different times without a message. Interpolate at iterations at which all levels are aligned.
- Prolongation next to a periodic boundary (CarpetX, also ideal). Where a refined region touched one side of a periodic boundary, a fine point on the boundary took its value from either stored copy of the coarse boundary point, on GPUs depending on the order of the threads. Prolongation, regridding and a new refined level now take the copy on the point's own side, as SYNC does. New CarpetX tests: `TestSymmetries/periodic_prolong_face` and `periodic_prolong_corner`.
- CarpetX `loop_mixpn_device` visited some faces twice on tiled boxes, and two threads could update the same flux. With `hydro_correction_order` 4 or 6 and `use_pplim = yes`, ideal results changed from run to run.
- Z4c stopped at start-up with its default `calc_ADMRHS_vars = yes` because three ADMBaseX groups had no storage (SpacetimeX). PoissonX had the same defect for one variable. That variable was also declared as a real number while the schedule reads it as an integer, so the initial guess was never set and the example stopped at its first synchronisation. Both are fixed and `poissonx.par` runs to completion.
- The CarpetX test thorns `TestSubcyclingMC` and `TestSubcyclingMC2` compile again. TwoPuncturesX wrote `puncture_u` without storage and stopped at start-up with `keep_u_around = no` (SpacetimeX).
- `carpetx.th` lists `TestODESolversIMEX`, and `spacetimex.th` lists Z4cow.

### Known limits

- See KNOWN-LIMITATIONS-resistive.md for the limits of 0.2.0, and its section 7 for limits of 0.1.0 and earlier that this release removes. `AsterX::resistive_use_speed_switch` stays off by default: with it on, long black-hole torus runs stopped (section 5 there). 0.2.1 adds the tau clamp but does not change the switch (see 0.2.1, "Known limits").

## 0.1.0 (tag `resistive/v0.1.0`), 2026-12-21

Changes since 0.0.1. Pins: AsterX `fe9d7afc`, CarpetX `9433113c` and SpacetimeX `00ca4279`. CarpetX `9433113c` has the code of the 0.0.1 pin `80388943`; the two differ only in a README file. SpacetimeX `00ca4279` is on branch `resistive/next` of the SpacetimeX fork, which carries the Z4cow thorn. After the release, AsterX `resistive/stable` (then `resistive/v1`) moves to the release commit, and development continues on `resistive/next`.

The acceptance suite has 40 tests: 33 kept from 0.0.1 and 7 new. Of the other 16 tests of the 0.0.1 suite, 14 were retired from the active table, with their files kept, and 2 start-up refusal tests became runs of a kept test. All 40 pass at the AsterX and CarpetX pins above. The one test that uses Z4cow, a magnetized star with an evolving spacetime, ran at SpacetimeX `00ca4279`. 36 passed on a CPU cluster build and, where the test needs one, a GPU cluster build. The other 4 have their CPU evidence from a Mac (Apple silicon) run: the comparisons of ideal-mode output and of the schedule tree with the code from before resistive mode, a CarpetX presync validity check on ideal and resistive schedules, and a frozen-evolution test of the implicit integrators. The ideal-mode output comparison also passes on the GPU build.

Outside the suite, excision ran for 10 steps on a 2-level Kerr-Schild M87 setup in ideal, `derived` and `evolved` modes. Second-order upwind constrained transport ran on the same setup on CPU, and for 320 steps on an 8-level Kerr-Schild M87 setup on CUDA GPUs with `divB h/B* <= 4.0e-14`; its 95 standalone unit tests pass. Fourth-order `use_ho_fv = yes` with excision was not run. The detailed results of these runs are in this file as of AsterX `fe9d7afc`.

### Added

- Checks for runs with more than one refinement level and no subcycling. The two refusals act at start-up and during the run.
  - `RESISTIVE-REFUSE-AMR-REFLUX` refuses `CarpetX::do_reflux = yes`. That is the CarpetX default, so a refined resistive run must now set `CarpetX::do_reflux = no`. On 0.0.1 such a run stopped at iteration 1 inside CarpetX.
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

  The published resistive Balsara 1 file with 50 cells and `IMEX42L` (conductivity 1e6) stopped at iteration 4 on 0.0.1 and now runs to the final time with every counter at zero. A magnetized star with Z4cow at conductivity 1e6 stopped at iteration 5 and now runs 800 steps. `IMEX32L` and the ideal integrators do not use the new code.
- Checkpoint recovery of a refined run with `CarpetX::restrict_during_sync = no` stopped in CarpetX on `ASTERX::resistive_step_flagged`, which a checkpoint does not store. Recovery now resets it and the conduction-current accumulator before the first step.
- The warning from `AsterX_CheckRedundantReflux` and the description of `AsterX::restrict_fluxes` wrongly said that `CarpetX::do_reflux` is off by default or has no effect without subcycling. Both are corrected. The warning also reaches ideal runs: an ideal refined run without subcycling must set `CarpetX::do_reflux = no` too, or it still stops at iteration 1 in CarpetX.
- SpacetimeX `00ca4279`: on a CUDA build the magnetized-star run with Z4cow stopped at start-up (CUDA error 715), because `Z4cow/src/initial2.cxx` chose the finite-difference order through a host function pointer called inside a GPU kernel. The order is now a template parameter. CPU results are unchanged on the measured fields, with one exception: on one CPU machine, two components of the initial conformal connection differ by at most 4 units in the last place, on values near 1e-16.

### Known limits

- See KNOWN-LIMITATIONS-resistive.md for the limits of 0.1.0, and its section 8 for limits of 0.0.1 that this release removes.

## 0.0.1 (tag `resistive/v0.0.1`), 2026-12-18

The first public release of resistive mode. Pins: AsterX `d3d27309` and CarpetX `80388943`, both on branch `resistive/stable` (then `resistive/v1`). The acceptance suite (49 tests, 85 checks in all) passed on CPU and GPU builds at these pins.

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

## 0.0 (internal, not published)

An internal release without the magnetization cap. On the public branch it corresponds to AsterX `28862cd2` with CarpetX `117a62d2`, which differ from it only in comments and in 14 description strings in AsterX `param.ccl` and `schedule.ccl`. The two further acceptance tests described in the README ran on the internal release.
