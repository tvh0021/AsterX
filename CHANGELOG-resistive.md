# Changelog

Changes to resistive mode in AsterX, newest first. Version numbers are tags on the `resistive/v1` branch of the AsterX and CarpetX repositories. Known limits are in KNOWN-LIMITATIONS-resistive.md.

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
- A magnetization cap in the end-of-step repair, with the settings `AsterX::resistive_sigma_max` and `AsterX::resistive_inv_beta_max`. Both default to `1e100`, which keeps the cap off. With the cap off, the Balsara 1 output is byte-identical to that of the code without the cap. Turning the cap on together with the fourth-order option is refused with the tag `RESISTIVE-REFUSE-CAP-HOFV`.
- Start-up checks that stop a run with a `RESISTIVE-REFUSE-` tag when a setting is not supported.

### Changed

- CarpetX: prolongation refills ghost cells across periodic faces in refined runs with periodic boundaries. This reaches runs without resistive mode.
- CarpetX: a run that starts at a nonzero initial time starts there, not at zero. This reaches runs without resistive mode.
- ODESolvers: the ODE solve skips groups without storage, and the implicit increment subtracts before it scales. This changes round-off in runs with an implicit method.
- AsterX: the resistive source folder is built in every build, and some schedule clauses name resistive groups in every run.

### Fixed

- CarpetX: SYNC and prolongation give each point shared by two boxes one value, the copy held by the lowest-numbered box. Copies on the two sides of a periodic boundary are the exception (see below). This covers vertex-, edge- and face-centred variables. Before this, a rounding difference between the copies survived every sync and could grow, for example through a Lorenz-gauge vector potential. The change reaches every CarpetX user with vertex-, edge- or face-centred variables, not only resistive runs:
  - runs with more than one box on a level change wherever the two copies of a shared point still differ when SYNC runs, whatever the size of the difference: one refined test differs from the build before the fix by 1.0e-9 in B; in another, restriction had already made the copies equal and the output was identical;
  - on a periodic grid the two copies of a point on the periodic boundary are not merged, so a field with a deliberate jump across it, such as a vector potential with a linear part for a mean field, keeps the jump through SYNC. Vertex-, edge- and face-centred variables on a periodic grid need two extra ghost exchanges per SYNC for this;
  - cell-centred variables are unaffected;
  - `SyncGroupsByDirIGhostOnly` gives shared points one value too. "Ghost only" means it does not prolongate or restrict: it fills ghost points from neighbouring boxes and across periodic faces, and now also gives each shared point one value. AsterX calls it in several places.
- PDESolvers: the two syncs it uses to classify and number grid points fill ghost points only, as before. Without this, the new SYNC would have merged the two copies of a shared point into one unknown.
- AsterX: the ghost exchange after restriction from aligned children does the same, so two boxes use one restricted flux on a face they share.
- Two resistive log counters are reset after a checkpoint recovery.

### Known limits

- See KNOWN-LIMITATIONS-resistive.md. In particular, the build needs an extra include path, and a large conductivity does not reproduce the ideal Balsara 1 result.
- PDESolvers: a SYNC in a solver's residual or Jacobian routine now gives each shared point one value, but the Jacobian still treats each copy of a shared point as its own unknown. For the copy that the SYNC overwrites, the Jacobian therefore no longer matches the residual. In tests, a linear Poisson problem still converged in one step. A nonlinear problem converged, but the copies of a shared point kept the difference they started with. A periodic problem whose source differs between the two copies of the seam stalled in an earlier version of this change that also merged the seam copies; the released change leaves them apart, and that case has not been rerun. The acceptance suite does not build PDESolvers.

## 1.0 (internal, not published)

An internal release without the magnetization cap. On the public branch it corresponds to the AsterX commit `28862cd2` with CarpetX `117a62d2`. These differ from the internal release only in comments and in 14 description strings in AsterX `param.ccl` and `schedule.ccl`; no statement, parameter, default or allowed range differs. The two further acceptance tests described in the README ran on the internal release.
