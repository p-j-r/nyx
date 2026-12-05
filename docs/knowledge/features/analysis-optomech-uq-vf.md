---
type: reference
status: active
crate: nyx-analysis
owned_files:
  - crates/nyx-analysis/src/lib.rs
  - crates/nyx-analysis/src/optomechanics.rs
  - crates/nyx-analysis/src/thermo_optic.rs
  - crates/nyx-analysis/src/mode_volume.rs
  - crates/nyx-analysis/src/polarization.rs
  - crates/nyx-analysis/src/modes.rs
  - crates/nyx-analysis/src/samples.rs
  - crates/nyx-analysis/src/farfield.rs
  - crates/nyx-analysis/src/beam.rs
  - crates/nyx-analysis/src/figure.rs
  - crates/nyx-analysis/src/modeview.rs
  - crates/nyx-analysis/src/view3d.rs
  - crates/nyx-analysis/src/raster.rs
  - crates/nyx-analysis/src/canvas.rs
  - crates/nyx-analysis/src/section.rs
  - crates/nyx-analysis/src/uq.rs
  - crates/nyx-analysis/src/uq_core.rs
  - crates/nyx-analysis/src/pce.rs
  - crates/nyx-analysis/src/macromodel.rs
  - crates/nyx-analysis/src/passivity.rs
do_not_touch:
  - crates/app/src
tests:
  - cargo test --release -p nyx-analysis --locked --test brillouin_optomechanics --test figure3d --test farfield_nffft --test macromodel_vf --test pce_sobol --test uq_cqed
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0010-golden-and-vvuq-oracles.md
  - ../decisions/0026-workspace-layering.md
---
# Optomechanics, Polarization, NFFFT, UQ, Vector Fitting & Figures (`nyx-analysis`)

## Entry Points
- `crates/nyx-analysis/src/{optomechanics,thermo_optic,mode_volume,polarization,modes,samples,farfield,beam}.rs`
- Figures: `crates/nyx-analysis/src/{figure,modeview,view3d,raster,canvas,section}.rs`
- UQ & macromodels: `crates/nyx-analysis/src/{uq,uq_core,pce,macromodel,passivity}.rs`

## Invariants
- SBS gain uses the exact `4.0` prefactor with complex traveling-wave strain, `$m_p - m_s = M$` cylindrical phase-matching, and explicit `stokes_slot` checks for non-reciprocal permittivity; `optical_mode`/`stokes_mode`/`mechanical_mode` are 1-based (`0` rejected) while `*_mode_index` are 0-based, `scan_modes: true` scans non-rigid modes (`> 1 kHz`).
- `thermo_optic` (`dn_eff/dT`, `gamma`, `n_g`, `d_lambda/dT`), `mode_volume` (`v_eff_m3`, `v_eff_lambda_n3`, `localisation_fraction`), `farfield` cavity `Q_rad_flux`, and `polarization` `axisymmetric_class` provide direct photonic mode metrics.
- Figures render un-averaged P2 `P2_SUBTETS` dielectric field jumps and Bloch unit-cell phase tiling deterministically.
- UQ separates epistemic bounds from aleatoric PCE/Sobol variance (`Q^2_LOO` refusal on resonant spikes); Vector Fitting checks KYP/Hamiltonian passivity + SPICE MNA parity.
