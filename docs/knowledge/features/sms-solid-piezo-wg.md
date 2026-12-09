---
type: reference
status: active
crate: nyx-sms
owned_files:
  - crates/nyx-sms/src
do_not_touch:
  - crates/nyx-dfs/src
  - crates/nyx-ems/src
tests:
  - cargo test --release -p nyx-sms --locked --test contracts --test vvuq_closed_forms --test mixed_pml_and_ie --test piezo_adjoints --test prestressed_modal --test finite_guard
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0025-physics-trait.md
  - ../decisions/0128-native-mixed-pml.md
---
# Solid Mechanics, Elastodynamic Waves & Piezoelectrics (`nyx-sms`)

## Entry Points
- Studies: `crates/nyx-sms/src/{solid,pml,lrb,floquet,cross_section,axisym,waveguide}.rs`
- Coupled piezo & sensitivities: `crates/nyx-sms/src/{piezo,piezo_asm,piezo_mat,piezo_driven,dwr,sensitivity,problem,lib}.rs`

## Invariants
- Voigt order `(x, z, y)` via `femcore::section`; M-PML / adiabatic stabilization against backward-wave instability; honest signed `Q` without `f.im.abs()` masking; outer PML wall Dirichlet clamping by default.
- Supports `damping` (`auto`, `perturbative`, `full`, `off`), `min_freq_hz`, `symmetry` mirror planes (`even`/`odd`), and `solver` (`auto`, `amg_lobpcg`, `mixed_fp32`).
- Coupled piezoelectric saddle-point systems use symmetric Ruiz equilibration + `PiezoSchurPc`; `Study::Driven` supports `sweep_mode` (`"auto"`, `"prom"`, `"adaptive_aaa"`, `"uniform"`) and `aaa_tol` (`femcore::linalg::aaa`).

## Known Limits
- `solid.rs`, `pml.rs`, and `piezo_asm.rs` use parallel static-pattern CSR assembly and `DomainTable` (`waveguide.rs` static-pattern migration remains optional).
- Axisymmetric `|m| == 1` axis regularity `u_r + i*m*u_theta = 0` (`axisym.rs`, R6a) remains open.
