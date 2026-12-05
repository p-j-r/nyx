---
type: reference
status: active
crate: nyx-ems
owned_files:
  - crates/nyx-ems/src/nonlinear.rs
  - crates/nyx-ems/src/heat_source.rs
  - crates/nyx-ems/src/optical.rs
do_not_touch:
  - crates/nyx-dfs/src
tests:
  - cargo test --release -p nyx-ems --locked --test fr41_nonlinear --test nonlinear_adjoints --test sheet2d_graphene
decisions:
  - ../decisions/0025-physics-trait.md
---
# Nonlinear Optics ($\chi^{(2)}/\chi^{(3)}$) & Zero-Thickness 2D Sheets (`nyx-ems`)

## Entry Points
- `crates/nyx-ems/src/{nonlinear,heat_source,optical,ibc}.rs`

## Invariants
- `nonlinear_driven` & `nonlinear_modes` solve harmonic-balance $\chi^{(2)}$ (SHG/SFG/DFG/OPA + QPM) and $\chi^{(3)}$ (Kerr/XPM/TPA/FCA) with Wirtinger Newton + Keller arclength continuation.
- `sheet_2d` models zero-thickness surface conductivity tensors (Kubo graphene, Drude-Lorentz poles, voltage gating) variatonally with zero auxiliary DOFs.
- `heat_source` exports exact volumetric + IBC + `sheet_2d` dissipated optical heat for coupled thermal runs.
