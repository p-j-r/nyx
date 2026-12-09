---
type: reference
status: active
crate: nyx-dfs
owned_files:
  - crates/nyx-dfs/src
do_not_touch:
  - crates/nyx-sms/src
  - crates/nyx-ems/src
tests:
  - cargo test --release -p nyx-dfs --locked --test contracts --test vvuq_closed_forms --test open_boundaries_ie --test conduction_adjoint --test heat_bdf2_order
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0025-physics-trait.md
  - ../decisions/0128-native-mixed-pml.md
---
# Diffusion Physics: Electrostatics, Heat, Magnetostatics & BEM (`nyx-dfs`)

## Entry Points
- Studies: `crates/nyx-dfs/src/{electro,heat,conduction,magneto,planar_bem,ac_loss,sensitivity}.rs`
- Shared mixed assembly & entry: `crates/nyx-dfs/src/{common,problem,lib}.rs`

## Invariants
- Exact 3-tier open boundaries (`planar_bem`, asymptotic `far_field` Robin on `electrostatic`/`heat_stationary`/`magnetostatic`, and native mixed `infinite_element`, rejected on parabolic `heat_transient`).
- Mesh-free `planar_bem` / `planar_stream` consumes `Ctx::planar_model` (`femcore::planar::{PlanarModel, LayeredStack, StaticGreenTable, wilton}`) with zero 3D tetrahedra, arbitrary $M$-layer dielectric stacks, optional grounded PEC box wall panels (`bottom_pec`, `top_pec`, `side_walls_pec`), shared Wilton-Ma analytical triangle integrals, and closed-form Hankel-Sommerfeld static images (zero 2D Ewald sums or complex-plane root bracketing).
- Multi-RHS single-factorization capacitance (`electro`), BDF2 adaptive time-stepping & exact Newton $T^4$ radiation (`heat`), and 3-formulation gauge-stabilized `magnetostatic`.

## Known Limits
- `HMatrix2d::apply` acceleration and zero-tet worker snapshot serialization for planar models remain active Phase 2 targets while volumetric fallback compatibility is retained when pre-built 3D meshes are attached.
