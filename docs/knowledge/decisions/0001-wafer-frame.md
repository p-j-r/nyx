---
type: decision
id: "0001"
status: active
owned_files:
  - crates/femcore/src/section.rs
  - crates/geom/src/scene.rs
supersedes:
  - ../../history/adr/INDEX.md
---
# 0001: Single Public Wafer Frame and `+y` Propagation

## Decision
Nyx uses one public right-handed **wafer frame** everywhere: `x` lateral, `y` wave propagation (`exp(-j * beta * y)`, `PROP_SIGN = +1`), `z` surface normal, and `e^{+j * omega * t}` time-harmonic convention. A 2D cross-section lies in the `x-z` plane.

## Constraints & Rules
- `femcore::section` is the single authority for axis/Voigt permutations (`plane_tensor`, `local_tensor`, `LOCAL_AXES`, `wafer_point`, `PLANE_VOIGT`); do not scatter axis permutations across physics crates.
- Solid kernels use Voigt order `(x, z, y)`. Axisymmetric kernels map `(r, theta, z) = (x, y, z)` (`m > 0` propagates along `+theta`).
- Reject `y`-axis PML layers on 2D meshes with no axis alias.
