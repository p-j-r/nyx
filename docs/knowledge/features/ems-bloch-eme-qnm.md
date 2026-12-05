---
type: reference
status: active
crate: nyx-ems
owned_files:
  - crates/nyx-ems/src/bloch.rs
  - crates/nyx-ems/src/bloch_bands.rs
  - crates/nyx-ems/src/eme.rs
  - crates/nyx-ems/src/qnm.rs
  - crates/nyx-ems/src/mixed_ops.rs
do_not_touch:
  - crates/nyx-dfs/src
  - crates/nyx-sms/src
tests:
  - cargo test --release -p nyx-ems --locked --test bloch3d --test fr37_eme --test dispersive_qnm --test pml_mixed_curvilinear
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0128-native-mixed-pml.md
---
# EM 3D Periodic Bloch, 2D Band Structure, EME Cascades & Dispersive QNMs (`nyx-ems`)

## Entry Points
- `crates/nyx-ems/src/{bloch,bloch_bands,eme,qnm,mixed_ops}.rs`

## Invariants
- `bloch` solves fixed-frequency 3D Floquet-Bloch QEP with dispersive Poynting group index `n_g` on congruent periodic meshes.
- `bloch_bands` solves 2D scalar TE/TM `(x, z)` photonic-crystal dispersion `omega(kx, kz)` with optional `ky`, `curved` P2 geometry, Hellmann–Feynman `v_g`, and full `k_path` bandgap detection without 3D extrusion slab artifacts.
- `eme` deduplicates identical slice cross-sections by BLAKE3 and cascades passive Redheffer star products (`Im(beta) <= 0`), supporting `eme_sweep` on cached cascade data.
- `qnm` runs split-term TOAR-NLEIGS (`O((ncv+d)n)`) with rational PML and Sauvan/Lalanne QNM normalization.

## Known Limits
- `EmeData` now travels via typed POD `SolveResult::extensions.eme` (v2.3) instead of `Scalar::Text` JSON; Stage 3B-2 finishes native mixed `CellMesh` storage and removes `MixedToSimplexProjector`.
