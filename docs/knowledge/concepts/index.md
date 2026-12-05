# Shared Cross-Cutting Concepts

Conceptual models shared across multiple crates (`type: concept`).

| Concept | Summary |
|---|---|
| [Native `CellMesh` & `MixedDiscretisation` Model](native-cellmesh-model.md) | 1-based labels, conformal `Tri`/`Quad`/`Tet`/`Prism`/`Hex` blocks without transition pyramids or destructive simplex splitting |
| [Two-Tier Determinism & Thread Policy](two-tier-determinism.md) | Tier A (same-`NYX_THREADS` bitwise default) vs Tier B (`NYX_DETERMINISTIC_FACTOR=1` cross-thread 0-ULP) + measured `faer` crossover |
