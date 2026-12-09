---
type: reference
status: active
crate: nyx-ems
owned_files:
  - crates/nyx-ems/src/modes.rs
  - crates/nyx-ems/src/modes_complex.rs
  - crates/nyx-ems/src/axisym.rs
  - crates/nyx-ems/src/cavity.rs
  - crates/nyx-ems/src/driven.rs
  - crates/nyx-ems/src/ports.rs
  - crates/nyx-ems/src/ibc.rs
  - crates/nyx-ems/src/rom.rs
  - crates/nyx-ems/src/excitation.rs
  - crates/nyx-ems/src/floquet_port.rs
  - crates/nyx-ems/src/problem.rs
  - crates/nyx-ems/src/lib.rs
do_not_touch:
  - crates/nyx-dfs/src
  - crates/nyx-sms/src
tests:
  - cargo test --release -p nyx-ems --locked --test contracts --test closed_forms --test driven_prom --test kicq_cpw_bcs --test lumped_branch_pi_sparam
decisions:
  - ../decisions/0001-wafer-frame.md
  - ../decisions/0010-golden-and-vvuq-oracles.md
  - ../decisions/0128-native-mixed-pml.md
---
# EM Frequency-Domain: Modes, Axisymmetric, Cavity & Driven PROM (`nyx-ems`)

## Entry Points
- Modes & axisym: `crates/nyx-ems/src/{modes,modes_complex,axisym}.rs`
- 3D Cavity & Driven: `crates/nyx-ems/src/{cavity,driven,ports,rom,ibc,excitation,floquet_port}.rs`

## Invariants
- Explicit study selection (`modes`, `axisymmetric_modes`, `cavity`, `driven`, `planar_ie`); non-reciprocal gyrotropic/Hall problems or non-reciprocal `.s2p` `tabulated_sparam` networks dispatch automatically to general `LuColamd` (rejected under `solver="lblt"`).
- Hermite Tangential Galerkin + isometric-QR `ImageProm` (`rom.rs`, `driven.rs`) reuses octave sub-band factorizations and retains up to 8 frequency field solutions; `Study::Driven` supports `sweep_mode` (`"auto"`, `"prom"`, `"adaptive_aaa"`, `"uniform"`) and `aaa_tol`, dispatching `sheet_2d`, `tabulated_sparam`, and mixed frequency-dependent shunts to `femcore::linalg::aaa`.
- `lumped_element` & `lumped_branch` support parallel/series RLC, `PiNetwork` (`single` 1-port Kron reduction + 2-slot `cpw_even` crossover capacitance/arch inductance calibrated from `geom::model::Model::stepped_airbridge`), and `tabulated_sparam` (`.s1p`/`.s2p`, rejected with `Error::Unsupported` in `cavity`); passive RLC/`PiNetwork` elements unlock `CircuitRom` extraction in `driven` PROM (kept `None` only for `tabulated_sparam`, auxiliary, or `adaptive_aaa`).
- `surface_impedance` logs resolved `film_model` (`two_sided`/`kerr`/`thin_limit`) in `SolveResult::log` and emits `surface_impedance_two_sided_asymmetric` `Info` diagnostics when `"two_sided"` is applied to asymmetric media interfaces.
- Native mixed Nédélec (`edge_mixed`) preserves `||K G||_inf < 1e-13`, `C_4v` doublet degeneracy, `exclude_static`, `symmetry` mirror BCs, and 2D/swept `curved` P2 geometry.
- `cavity.rs` uses flattened `Ned3::cell_dofs`, two-phase bounded-partition static-pattern CSR assembly (`assemble_complex` / `assemble_complex_6`), and `&DomainTable` material evaluation.
- `waveport` supports opt-in `tem: true` 2D Laplace TEM mode + `Z_0 = sqrt(L'/C')` extraction across disjoint port conductors, emits per-port `waveport_modes` JSON scalars, and reports detailed facet coplanarity diagnostics on non-planar port faces.
- `Study::PlanarIe` (`planar_ie.rs`, `order = 1`, `Dims::Three`) solves 2.5D layered A-EFIE with 2D DST/DCT Precorrected-FFT in a PEC enclosure (`bottom_pec && top_pec`), cavity-pole deflation, right-preconditioned `GcroDr`, and Adaptive AAA sweeps emitting `DrivenPortData` for Phase 0A Foster/`epr`/`hamiltonian`/`circuit_quantize`; non-zero sheet thickness/etch, open/periodic/waveport BCs, `adapt_passes > 1`, or `order != 1` return `Error::Unsupported`.
