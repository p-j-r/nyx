---
type: reference
status: active
crate: nyx-analysis
owned_files:
  - crates/nyx-analysis/src/circuit
  - crates/nyx-analysis/src/box_modes.rs
  - crates/nyx-analysis/src/capacitance.rs
  - crates/nyx-analysis/src/epr.rs
  - crates/nyx-analysis/src/hamiltonian.rs
  - crates/nyx-analysis/src/tls.rs
  - crates/nyx-analysis/src/network.rs
  - crates/nyx-analysis/src/piezo_resonator.rs
  - crates/nyx-analysis/src/bode_fano_core.rs
  - crates/nyx-engine/src/circuit.rs
do_not_touch:
  - crates/nyx-ems/src
  - crates/nyx-sms/src
tests:
  - cargo test --release -p nyx-analysis --locked --test circuit_vvuq --test fluxonium_benchmark --test park2026_transmon_benchmark --test tls_benchmark --test capacitance_bounds
decisions:
  - ../decisions/0010-golden-and-vvuq-oracles.md
  - ../decisions/0026-workspace-layering.md
---
# cQED Analyses, Circuit Quantization & Network Reduction (`nyx-analysis`)

## Entry Points
- `crates/nyx-analysis/src/{box_modes,capacitance,epr,hamiltonian,tls,network,piezo_resonator,bode_fano_core}.rs`
- Circuit quantizer: `crates/nyx-analysis/src/circuit/*` · `crates/nyx-engine/src/circuit.rs`

## Invariants
- `nyx-analysis` depends strictly on `nyx-physics` and `femcore`, never on physics solver crates.
- Maxwell capacitance includes Stieltjes–Padé / Prager–Synge upper/lower bounds (`epistemic`); TLS uses finite-die perimeter exclusion + Barsoum QP corrections; circuit quantization uses exact `i128` HNF/SNF transformations and Hungarian bare-to-dressed matching.
- Universal `DrivenPortData -> KYP/Youla -> Foster / CircuitRom / CircuitSpec` synthesis (`synthesize_foster_from_port_data`) closes `epr`, `hamiltonian`, and `circuit_quantize(from_fem.em_slot)` for driven sweeps lacking an intrusive `ImageProm` `CircuitRom` (`sigma_2/sigma_1` rank-1 purity check + out-of-band susceptance folding).
- Pre-flight analytical `box_modes` (`nyx.analyse("box_modes")`) evaluates pole-free $M$-layer TE/TM enclosure resonances and wall/dielectric $Q$ in `< 1 ms` with zero meshing (`physics` optional).
- Circuit inspection exposes coherence (`T_1/T_phi/T_2`), Floquet, KYP synthesis, instanton, and time evolution (`circuit_inspect`).
- Network analysis (`analyse("network", ...)`) supports Touchstone v2.0 (`touchstone_version = "2.0"`), differential/common mixed-mode conversion + `.sNp` export, IEEE P370 quality metrics (`pqmi`/`cqmi`/`rqmi`), `include_dc`, multi-port de-embedding (plane shifts / 2x-thru / 1x-reflect), and standalone `.s2p`/`.sNp` Touchstone inputs; `analyse("farfield", ...)` supports 3D midplane image symmetry (`x/y/z`) and `use_port_power` realized gain.
