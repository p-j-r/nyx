---
type: reference
status: active
crate: femcore
owned_files:
  - crates/femcore/src/material
  - crates/femcore/src/props.rs
  - materials
  - crates/nyx-engine/src/materials.rs
  - crates/nyx-engine/src/material_fetch.rs
do_not_touch:
  - crates/geom/src
tests:
  - cargo test --release -p femcore --locked --test material_contract --test material_extends --test material_range_and_uncertainty --test nonlinear_material
  - cargo test --release -p nyx-engine --locked --test materials --lib material_fetch
decisions:
  - ../decisions/0013-pure-rust-default.md
  - ../decisions/0147-security-supply-chain.md
---
# Material System (`format = 2`) & Importers

## Entry Points
- Spec, validation & models: `crates/femcore/src/material/{spec,schema,reader,units,elastic,tensor,optics,bcs,coupled,sheet2d,nonlinear,state_t,import}.rs`
- Property table & resolution: `crates/femcore/src/props.rs` · `crates/nyx-engine/src/{materials,material_fetch}.rs` · `materials/*.toml`

## Invariants
- Explicit SI units, Mandel SPD stiffness checks, strict wavelength validity bounds (no silent optical extrapolation), and `e^{+j*omega*t}` loss sign (`n - j*k`, `sigma_1 - i*sigma_2`).
- `extends` merges table-by-table in `format = 2` (with read-only `format = 1` shim).
- `material_fetch` enforces HTTPS allowlist and zero redirects (refused in Monty scripts).

## Known Limits
- `DomainTable<T>` (`femcore::props`) drives heavy 3D `nyx-sms` and `nyx-ems` assemblers directly; remaining lightweight/2D callers can adopt `DomainTable` opportunistically as needed.
