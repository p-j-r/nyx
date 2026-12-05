---
type: reference
status: active
crate: nyx
owned_files:
  - crates/app/src
  - crates/app/tests
  - docs/ux/tokens.json
do_not_touch:
  - crates/femcore/src
  - crates/nyx-storage/src
tests:
  - cargo test --release -p nyx --locked
decisions:
  - ../decisions/0085-non-blocking-jobs.md
  - ../decisions/0100-dual-license.md
  - ../decisions/0122-installer-packaging.md
---
# Calm Instrument Desktop Shell & CLI (`crates/app`, pkg `nyx`)

## Entry Points
- Binary & shell: `crates/app/src/{main,console,app,shell,calm,wfview,sheets,menu,batch}.rs`
- Tabs, forms & 3D view: `crates/app/src/{forms,tabs,geomui,viewport,scene,state,feedback,picker,sweepui,tamagotchi,script,regions,tokens,theme,cvd,colormap}.rs`

## Invariants
- UI physics/geometry forms derive dynamically from `Engine` descriptors (`forms.rs`); GUI never auto-solves or blocks on HDF5 I/O.
- Semantic tokens satisfy automated Light/Dark WCAG contrast & Machado CVD (`Delta E >= 9`) tests; `"pml"`/`"infinite_element"` share the neutral hatched `"PML"` role; `Help > About` fulfills AGPL §5(d) notices.
- Windows `windows_subsystem = "windows"` joins parent console cleanly on CLI flags (`--batch`, `--job`, `--worker`, `--script`), exits 0 cleanly on stdout `BrokenPipe`, and streams `nyx run` output with `--param`/`--params`.

## Known Limits
- Phases 1 & 3 fix 60–144 Hz `open-request.json` focus-inverted polling, gate WSLg repaint bursts to `is_wslg`, cache per-generation CSG eval & undo hashes, make `ResultView::flat_fields` lazy, read native mixed `CellMesh` viewports, and pair HDF5 `ResultsPreview` / 2D `SweepPreviewCache` click-to-preview with collapsible `wf_picker` & blank-canvas `tamagotchi` critters.
