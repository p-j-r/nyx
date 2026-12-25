# docs

Documentation for `nyx` is split into **User Documentation** (for scientists and engineers running `nyx`) and **Contributor, Architecture & Legal Reference**.

## User Documentation

| Where | What | Status |
|---|---|---|
| [`HOW_IT_WORKS.md`](HOW_IT_WORKS.md) | what the program does, from mesh to picture, and what each log line means | current (`v0.8.1`) |
| [`MATERIALS.md`](MATERIALS.md) | the bundled 47-material library and the unit-checked TOML format | current |
| [`FDTD.md`](FDTD.md) | `ems::fdtd` `config_json` wire schema (`grid`, `boundaries`, `sources`, `monitors`, ADE poles) and 3D waveguide pulse example | current |
| [`HOST_SETUP.md`](HOST_SETUP.md) | connecting an AI host to `nyx` via `nyx-connect` and optimising session latency | current |
| [`api/`](api) | one page per engine command (155 commands), generated from `Engine::catalog()` (never edited by hand) | current |
| [`scripting-samples/`](scripting-samples) | sample `*.nys` scripts | current |
| [`ux/selectors.md`](ux/selectors.md) | geometry selector syntax for boundaries, regions, and contours | current |
| [`brand/`](brand), [`figures/`](figures) | the logo and example figures | current |

## Contributor, Architecture & Legal Reference

| Where | What | Status |
|---|---|---|
| [`knowledge/`](knowledge/index.md) | authoritative OKF knowledge cards and crate layering DAG (checked by `layering.rs`) | current |
| [`architecture/`](architecture/README.md) | C4 model and versioned interface contracts (`contracts/`) | current |
| [`architecture/PLAN_HIGH_ORDER_3D.md`](architecture/PLAN_HIGH_ORDER_3D.md) | phased plan for element orders 3 to 8 and faster 3D solves | proposed, not built |
| [`vvuq/`](vvuq) | formal verification budget reports (specs & proofs live in [`../formal/`](../formal)) | current |
| [`ux/tokens.json`](ux/tokens.json) | colour tokens; a test compares the app and website tokens with it | current |
| [`ports/`](ports) | provenance and BSD-2-Clause licence texts of ported solver and mesher code | legal, keep |
| [`FEEDBACK_FORM.md`](FEEDBACK_FORM.md) | maintainer setup notes for the optional Yakforms feedback form | maintainer ops |
| [`history/`](history/README.md) | archived ADRs, earlier plans, EGM review logs, bug trackers, and pinned benchmark reports | archive, not current |
