<!-- SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial -->
<!-- Copyright (C) 2026 p-j-r -->

# `nyx-photonics` — Pure-Python RPC Client for nyx

Zero-dependency (stdlib-only) Python 3.10+ client driving the `nyx` finite-element simulation engine over stdio JSON-RPC 2.0 NDJSON with length-prefixed binary array framing. Optional `numpy` enables zero-copy `ndarray` views; optional `h5py` opens exported HDF5 result archives.

## Installation

The Python package distribution is **`nyx-photonics`**, and the import name is **`nyx`**. It requires a `nyx` or `nyx-mcp` executable (from a [GitHub Release](https://github.com/p-j-r/nyx/releases/latest) or local build) on `PATH` or configured via `NYX_BIN` / `NYX_MCP`.

The package is not on PyPI yet, and the PyPI project named `nyx` is an unrelated program. Install the wheel of a [GitHub Release](https://github.com/p-j-r/nyx/releases/latest):

```bash
WHEEL=https://github.com/p-j-r/nyx/releases/download/v0.8.1/nyx_photonics-0.8.1-py3-none-any.whl
pip install "nyx-photonics @ $WHEEL"          # stdlib only (returns nested Python lists for arrays)
pip install "nyx-photonics[numpy] @ $WHEEL"   # zero-copy NumPy arrays
pip install "nyx-photonics[all] @ $WHEEL"     # NumPy + h5py for open_h5()
```

Or from a local checkout:

```bash
pip install ./python                  # stdlib only
pip install "./python[numpy]"         # zero-copy NumPy arrays
pip install "./python[all]"           # NumPy + h5py for open_h5()
```

### Offline Single-File Bootstrap (Zero Install)

Any `nyx` installation can emit the self-contained client module and its typed `.pyi` stub directly into your working directory without `pip` or internet access:

```bash
nyx api python > nyx.py
nyx api stubs --client > nyx.pyi
```

Then `import nyx` works directly from that folder using Python 3.10+ stdlib alone.

## Quickstart

```python
import nyx

C0 = 299_792_458.0

with nyx.Session() as s:
    s.project_new(title="soi_waveguide", dim=2)
    s.set_param(name="w", value=500e-9)
    s.set_param(name="t", value=220e-9)
    s.add_rect(name="clad", min=[-1.5e-6, -1.0e-6], max=[1.5e-6, 1.0e-6])
    s.add_rect(name="core", min=["-w/2", 0.0], max=["w/2", "t"])
    s.add_overlay(regions=[{"name": "clad", "input": "clad"}, {"name": "core", "input": "core"}])
    s.set_mesh(h=150e-9)
    s.add_physics(
        physics="ems",
        study="modes",
        order=2,
        study_params={"freq": C0 / 1.55e-6, "n_modes": 2, "n_target": 2.4},
    )
    s.set_material(physics="ems", region="clad", material={"eps_r": 1.444**2})
    s.set_material(physics="ems", region="core", material={"eps_r": 3.476**2})

    s.solve_run()
    info = s.result_info(physics="ems")
    print("neff:", info[0]["solutions"][0]["eigenvalue"])
```

`Session(...)` discovers `nyx-mcp --rpc` (preferred console-subsystem server) or `nyx rpc` automatically from `executable`, `NYX_BIN`, `NYX_MCP`, `PATH`, managed installer locations, `$CARGO_HOME/bin`, and local `target/` directories.

## Three-Level Data Flow

1. **Level 1 — Rust in-engine reductions first (preferred for sweeps/loops):**
   Commands like `integrate`, `confinement`, `extremum`, `probe`, `line_cut`, `overlap`, and `analyse` evaluate expressions in Rust at full quadrature accuracy without serializing field arrays over IPC. Use `solve_run(post_analyses=[...])` to evaluate reductions before discarding fields.
2. **Level 2 — Binary stdio frames (`slice_grid_array`, `field_array`, `mesh_points`):**
   When you need dense grids or raw arrays in Python for plotting or custom post-processing, `slice_grid_array("abs2(Ex)", nx=128, ny=128)` returns a `SliceGrid` dataclass (with `.extent` ready for `matplotlib.pyplot.imshow(..., extent=sg.extent, origin="lower")`), `field_array("ems", "|E|")` returns the full untruncated field vector, and `mesh_points()` returns node coordinates — all transferred as raw `<f8` / `<c16` bytes (`numpy.frombuffer(..., dtype=...)` with zero extra copy when `numpy` is installed).
3. **Level 3 — Optional archival HDF5 (`export_results` + `open_h5`):**
   Call `s.export_results(path="results.h5")` and open it in Python with `with s.open_h5("results.h5") as f:` when you want a compressed, self-describing HDF5 + XDMF archive on disk.

## Parameter Loops, `.nys` Export, and Cancellation

- **`ephemeral_loop()`** — skips saving bulky field arrays to disk/memory during tight sweep or optimization loops while still running `post_analyses` and recording scalars/eigenvalues:

  ```python
  with s.ephemeral_loop():
      for w in [400e-9, 500e-9, 600e-9]:
          s.set_param(name="w", value=w)
          res = s.solve_run(post_analyses=[{"cmd": "confinement", "args": {"fields": ["Ex", "Ey", "Ez"], "region": "core"}}])
  ```

- **`export_nys(path=None)`** — generates a clean, replayable Python `.nys` script (`project_script`) representing the current model.
- **`Ctrl-C` (`KeyboardInterrupt`) cancellation** — pressing `Ctrl-C` during a blocking RPC call sends `notifications/cancelled` to the `nyx` child process, waits briefly for cancellation acknowledgment so the session stays healthy and reusable, and re-raises `KeyboardInterrupt` (a second `Ctrl-C` or timeout terminates the child cleanly).

## License

Dual-licensed under `AGPL-3.0-only OR LicenseRef-nyx-Commercial`.
