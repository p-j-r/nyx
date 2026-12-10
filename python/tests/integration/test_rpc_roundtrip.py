# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
"""Integration round-trip tests against compiled ``nyx-mcp`` and ``nyx`` RPC binaries."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

PYTHON_ROOT = Path(__file__).resolve().parents[2]
REPO_ROOT = PYTHON_ROOT.parent
SRC_ROOT = PYTHON_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

import nyx  # noqa: E402

C0 = 299_792_458.0


def _exe_names() -> tuple[str, str]:
    if sys.platform == "win32":
        return ("nyx-mcp.exe", "nyx.exe")
    return ("nyx-mcp", "nyx")


def _discover_rpc_binaries() -> list[Path]:
    """Locate built nyx-mcp / nyx binaries via NYX_BIN, CARGO_TARGET_DIR, or local target/."""
    mcp_name, nyx_name = _exe_names()
    found: list[Path] = []
    seen: set[str] = set()

    def add_if_file(p: Path) -> None:
        if p.is_file():
            key = os.path.normcase(os.path.abspath(p))
            if key not in seen:
                seen.add(key)
                found.append(Path(os.path.abspath(p)))

    nyx_bin = os.environ.get("NYX_BIN", "").strip()
    if nyx_bin:
        bp = Path(nyx_bin)
        add_if_file(bp)
        if bp.parent.is_dir():
            add_if_file(bp.parent / mcp_name)
            add_if_file(bp.parent / nyx_name)
        return found

    target_dirs: list[Path] = []
    cargo_target = os.environ.get("CARGO_TARGET_DIR", "").strip()
    if cargo_target:
        target_dirs.append(Path(cargo_target))
    target_dirs.append(REPO_ROOT / "target")

    # Prefer the most recently built profile directory (e.g. `ci` vs `release` in a shared CARGO_TARGET_DIR).
    profile_hits: list[tuple[int, Path]] = []
    for tdir in target_dirs:
        for prof in ("release", "ci", "debug"):
            pdir = tdir / prof
            candidates = [p for p in (pdir / mcp_name, pdir / nyx_name) if p.is_file()]
            if candidates:
                newest_ns = max(p.stat().st_mtime_ns for p in candidates)
                profile_hits.append((newest_ns, pdir))
    for _mtime, pdir in sorted(profile_hits, key=lambda item: item[0], reverse=True):
        add_if_file(pdir / mcp_name)
        add_if_file(pdir / nyx_name)
        if found:
            return found

    return found


def _primary_binary() -> Path:
    bins = _discover_rpc_binaries()
    if not bins:
        msg = "No compiled nyx-mcp or nyx RPC binary found (set NYX_BIN or CARGO_TARGET_DIR)"
        if os.environ.get("NYX_REQUIRE_RPC_BIN") == "1":
            raise AssertionError(msg)
        raise unittest.SkipTest(msg)
    # Prefer nyx-mcp when present, falling back to nyx
    for b in bins:
        if b.stem.lower().startswith("nyx-mcp"):
            return b
    return bins[0]


def _setup_soi_waveguide(s: nyx.Session, *, width_m: float = 500e-9, h_m: float = 120e-9, order: int = 2) -> None:
    s.project_new(title="rpc_soi_waveguide", dim=2)
    s.set_param(name="w", value=width_m)
    s.set_param(name="t", value=220e-9)
    s.add_rect(name="clad", min=[-1.5e-6, -1.0e-6], max=[1.5e-6, 1.0e-6])
    s.add_rect(name="core", min=["-w/2", 0.0], max=["w/2", "t"])
    s.add_overlay(regions=[{"name": "clad", "input": "clad"}, {"name": "core", "input": "core"}])
    s.set_mesh(h=h_m)
    s.add_physics(
        physics="ems",
        study="modes",
        order=order,
        study_params={"freq": C0 / 1.55e-6, "n_modes": 2, "n_target": 2.4},
    )
    s.set_material(physics="ems", region="clad", material={"eps_r": 1.444**2})
    s.set_material(physics="ems", region="core", material={"eps_r": 3.476**2})


class TestRpcRoundtrip(unittest.TestCase):
    def test_both_executables_smoke_if_available(self) -> None:
        bins = _discover_rpc_binaries()
        if not bins:
            _primary_binary()
        for exe in bins:
            with self.subTest(executable=str(exe)):
                with nyx.Session(exe) as s:
                    self.assertEqual(s.server_info["protocol_version"], 1)
                    self.assertIsInstance(s.ping(), dict)
                    cmds = s.commands()
                    self.assertTrue(any(c.get("name") == "solve_run" for c in cmds))
                    _setup_soi_waveguide(s, h_m=200e-9, order=1)
                    s.solve_run()
                    sg = s.slice_grid_array("abs2(Ex)", nx=12, ny=10)
                    self.assertEqual(sg.shape, (10, 12))
                    s.shutdown()

    def test_full_waveguide_workflow_binary_frames_and_store(self) -> None:
        exe = _primary_binary()
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp) / "workspace"
            ws.mkdir(parents=True, exist_ok=True)
            with nyx.Session(exe, workspace=ws, store=True) as s:
                # > 64 KiB JSON reply untruncated (catalog + project_json)
                catalog = s.commands()
                catalog_bytes = len(json.dumps(catalog).encode("utf-8"))
                self.assertGreater(catalog_bytes, 64 * 1024)

                _setup_soi_waveguide(s, width_m=500e-9, h_m=70e-9, order=2)

                solve_res = s.solve_run(
                    post_analyses=[
                        {"cmd": "slice_grid", "args": {"expr": "abs2(Ex)", "nx": 16, "ny": 12}},
                    ]
                )
                self.assertIn("post_analyses", solve_res)
                self.assertEqual(len(solve_res["post_analyses"]), 1)

                # Binary real & complex slice_grid_array verified numerically against probe()
                sg_real = s.slice_grid_array("abs2(Ex)", nx=17, ny=13)
                sg_cplx = s.slice_grid_array("Ex + 1j * Ey", nx=17, ny=13)
                self.assertEqual(sg_real.shape, (13, 17))
                self.assertEqual(sg_cplx.shape, (13, 17))
                self.assertFalse(sg_real.complex)
                self.assertTrue(sg_cplx.complex)
                self.assertEqual(len(sg_real.extent), 4)
                self.assertEqual(sg_real.extent[0], sg_real.u_coords[0])
                self.assertEqual(sg_real.extent[1], sg_real.u_coords[-1])
                self.assertEqual(sg_real.extent[2], sg_real.v_coords[0])
                self.assertEqual(sg_real.extent[3], sg_real.v_coords[-1])

                sample_indices = [(8, 6), (6, 5), (10, 7)]
                probe_pts = [[sg_real.u_coords[ix], sg_real.v_coords[iy]] for ix, iy in sample_indices]
                probe_real = s.probe(expr="abs2(Ex)", points=probe_pts)
                probe_cplx = s.probe(expr="Ex + 1j * Ey", points=probe_pts)
                for k, (ix, iy) in enumerate(sample_indices):
                    self.assertTrue(probe_real["inside"][k])
                    val_r = float(sg_real.values[iy][ix])
                    self.assertAlmostEqual(val_r, probe_real["values"][k], places=10)
                    val_c = complex(sg_cplx.values[iy][ix])
                    exp_c = complex(probe_cplx["values"][k], probe_cplx["im"][k])
                    self.assertAlmostEqual(abs(val_c - exp_c), 0.0, places=10)

                # Untruncated field_array (> 2000 values, unlike result_field max_values=2000)
                info = s.result_info(physics="ems")
                nodal_fields = info[0]["solutions"][0]["fields"]
                field_name = nodal_fields[0]["name"] if isinstance(nodal_fields[0], dict) else nodal_fields[0]
                rf = s.result_field(physics="ems", field=field_name, solution=0, max_values=1)
                f_arr, f_meta = s.field_array("ems", field_name, solution=0)
                self.assertGreater(rf["n"], 2000)
                self.assertEqual(len(f_arr), rf["n"])
                self.assertIsInstance(f_meta, dict)

                # mesh_points binary array
                pts, pts_meta = s.mesh_points(physics="ems")
                self.assertGreater(len(pts), 0)
                self.assertEqual(len(pts[0]), 2)
                self.assertIsInstance(pts_meta, dict)

                # batch() test
                batch_out = s.batch(
                    [
                        ("set_param", {"name": "w", "value": 450e-9}),
                        ("project_info", {}),
                    ]
                )
                self.assertEqual(len(batch_out), 2)
                w_param = next(p for p in batch_out[1]["params"] if p["name"] == "w")
                self.assertAlmostEqual(w_param["value"], 450e-9, places=15)

                # export_nys returns valid Python whose first call is nyx.project_new
                nys_path = Path(tmp) / "exported.nys"
                nys_text = s.export_nys(nys_path)
                compile(nys_text, str(nys_path), "exec")
                code_lines = [
                    ln.strip()
                    for ln in nys_text.splitlines()
                    if ln.strip() and not ln.strip().startswith("#")
                ]
                self.assertTrue(code_lines[0].startswith("nyx.project_new("), code_lines[0])

                # Multi-step parameter sweep inside ephemeral_loop
                neffs: list[float] = []
                with s.ephemeral_loop():
                    for w_val in (400e-9, 500e-9, 600e-9):
                        s.set_param(name="w", value=w_val)
                        s.solve_run(
                            post_analyses=[
                                {"cmd": "confinement", "args": {"fields": ["Ex", "Ey", "Ez"], "region": "core"}}
                            ]
                        )
                        mode_info = s.result_info(physics="ems")
                        self.assertEqual(mode_info[0]["solutions"][0]["fields"], [])
                        neff_re = mode_info[0]["solutions"][0]["eigenvalue"][0]
                        neffs.append(float(neff_re))
                self.assertLess(neffs[0], neffs[1])
                self.assertLess(neffs[1], neffs[2])

            # Check workspace workflow.json origin == "python" and runs.jsonl exists
            wf_files = list(ws.glob("workflows/*/workflow.json"))
            self.assertEqual(len(wf_files), 1, f"expected workflows/*/workflow.json in {ws}")
            wf_data = json.loads(wf_files[0].read_text(encoding="utf-8"))
            self.assertEqual(wf_data["origin"], "python")
            runs_files = list(ws.glob("workflows/*/runs.jsonl"))
            self.assertTrue(runs_files and runs_files[0].read_text(encoding="utf-8").strip())

    def test_abrupt_stdin_close_exits_cleanly_without_orphans(self) -> None:
        exe = _primary_binary()
        s = nyx.Session(exe)
        proc = s._proc
        self.assertIsNotNone(proc)
        assert proc is not None
        self.assertIsNone(proc.poll())
        # Abruptly close stdin without sending shutdown
        try:
            s._stdin.close()
        finally:
            rc = proc.wait(timeout=5.0)
            s._closed = True
            s._join_threads()
            s._close_pipes()
        self.assertIsNotNone(rc)
        self.assertEqual(rc, 0)

    def test_worker_loop_reuse_and_async_optimize_sensitivity_isolation(self) -> None:
        bin_path = _primary_binary()
        with nyx.Session(bin_path, ephemeral=True) as s:
            _setup_soi_waveguide(s, width_m=500e-9, h_m=150e-9, order=1)

            r1 = s.solve_run(isolate=True)
            self.assertIn("worker", r1)
            self.assertIs(r1["worker"]["reused"], False)
            pid1 = r1["worker"]["pid"]
            self.assertIsInstance(pid1, int)

            r2 = s.solve_run(isolate=True)
            self.assertIs(r2["worker"]["reused"], True)
            self.assertEqual(r2["worker"]["pid"], pid1)

            sens = s.sensitivity_run(
                physics="ems",
                objective={"kind": "effective_index", "mode": 0},
                params=[{"kind": "param_var", "name": "w"}],
                isolate=True,
            )
            self.assertIn("worker", sens)
            self.assertEqual(sens["worker"]["pid"], pid1)
            self.assertIs(sens["worker"]["reused"], True)
            self.assertEqual(len(sens["flat_gradient"]), 1)

            started = s.optimize_run(
                physics="ems",
                objective={"kind": "effective_index", "mode": 0, "target_neff": 2.4},
                params=[{"kind": "param_var", "name": "w", "min": 300e-9, "max": 700e-9}],
                max_iters=2,
                isolate=True,
                wait=False,
            )
            self.assertIn("job", started)
            opt = s.job_wait(id=started["job"])
            self.assertIn("worker", opt)
            self.assertIn("final_objective", opt)


if __name__ == "__main__":
    unittest.main()
