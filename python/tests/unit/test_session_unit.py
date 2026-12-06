# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
"""Unit tests for the pure-Python nyx stdio RPC client."""

from __future__ import annotations

import ast
from contextlib import contextmanager
import io
import json
import os
from pathlib import Path
import queue
import struct
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from unittest import mock

PYTHON_ROOT = Path(__file__).resolve().parents[2]
SRC_ROOT = PYTHON_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

import nyx  # noqa: E402
from nyx import _client  # noqa: E402


def _make_pipe_pair() -> tuple[io.FileIO, io.FileIO]:
    r_fd, w_fd = os.pipe()
    return (
        os.fdopen(r_fd, "rb", buffering=0),
        os.fdopen(w_fd, "wb", buffering=0),
    )


class _PipeServerHarness:
    """In-process mock JSON-RPC + binary server communicating over real OS pipes."""

    def __init__(self, handler, *, stderr_bytes: bytes = b"") -> None:
        self.c2s_r, self.c2s_w = _make_pipe_pair()
        self.s2c_r, self.s2c_w = _make_pipe_pair()
        self.err_r, self.err_w = _make_pipe_pair()
        self.handler = handler
        self.requests: list[Any] = []
        self._stderr_bytes = stderr_bytes
        self._thread = threading.Thread(target=self._serve, daemon=True)
        self._thread.start()

    def _send_obj(self, obj: Any, extra_bytes: bytes = b"") -> None:
        line = json.dumps(obj, separators=(",", ":")).encode("utf-8") + b"\n"
        self.s2c_w.write(line)
        if extra_bytes:
            self.s2c_w.write(extra_bytes)
        self.s2c_w.flush()

    def _serve(self) -> None:
        if self._stderr_bytes:
            self.err_w.write(self._stderr_bytes)
            self.err_w.flush()
        buf = bytearray()
        try:
            while True:
                nl = buf.find(b"\n")
                while nl == -1:
                    chunk = self.c2s_r.read(4096)
                    if not chunk:
                        return
                    buf.extend(chunk)
                    nl = buf.find(b"\n")
                raw = bytes(buf[:nl]).rstrip(b"\r")
                del buf[: nl + 1]
                if not raw:
                    continue
                msg = json.loads(raw.decode("utf-8"))
                self.requests.append(msg)
                keep_going = self.handler(msg, self._send_obj, self.s2c_w, self.err_w)
                if keep_going is False:
                    return
        except (OSError, ValueError):
            pass
        finally:
            for stream in (self.c2s_r, self.s2c_w, self.err_w):
                try:
                    stream.close()
                except Exception:
                    pass

    def make_session(self, **kwargs) -> nyx.Session:
        return nyx.Session._from_streams(
            self.c2s_w,
            self.s2c_r,
            self.err_r,
            **kwargs,
        )

    def join(self) -> None:
        self._thread.join(timeout=2.0)


def _default_handler(msg, send, _raw_out, _err_out):
    if isinstance(msg, dict) and msg.get("method") == "initialize":
        send({"jsonrpc": "2.0", "id": msg["id"], "result": {"protocol_version": 1, "server": "mock"}})
        return True
    if isinstance(msg, dict) and msg.get("method") == "shutdown":
        send({"jsonrpc": "2.0", "id": msg["id"], "result": {"ok": True}})
        return False
    if isinstance(msg, dict) and msg.get("method") == "ping":
        send({"jsonrpc": "2.0", "id": msg["id"], "result": {"pong": True}})
        return True
    return True


class TestSelfContainedAndPackaging(unittest.TestCase):
    def test_client_module_is_pure_stdlib_single_file(self) -> None:
        client_path = SRC_ROOT / "nyx" / "_client.py"
        src = client_path.read_text(encoding="utf-8")
        self.assertIn("SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial", src)
        self.assertIn("Copyright (C) 2026 p-j-r", src)

        tree = ast.parse(src, filename=str(client_path))
        top_level_imports: set[str] = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top_level_imports.add(alias.name.split(".")[0])
            elif isinstance(node, ast.ImportFrom):
                self.assertEqual(node.level, 0, "relative imports are forbidden in _client.py")
                if node.module:
                    top_level_imports.add(node.module.split(".")[0])

        self.assertNotIn("nyx", top_level_imports)
        self.assertNotIn("numpy", top_level_imports)
        self.assertNotIn("h5py", top_level_imports)
        stdlib_names = getattr(sys, "stdlib_module_names", frozenset())
        if stdlib_names:
            for mod in top_level_imports:
                self.assertIn(mod, stdlib_names, f"non-stdlib top-level import: {mod}")

        self.assertEqual(nyx.__version__, "0.5.0")
        self.assertTrue((SRC_ROOT / "nyx" / "py.typed").is_file())
        pyi_path = SRC_ROOT / "nyx" / "__init__.pyi"
        pyi_src = pyi_path.read_text(encoding="utf-8")
        pyi_tree = ast.parse(pyi_src, filename=str(pyi_path))
        top_names = {
            node.name
            for node in pyi_tree.body
            if isinstance(node, (ast.ClassDef, ast.FunctionDef))
        }
        self.assertTrue({"NyxError", "SliceGrid", "Session"}.issubset(top_names))


class TestBinaryDiscovery(unittest.TestCase):
    def _touch_exe(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"")
        return path

    def _assert_same_exe(self, got: Path, expected: Path) -> None:
        self.assertEqual(got.resolve(), expected.resolve())

    def test_precedence_and_stem_flag_selection(self) -> None:
        mcp_name, nyx_name = _client._exe_names()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            explicit_nyx = self._touch_exe(root / "explicit" / nyx_name)
            explicit_mcp_upper = self._touch_exe(root / "explicit_upper" / "NYX-MCP-custom.exe")
            env_bin = self._touch_exe(root / "env_bin" / nyx_name)
            env_mcp = self._touch_exe(root / "env_mcp" / mcp_name)
            path_dir = root / "path_dir"
            self._touch_exe(path_dir / mcp_name)
            self._touch_exe(path_dir / nyx_name)
            target_dir = root / "cargo_target" / "release"
            self._touch_exe(target_dir / mcp_name)

            base_env = {
                "NYX_BIN": str(env_bin),
                "NYX_MCP": str(env_mcp),
                "CARGO_TARGET_DIR": str(root / "cargo_target"),
                "PATH": str(path_dir),
            }
            with mock.patch.dict(os.environ, base_env, clear=True), mock.patch.object(
                Path, "home", return_value=root / "home"
            ), mock.patch.object(
                Path, "cwd", return_value=root / "isolated"
            ), mock.patch.object(
                _client, "__file__", str(root / "isolated" / "_client.py")
            ):
                # 1. Explicit executable wins over NYX_BIN & NYX_MCP
                argv, exe = nyx.find_nyx_binary(explicit_nyx)
                self._assert_same_exe(exe, explicit_nyx)
                self._assert_same_exe(Path(argv[0]), explicit_nyx)
                self.assertEqual(argv[1], "rpc")

                # Case-insensitive nyx-mcp stem gets --rpc
                argv2, _ = nyx.find_nyx_binary(explicit_mcp_upper)
                self.assertEqual(argv2[1], "--rpc")

                # Missing explicit executable fails loudly with NyxNotFoundError
                with self.assertRaises(nyx.NyxNotFoundError):
                    nyx.find_nyx_binary(root / "does_not_exist" / nyx_name)

                # 2. NYX_BIN overrides NYX_MCP and PATH
                argv, exe = nyx.find_nyx_binary()
                self._assert_same_exe(exe, env_bin)
                self.assertEqual(argv[1], "rpc")

                # Missing NYX_BIN fails loudly (no silent fallback)
                with mock.patch.dict(os.environ, {"NYX_BIN": str(root / "missing" / nyx_name)}):
                    with self.assertRaises(nyx.NyxNotFoundError):
                        nyx.find_nyx_binary()

                # 3. NYX_MCP overrides PATH
                os.environ.pop("NYX_BIN")
                argv, exe = nyx.find_nyx_binary()
                self._assert_same_exe(exe, env_mcp)
                self.assertEqual(argv[1], "--rpc")

                # 4. shutil.which prefers nyx-mcp over nyx when both sit together
                os.environ.pop("NYX_MCP")
                with mock.patch.object(
                    _client.shutil,
                    "which",
                    side_effect=lambda name: str(path_dir / (mcp_name if name == "nyx-mcp" else nyx_name)),
                ):
                    argv, exe = nyx.find_nyx_binary()
                    self._assert_same_exe(exe, path_dir / mcp_name)
                    self.assertEqual(argv[1], "--rpc")

                # 5. shutil.which("nyx") alone falls back to nyx rpc if nyx-mcp absent
                (path_dir / mcp_name).unlink()
                with mock.patch.object(
                    _client.shutil,
                    "which",
                    side_effect=lambda name: None if name == "nyx-mcp" else str(path_dir / nyx_name),
                ):
                    argv, exe = nyx.find_nyx_binary()
                    self._assert_same_exe(exe, path_dir / nyx_name)
                    self.assertEqual(argv[1], "rpc")

                # 6. CARGO_TARGET_DIR fallback finds target/release/nyx-mcp
                with mock.patch.object(_client.shutil, "which", return_value=None):
                    argv, exe = nyx.find_nyx_binary()
                    self._assert_same_exe(exe, target_dir / mcp_name)
                    self.assertEqual(argv[1], "--rpc")

    def test_managed_install_manifest_and_cargo_home_and_not_found(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_home = root / "home"
            custom_bin = root / "custom_install" / "bin"
            cargo_bin = root / "cargo" / "bin"
            local_cwd = root / "repo"
            local_debug = local_cwd / "target" / "debug"

            with mock.patch.dict(
                os.environ,
                {
                    "LOCALAPPDATA": str(root / "localappdata"),
                    "XDG_DATA_HOME": str(root / "xdg_data"),
                    "CARGO_HOME": str(root / "cargo"),
                    "PATH": "",
                },
                clear=True,
            ), mock.patch.object(Path, "home", return_value=fake_home), mock.patch.object(
                Path, "cwd", return_value=local_cwd
            ), mock.patch.object(
                _client, "__file__", str(local_cwd / "python" / "src" / "nyx" / "_client.py")
            ), mock.patch.object(_client.shutil, "which", return_value=None):
                # Test Windows install-manifest.json discovery
                with mock.patch.object(_client.sys, "platform", "win32"):
                    manifest = root / "localappdata" / "Programs" / "nyx" / "install-manifest.json"
                    manifest.parent.mkdir(parents=True, exist_ok=True)
                    manifest.write_text(json.dumps({"bin_dir": str(custom_bin)}), encoding="utf-8")
                    self._touch_exe(custom_bin / "nyx.exe")
                    argv, exe = nyx.find_nyx_binary()
                    self._assert_same_exe(exe, custom_bin / "nyx.exe")
                    self.assertEqual(argv[1], "rpc")
                    manifest.unlink()
                    (custom_bin / "nyx.exe").unlink()

                # Test Linux managed ~/.local/share/nyx/bin & CARGO_HOME/bin & local target/debug
                with mock.patch.object(_client.sys, "platform", "linux"):
                    self._touch_exe(cargo_bin / "nyx-mcp")
                    argv, exe = nyx.find_nyx_binary()
                    self._assert_same_exe(exe, cargo_bin / "nyx-mcp")
                    self.assertEqual(argv[1], "--rpc")
                    (cargo_bin / "nyx-mcp").unlink()

                    self._touch_exe(local_debug / "nyx")
                    argv, exe = nyx.find_nyx_binary()
                    self._assert_same_exe(exe, local_debug / "nyx")
                    self.assertEqual(argv[1], "rpc")
                    (local_debug / "nyx").unlink()

                    with self.assertRaises(nyx.NyxNotFoundError):
                        nyx.find_nyx_binary()


class TestSpawnAndEnvironment(unittest.TestCase):
    def test_spawn_strips_loader_env_and_passes_flags(self) -> None:
        r_out, w_out = _make_pipe_pair()
        r_in, w_in = _make_pipe_pair()
        r_err, w_err = _make_pipe_pair()

        def responder() -> None:
            try:
                line = r_in.readline()
                req = json.loads(line.decode("utf-8"))
                resp = json.dumps(
                    {"jsonrpc": "2.0", "id": req["id"], "result": {"protocol_version": 1}}
                ).encode("utf-8") + b"\n"
                w_out.write(resp)
                w_out.flush()
                line2 = r_in.readline()
                if line2:
                    req2 = json.loads(line2.decode("utf-8"))
                    w_out.write(
                        json.dumps({"jsonrpc": "2.0", "id": req2["id"], "result": {}}).encode("utf-8")
                        + b"\n"
                    )
                    w_out.flush()
            finally:
                for s in (r_in, w_out, w_err):
                    try:
                        s.close()
                    except Exception:
                        pass

        t = threading.Thread(target=responder, daemon=True)
        t.start()

        fake_proc = mock.MagicMock()
        fake_proc.stdin = w_in
        fake_proc.stdout = r_out
        fake_proc.stderr = r_err
        fake_proc.poll.side_effect = [None, None, 0, 0]
        fake_proc.wait.return_value = 0

        captured: dict[str, Any] = {}

        def fake_popen(argv, **kwargs):
            captured["argv"] = argv
            captured["kwargs"] = kwargs
            return fake_proc

        dirty_env = {
            "LD_PRELOAD": "/tmp/evil.so",
            "LD_LIBRARY_PATH": "/tmp/lib",
            "DYLD_INSERT_LIBRARIES": "/tmp/evil.dylib",
            "DYLD_LIBRARY_PATH": "/tmp/dylib",
            "SSLKEYLOGFILE": "/tmp/keys.log",
            "KEEP_ME": "yes",
        }
        with mock.patch.dict(os.environ, dirty_env, clear=False), mock.patch.object(
            _client, "find_nyx_binary", return_value=(["/opt/nyx-mcp", "--rpc"], Path("/opt/nyx-mcp"))
        ), mock.patch.object(_client.subprocess, "Popen", side_effect=fake_popen):
            with nyx.Session(
                workspace="/tmp/ws",
                store=False,
                sandbox="/tmp/sb",
                isolate=True,
                owner="custom-owner",
                ephemeral=True,
            ) as s:
                self.assertEqual(s.server_info["protocol_version"], 1)

        t.join(timeout=2.0)
        argv = captured["argv"]
        self.assertEqual(
            argv,
            [
                "/opt/nyx-mcp",
                "--rpc",
                "--workspace",
                "/tmp/ws",
                "--no-store",
                "--sandbox",
                "/tmp/sb",
                "--isolate",
                "--owner",
                "custom-owner",
                "--ephemeral",
            ],
        )
        child_env = captured["kwargs"]["env"]
        for stripped in (
            "LD_PRELOAD",
            "LD_LIBRARY_PATH",
            "DYLD_INSERT_LIBRARIES",
            "DYLD_LIBRARY_PATH",
            "SSLKEYLOGFILE",
        ):
            self.assertNotIn(stripped, child_env)
        self.assertEqual(child_env.get("KEEP_ME"), "yes")
        self.assertEqual(captured["kwargs"]["bufsize"], 0)
        if sys.platform == "win32":
            self.assertIn("creationflags", captured["kwargs"])
        else:
            self.assertTrue(captured["kwargs"].get("start_new_session"))


class TestSessionProtocolAndFrames(unittest.TestCase):
    def test_handshake_mismatch_raises(self) -> None:
        def bad_proto(msg, send, _raw, _err):
            send({"jsonrpc": "2.0", "id": msg["id"], "result": {"protocol_version": 99}})
            return False

        h = _PipeServerHarness(bad_proto)
        with self.assertRaises(nyx.NyxProtocolMismatchError):
            h.make_session()
        h.join()

        def err_proto(msg, send, _raw, _err):
            send(
                {
                    "jsonrpc": "2.0",
                    "id": msg["id"],
                    "error": {"code": -32000, "message": "protocol mismatch"},
                }
            )
            return False

        h2 = _PipeServerHarness(err_proto)
        with self.assertRaises(nyx.NyxProtocolMismatchError) as ctx:
            h2.make_session()
        self.assertEqual(ctx.exception.code, -32000)
        h2.join()

    def test_getattr_private_rejected_and_call_merged(self) -> None:
        seen_calls: list[Any] = []

        def handler(msg, send, raw, err):
            if msg.get("method") == "call":
                seen_calls.append(msg["params"])
                send({"jsonrpc": "2.0", "id": msg["id"], "result": {"ok": True}})
                return True
            return _default_handler(msg, send, raw, err)

        h = _PipeServerHarness(handler)
        with h.make_session() as s:
            with self.assertRaises(AttributeError):
                _ = s._secret
            with self.assertRaises(AttributeError):
                _ = s.__hidden
            res = s.set_param({"name": "w"}, value=5e-7)
            self.assertEqual(res, {"ok": True})
            s.project_new(dim=2, title="t")
        h.join()
        self.assertEqual(seen_calls[0], {"cmd": "set_param", "args": {"name": "w", "value": 5e-7}})
        self.assertEqual(seen_calls[1], {"cmd": "project_new", "args": {"dim": 2, "title": "t"}})

    def test_ndjson_skips_notifications_and_binary_frames(self) -> None:
        real_vals = [1.0, 2.5, -3.0, 4.25, 5.5, 6.75]
        real_bytes = struct.pack("<6d", *real_vals)
        cplx_vals = [1.0, -0.5, 2.0, 1.5, -3.0, 0.25, 0.0, 4.0]
        cplx_bytes = struct.pack("<8d", *cplx_vals)
        pts_vals = [0.0, 0.0, 1.0, 0.0, 0.0, 2.0]
        pts_bytes = struct.pack("<6d", *pts_vals)

        def handler(msg, send, raw_out, err_out):
            if msg.get("method") == "array":
                kind = msg["params"]["kind"]
                # Emit unsolicited server notification before the reply
                send({"jsonrpc": "2.0", "method": "notifications/progress", "params": {"progress": 0.5}})
                if kind == "slice_grid" and msg["params"]["args"]["expr"] == "abs2(Ex)":
                    meta = {
                        "u_coords": [0.0, 1.0, 2.0],
                        "v_coords": [-1.0, 1.0],
                        "origin": [0.0, -1.0],
                        "u": [2.0, 0.0],
                        "v": [0.0, 2.0],
                        "complex": False,
                        "inside_count": 6,
                        "total_points": 6,
                        "stale": False,
                        "age_s": 0.01,
                        "validated": {"state": "exploratory"},
                        "physics": ["ems"],
                    }
                    header = json.dumps(
                        {
                            "jsonrpc": "2.0",
                            "id": msg["id"],
                            "result": {
                                "binary_bytes": len(real_bytes),
                                "dtype": "<f8",
                                "shape": [2, 3],
                                "meta": meta,
                            },
                        }
                    ).encode("utf-8") + b"\n"
                    raw_out.write(header)
                    # Write in two chunks to exercise partial readinto loop
                    raw_out.write(real_bytes[:16])
                    raw_out.flush()
                    time.sleep(0.01)
                    raw_out.write(real_bytes[16:])
                    raw_out.flush()
                    return True
                if kind == "slice_grid":
                    meta = {
                        "u_coords": [0.0, 1.0],
                        "v_coords": [0.0, 1.0],
                        "origin": [0.0, 0.0],
                        "u": [1.0, 0.0],
                        "v": [0.0, 1.0],
                        "complex": True,
                        "inside_count": 4,
                        "total_points": 4,
                        "stale": False,
                        "physics": ["ems"],
                    }
                    send(
                        {
                            "jsonrpc": "2.0",
                            "id": msg["id"],
                            "result": {
                                "binary_bytes": len(cplx_bytes),
                                "dtype": "<c16",
                                "shape": [2, 2],
                                "meta": meta,
                            },
                        },
                        extra_bytes=cplx_bytes,
                    )
                    return True
                if kind == "field":
                    send(
                        {
                            "jsonrpc": "2.0",
                            "id": msg["id"],
                            "result": {
                                "binary_bytes": len(real_bytes),
                                "dtype": "<f8",
                                "shape": [6],
                                "meta": {"physics": ["ems"], "field": "|E|"},
                            },
                        },
                        extra_bytes=real_bytes,
                    )
                    return True
                if kind == "mesh_points":
                    send(
                        {
                            "jsonrpc": "2.0",
                            "id": msg["id"],
                            "result": {
                                "binary_bytes": len(pts_bytes),
                                "dtype": "<f8",
                                "shape": [3, 2],
                                "meta": {"dim": 2},
                            },
                        },
                        extra_bytes=pts_bytes,
                    )
                    return True
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(handler)
        with h.make_session() as s:
            # Test with pure-Python fallback forced (no numpy)
            with mock.patch.object(_client, "_try_import_numpy", return_value=None):
                sg = s.slice_grid_array("abs2(Ex)", nx=3, ny=2)
                self.assertIsInstance(sg, nyx.SliceGrid)
                self.assertEqual(sg.shape, (2, 3))
                self.assertEqual(sg.values, [[1.0, 2.5, -3.0], [4.25, 5.5, 6.75]])
                self.assertEqual(sg.extent, [0.0, 2.0, -1.0, 1.0])
                self.assertFalse(sg.complex)
                self.assertEqual(sg.inside_count, 6)
                self.assertEqual(sg.total_points, 6)
                self.assertEqual(sg.physics, ["ems"])

                sg_c = s.slice_grid_array("Ex", nx=2, ny=2)
                self.assertTrue(sg_c.complex)
                self.assertEqual(
                    sg_c.values,
                    [
                        [complex(1.0, -0.5), complex(2.0, 1.5)],
                        [complex(-3.0, 0.25), complex(0.0, 4.0)],
                    ],
                )

                f_arr, f_meta = s.field_array("ems", "|E|")
                self.assertEqual(f_arr, real_vals)
                self.assertEqual(f_meta["field"], "|E|")

                pts, p_meta = s.mesh_points()
                self.assertEqual(pts, [[0.0, 0.0], [1.0, 0.0], [0.0, 2.0]])
                self.assertEqual(p_meta["dim"], 2)

            # Also verify numpy decoding path if numpy is installed
            if _client._try_import_numpy() is not None:
                sg_np = s.slice_grid_array("Ex", nx=2, ny=2)
                self.assertEqual(sg_np.values.shape, (2, 2))
                self.assertEqual(complex(sg_np.values[0, 1]), complex(2.0, 1.5))
        h.join()

    def test_jsonrpc_error_mapping(self) -> None:
        def handler(msg, send, raw_out, err_out):
            if msg.get("method") == "call":
                cmd = msg["params"]["cmd"]
                code_map = {
                    "err_proto": (-32000, "unsupported version"),
                    "err_cancel": (-32800, "cancelled by user"),
                    "err_cmd": (-32001, "invalid mesh"),
                }
                code, message = code_map[cmd]
                send(
                    {
                        "jsonrpc": "2.0",
                        "id": msg["id"],
                        "error": {"code": code, "message": message, "data": {"cmd": cmd}},
                    }
                )
                return True
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(handler, stderr_bytes=b"engine log line\n")
        with h.make_session() as s:
            with self.assertRaises(nyx.NyxProtocolMismatchError) as e1:
                s.call("err_proto")
            self.assertEqual(e1.exception.code, -32000)

            with self.assertRaises(nyx.NyxCancelledError) as e2:
                s.call("err_cancel")
            self.assertEqual(e2.exception.code, -32800)

            with self.assertRaises(nyx.NyxCommandError) as e3:
                s.call("err_cmd")
            self.assertEqual(e3.exception.code, -32001)
            self.assertEqual(e3.exception.cmd, "err_cmd")
            self.assertEqual(e3.exception.data, {"cmd": "err_cmd"})
            self.assertIn("engine log line", e3.exception.stderr_tail)
        h.join()

    def test_catalog_cached_batch_and_ephemeral_loop(self) -> None:
        catalog_calls = 0
        solve_args: list[dict[str, Any]] = []

        def handler(msg, send, raw_out, err_out):
            nonlocal catalog_calls
            if isinstance(msg, list):
                # Reply in reverse order to test id correlation
                replies = []
                for item in reversed(msg):
                    cmd = item["params"]["cmd"]
                    args = item["params"]["args"]
                    if cmd == "solve_run":
                        solve_args.append(dict(args))
                    replies.append({"jsonrpc": "2.0", "id": item["id"], "result": {"cmd": cmd, "args": args}})
                send(replies)
                return True
            if msg.get("method") == "catalog":
                catalog_calls += 1
                send({"jsonrpc": "2.0", "id": msg["id"], "result": [{"name": "ping", "title": "Ping"}]})
                return True
            if msg.get("method") == "call":
                cmd = msg["params"]["cmd"]
                args = msg["params"]["args"]
                if cmd == "solve_run":
                    solve_args.append(dict(args))
                send({"jsonrpc": "2.0", "id": msg["id"], "result": {"cmd": cmd, "args": args}})
                return True
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(handler)
        with h.make_session() as s:
            c1 = s.commands()
            c2 = s.commands()
            c3 = s.catalog()
            self.assertEqual(c1, [{"name": "ping", "title": "Ping"}])
            self.assertEqual(c2, c1)
            self.assertEqual(c3, c1)
            self.assertEqual(catalog_calls, 1)

            self.assertEqual(s.batch([]), [])
            batch_res = s.batch([("a", {"x": 1}), ("b", {"y": 2})])
            self.assertEqual(
                batch_res,
                [{"cmd": "a", "args": {"x": 1}}, {"cmd": "b", "args": {"y": 2}}],
            )

            s.solve_run()
            with s.ephemeral_loop():
                s.solve_run()
                s.solve_run(save_fields=True)
                s.batch([("solve_run", {"physics": "ems"})])
            s.solve_run()
        h.join()

        self.assertEqual(solve_args[0], {})
        self.assertEqual(solve_args[1], {"save_fields": False})
        self.assertEqual(solve_args[2], {"save_fields": True})
        self.assertEqual(solve_args[3], {"physics": "ems", "save_fields": False})
        self.assertEqual(solve_args[4], {})

    def test_premature_eof_and_stderr_ring_buffer(self) -> None:
        big_stderr = b"A" * 70_000 + b"TAIL_MARKER\n"

        def handler(msg, send, raw_out, err_out):
            if msg.get("method") == "array":
                header = json.dumps(
                    {
                        "jsonrpc": "2.0",
                        "id": msg["id"],
                        "result": {"binary_bytes": 64, "dtype": "<f8", "shape": [8], "meta": {}},
                    }
                ).encode("utf-8") + b"\n"
                raw_out.write(header)
                raw_out.write(b"\x00" * 16)
                raw_out.flush()
                return False
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(handler, stderr_bytes=big_stderr)
        with self.assertRaises(nyx.NyxProcessCrashedError) as ctx:
            with h.make_session() as s:
                time.sleep(0.05)
                self.assertLessEqual(len(s.stderr_tail.encode("utf-8")), 64 * 1024)
                self.assertTrue(s.stderr_tail.endswith("TAIL_MARKER\n"))
                s.mesh_points()
        self.assertIn("premature EOF", ctx.exception.message)
        h.join()

    def test_keyboard_interrupt_cancels_cleanly_leaving_session_healthy(self) -> None:
        cancelled_ids: list[int] = []

        def handler(msg, send, raw_out, err_out):
            method = msg.get("method")
            if method == "notifications/cancelled":
                req_id = msg["params"]["id"]
                cancelled_ids.append(req_id)
                send(
                    {
                        "jsonrpc": "2.0",
                        "id": req_id,
                        "error": {"code": -32800, "message": "cancelled"},
                    }
                )
                return True
            if method == "call" and msg["params"]["cmd"] == "slow_op":
                # Do not reply immediately; wait for notifications/cancelled
                return True
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(handler)
        with h.make_session(cancel_timeout=2.0) as s:
            orig_get = s._rx_queue.get
            calls = 0

            def raise_once_on_wait(*args, **kwargs):
                nonlocal calls
                calls += 1
                if calls == 1:
                    raise KeyboardInterrupt()
                return orig_get(*args, **kwargs)

            with mock.patch.object(s._rx_queue, "get", side_effect=raise_once_on_wait):
                with self.assertRaises(KeyboardInterrupt):
                    s.slow_op()

            # Session must still be open and healthy after clean cancellation
            self.assertFalse(s._closed)
            self.assertEqual(s.ping(), {"pong": True})
        h.join()
        self.assertEqual(len(cancelled_ids), 1)

    def test_second_keyboard_interrupt_or_timeout_terminates(self) -> None:
        def handler(msg, send, raw_out, err_out):
            if msg.get("method") in ("call", "notifications/cancelled"):
                return True  # never replies
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(handler)
        s = h.make_session(cancel_timeout=0.05)
        with mock.patch.object(s._rx_queue, "get", side_effect=KeyboardInterrupt):
            with self.assertRaises(KeyboardInterrupt):
                s.slow_op()
        self.assertTrue(s._closed)
        h.join()

    def test_export_nys_and_open_h5(self) -> None:
        script_text = "# test\nnyx.project_new(dim=2)\n"

        def handler(msg, send, raw_out, err_out):
            if msg.get("method") == "call" and msg["params"]["cmd"] == "project_script":
                send(
                    {
                        "jsonrpc": "2.0",
                        "id": msg["id"],
                        "result": {"script": script_text, "form": "commands", "commands": 1},
                    }
                )
                return True
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(handler)
        with tempfile.TemporaryDirectory() as tmp:
            out_path = Path(tmp) / "sub" / "model.nys"
            with h.make_session() as s:
                got = s.export_nys(out_path)
                self.assertEqual(got, script_text)
                self.assertEqual(out_path.read_text(encoding="utf-8"), script_text)

                with mock.patch.dict(sys.modules, {"h5py": None}):
                    with self.assertRaises(ImportError) as exc:
                        s.open_h5("results.h5")
                    self.assertIn("h5py", str(exc.exception))

                fake_h5py = mock.MagicMock()
                fake_h5py.File.return_value = "h5-handle"
                with mock.patch.dict(sys.modules, {"h5py": fake_h5py}):
                    self.assertEqual(s.open_h5("results.h5"), "h5-handle")
                    fake_h5py.File.assert_called_once_with("results.h5", "r")
        h.join()

    def test_array_edge_cases_and_session_close_idempotent(self) -> None:
        self.assertEqual(_client._decode_array(bytearray(0), "<f8", [0, 2], use_numpy=False), [])
        self.assertEqual(_client._decode_array(bytearray(0), "<f8", [2, 0], use_numpy=False), [[], []])
        self.assertEqual(
            _client._decode_array(bytearray(struct.pack("<d", 3.5)), "<f8", [], use_numpy=False),
            3.5,
        )
        with self.assertRaises(nyx.NyxProtocolMismatchError):
            _client._decode_array(bytearray(8), "<f8", [2, 2], use_numpy=False)
        with self.assertRaises(nyx.NyxProtocolMismatchError):
            _client._decode_array(bytearray(8), "<i4", [2], use_numpy=False)

        empty_grid = nyx.SliceGrid(
            values=[],
            u_coords=[],
            v_coords=[],
            origin=[],
            u=[],
            v=[],
            complex=False,
            shape=(0, 0),
            inside_count=0,
            total_points=0,
            stale=False,
            age_s=None,
            validated=None,
            physics=[],
            meta={},
        )
        with self.assertRaises(ValueError):
            _ = empty_grid.extent

        h = _PipeServerHarness(_default_handler)
        s = h.make_session()
        s.close()
        s.close()  # idempotent
        with self.assertRaises(nyx.NyxError):
            s.ping()
        h.join()

    def test_invalid_json_from_server_raises_crashed(self) -> None:
        def bad_json(msg, send, raw_out, err_out):
            if msg.get("method") == "ping":
                raw_out.write(b"{not-valid-json\n")
                raw_out.flush()
                return False
            return _default_handler(msg, send, raw_out, err_out)

        h = _PipeServerHarness(bad_json)
        with h.make_session() as s:
            with self.assertRaises(nyx.NyxProcessCrashedError):
                s.ping()
        h.join()


if __name__ == "__main__":
    unittest.main()
