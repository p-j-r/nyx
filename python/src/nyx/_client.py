# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
"""Self-contained pure-Python stdio JSON-RPC client for nyx.

This module uses only the Python 3.10+ standard library (with optional lazy
imports of ``numpy`` for zero-copy array decoding and ``h5py`` inside
``Session.open_h5``) so ``nyx api python`` can emit it verbatim as a single
zero-install file.
"""

from __future__ import annotations

import array
from collections import deque
from collections.abc import Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
import json
import os
from pathlib import Path
import queue
import shutil
import subprocess
import sys
import threading
import time
from typing import Any, Iterator

__version__ = "0.5.0"
PROTOCOL_VERSION = 1

_STDERR_MAX_BYTES = 64 * 1024
_MAX_BATCH_LEN = 64
_WAIT_POLL_STEP_S = 0.1
_STRIPPED_LOADER_ENV_VARS = frozenset(
    {
        "LD_PRELOAD",
        "LD_LIBRARY_PATH",
        "DYLD_INSERT_LIBRARIES",
        "DYLD_LIBRARY_PATH",
        "SSLKEYLOGFILE",
    }
)
_DTYPE_ITEMSIZE = {
    "<f8": 8,
    "<c16": 16,
}

_EOF = "eof"
_ERROR = "error"
_MSG = "msg"


class NyxError(Exception):
    """Base exception raised for all nyx RPC client failures."""

    def __init__(
        self,
        message: str,
        *,
        code: int | None = None,
        data: Any = None,
        stderr_tail: str = "",
    ) -> None:
        self.message = message
        self.code = code
        self.data = data
        self.stderr_tail = stderr_tail
        super().__init__(self._format_message())

    def _format_message(self) -> str:
        head = f"[{self.code}] {self.message}" if self.code is not None else self.message
        tail = self.stderr_tail.strip()
        if tail:
            return f"{head}\nstderr:\n{tail}"
        return head


class NyxNotFoundError(NyxError):
    """Raised when no nyx / nyx-mcp executable can be located."""


class NyxProtocolMismatchError(NyxError):
    """Raised when the server and client RPC protocol versions are incompatible."""


class NyxCommandError(NyxError):
    """Raised when an engine command or JSON-RPC request returns an error."""

    def __init__(
        self,
        message: str,
        *,
        cmd: str | None = None,
        code: int | None = None,
        data: Any = None,
        stderr_tail: str = "",
    ) -> None:
        self.cmd = cmd
        super().__init__(message, code=code, data=data, stderr_tail=stderr_tail)


class NyxCancelledError(NyxError):
    """Raised when an RPC request is cancelled on the server (-32800)."""


class NyxProcessCrashedError(NyxError):
    """Raised when the nyx child process exits unexpectedly or breaks framing."""

    def __init__(
        self,
        message: str,
        *,
        returncode: int | None = None,
        code: int | None = None,
        data: Any = None,
        stderr_tail: str = "",
    ) -> None:
        self.returncode = returncode
        super().__init__(message, code=code, data=data, stderr_tail=stderr_tail)


@dataclass
class SliceGrid:
    """2D gridded slice returned by ``Session.slice_grid_array``."""

    values: Any
    u_coords: list[float]
    v_coords: list[float]
    origin: list[float]
    u: list[float]
    v: list[float]
    complex: bool
    shape: tuple[int, ...]
    inside_count: int
    total_points: int
    stale: bool
    age_s: float | None
    validated: Any
    physics: list[str]
    meta: dict[str, Any]

    @property
    def extent(self) -> list[float]:
        """Return ``[u_min, u_max, v_min, v_max]`` suitable for ``imshow(..., extent=...)``."""
        if not self.u_coords or not self.v_coords:
            raise ValueError("SliceGrid coordinate axes are empty")
        return [
            float(self.u_coords[0]),
            float(self.u_coords[-1]),
            float(self.v_coords[0]),
            float(self.v_coords[-1]),
        ]


def _exe_names() -> tuple[str, str]:
    if sys.platform == "win32":
        return ("nyx-mcp.exe", "nyx.exe")
    return ("nyx-mcp", "nyx")


def _rpc_flag_for(path: Path) -> str:
    return "--rpc" if path.stem.lower().startswith("nyx-mcp") else "rpc"


def _abs_path(path: Path) -> Path:
    return Path(os.path.abspath(os.fspath(path)))


def _resolve_explicit_exe(raw: str | os.PathLike[str], source: str) -> tuple[list[str], Path]:
    text = os.fspath(raw).strip()
    if not text:
        raise NyxNotFoundError(f"{source} is empty")
    cand = Path(text)
    has_sep = os.sep in text or (os.altsep is not None and os.altsep in text)
    if cand.is_file():
        abs_p = _abs_path(cand)
        return ([str(abs_p), _rpc_flag_for(cand)], abs_p)
    if not has_sep:
        which_hit = shutil.which(text)
        if which_hit:
            p = _abs_path(Path(which_hit))
            return ([str(p), _rpc_flag_for(p)], p)
    raise NyxNotFoundError(f"{source} points to missing nyx executable: {text}")


def _safe_home() -> Path | None:
    try:
        return Path.home()
    except RuntimeError:
        return None


def _safe_cwd() -> Path | None:
    try:
        return Path.cwd()
    except OSError:
        return None


def _read_manifest_bin_dirs(manifest_path: Path) -> list[Path]:
    if not manifest_path.is_file():
        return []
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        return []
    if not isinstance(data, dict):
        return []
    out: list[Path] = []
    bin_dir = data.get("bin_dir")
    if isinstance(bin_dir, str) and bin_dir.strip():
        out.append(Path(bin_dir.strip()))
    install_root = data.get("install_root")
    if isinstance(install_root, str) and install_root.strip():
        root = Path(install_root.strip())
        if sys.platform == "darwin":
            out.append(root / "Contents" / "MacOS")
        else:
            out.append(root / "bin")
    return out


def _managed_install_dirs(home: Path | None) -> list[Path]:
    dirs: list[Path] = []
    manifests: list[Path] = []

    if sys.platform == "win32":
        local_app = os.environ.get("LOCALAPPDATA", "").strip()
        prog_files = os.environ.get("ProgramFiles", "").strip()
        win_roots: list[Path] = []
        if local_app:
            win_roots.append(Path(local_app) / "Programs" / "nyx")
        if home is not None:
            win_roots.append(home / "AppData" / "Local" / "Programs" / "nyx")
        if prog_files:
            win_roots.append(Path(prog_files) / "nyx")
        win_roots.append(Path(r"C:\Program Files\nyx"))
        for r in win_roots:
            manifests.append(r / "install-manifest.json")
            dirs.append(r / "bin")
    elif sys.platform == "darwin":
        if home is not None:
            manifests.append(
                home / "Library" / "Application Support" / "nyx" / "install" / "install-manifest.json"
            )
            manifests.append(home / "Applications" / ".nyx-install" / "install-manifest.json")
        manifests.append(Path("/Library/Application Support/nyx/install/install-manifest.json"))
        manifests.append(Path("/Applications/.nyx-install/install-manifest.json"))
        if home is not None:
            dirs.append(home / "Applications" / "Nyx.app" / "Contents" / "MacOS")
            dirs.append(home / ".local" / "bin")
        dirs.append(Path("/Applications/Nyx.app/Contents/MacOS"))
        dirs.append(Path("/usr/local/bin"))
    else:
        xdg_data = os.environ.get("XDG_DATA_HOME", "").strip()
        if xdg_data:
            manifests.append(Path(xdg_data) / "nyx" / "install-manifest.json")
            dirs.append(Path(xdg_data) / "nyx" / "bin")
        if home is not None:
            manifests.append(home / ".local" / "share" / "nyx" / "install-manifest.json")
            dirs.append(home / ".local" / "share" / "nyx" / "bin")
            dirs.append(home / ".local" / "bin")
        manifests.append(Path("/usr/local/lib/nyx/install-manifest.json"))
        manifests.append(Path("/opt/nyx/install-manifest.json"))
        dirs.append(Path("/opt/nyx/bin"))
        dirs.append(Path("/usr/local/lib/nyx/bin"))
        dirs.append(Path("/usr/local/bin"))

    manifest_dirs: list[Path] = []
    for m in manifests:
        manifest_dirs.extend(_read_manifest_bin_dirs(m))
    return manifest_dirs + dirs


def _cargo_bin_dirs(home: Path | None) -> list[Path]:
    dirs: list[Path] = []
    cargo_home = os.environ.get("CARGO_HOME", "").strip()
    if cargo_home:
        dirs.append(Path(cargo_home) / "bin")
    if home is not None:
        dirs.append(home / ".cargo" / "bin")
    return dirs


def _cargo_target_dirs() -> list[Path]:
    dirs: list[Path] = []
    profiles = ("release", "ci", "debug")
    target_env = os.environ.get("CARGO_TARGET_DIR", "").strip()
    if target_env:
        base = Path(target_env)
        for prof in profiles:
            dirs.append(base / prof)

    roots: list[Path] = []
    cwd = _safe_cwd()
    if cwd is not None:
        roots.append(cwd)
    roots.append(Path(__file__).resolve().parent)

    for root in roots:
        cur: Path | None = root
        for _ in range(6):
            if cur is None:
                break
            tdir = cur / "target"
            if tdir.is_dir():
                for prof in profiles:
                    dirs.append(tdir / prof)
            parent = cur.parent
            cur = None if parent == cur else parent
    return dirs


def _pick_from_dir(directory: Path, mcp_name: str, nyx_name: str) -> tuple[list[str], Path] | None:
    mcp_cand = directory / mcp_name
    if mcp_cand.is_file():
        p = _abs_path(mcp_cand)
        return ([str(p), "--rpc"], p)
    nyx_cand = directory / nyx_name
    if nyx_cand.is_file():
        p = _abs_path(nyx_cand)
        return ([str(p), "rpc"], p)
    return None


def find_nyx_binary(executable: str | os.PathLike[str] | None = None) -> tuple[list[str], Path]:
    """Locate the ``nyx-mcp`` (preferred) or ``nyx`` executable and RPC CLI arguments.

    Precedence:
      1. Explicit ``executable`` argument
      2. ``NYX_BIN`` environment variable
      3. ``NYX_MCP`` environment variable
      4. ``PATH`` lookup via ``shutil.which`` (``nyx-mcp``, then ``nyx``)
      5. Managed install receipts (``install-manifest.json``) and standard OS install paths
      6. ``$CARGO_HOME/bin`` and ``~/.cargo/bin``
      7. ``CARGO_TARGET_DIR`` and local ``target/{release,ci,debug}`` build directories
    """
    if executable is not None:
        return _resolve_explicit_exe(executable, "executable")

    nyx_bin = os.environ.get("NYX_BIN", "").strip()
    if nyx_bin:
        return _resolve_explicit_exe(nyx_bin, "NYX_BIN")

    nyx_mcp = os.environ.get("NYX_MCP", "").strip()
    if nyx_mcp:
        return _resolve_explicit_exe(nyx_mcp, "NYX_MCP")

    mcp_name, nyx_name = _exe_names()

    which_mcp = shutil.which("nyx-mcp")
    if which_mcp:
        p = _abs_path(Path(which_mcp))
        return ([str(p), "--rpc"], p)

    which_nyx = shutil.which("nyx")
    if which_nyx:
        p = _abs_path(Path(which_nyx))
        for sibling_dir in (p.parent, Path(which_nyx).resolve().parent):
            sibling_mcp = sibling_dir / mcp_name
            if sibling_mcp.is_file():
                mp = _abs_path(sibling_mcp)
                return ([str(mp), "--rpc"], mp)
        return ([str(p), "rpc"], p)

    home = _safe_home()
    candidates = _managed_install_dirs(home) + _cargo_bin_dirs(home) + _cargo_target_dirs()
    seen: set[str] = set()
    for d in candidates:
        key = os.path.normcase(os.path.abspath(os.fspath(d)))
        if key in seen:
            continue
        seen.add(key)
        hit = _pick_from_dir(d, mcp_name, nyx_name)
        if hit is not None:
            return hit

    raise NyxNotFoundError(
        "Could not locate 'nyx-mcp' or 'nyx' executable. "
        "Install nyx, add it to PATH, pass executable=..., or set NYX_BIN / NYX_MCP."
    )


def _try_import_numpy() -> Any:
    try:
        import numpy as np  # type: ignore[import-not-found]
    except ImportError:
        return None
    return np


def _reshape_list(flat: list[Any], shape: Sequence[int]) -> Any:
    if not shape:
        return flat[0]
    if len(shape) == 1:
        return flat
    stride = 1
    for dim in shape[1:]:
        stride *= dim
    n = shape[0]
    if stride == 0:
        return [_reshape_list([], shape[1:]) for _ in range(n)]
    return [
        _reshape_list(flat[i * stride : (i + 1) * stride], shape[1:])
        for i in range(n)
    ]


def _decode_array(
    buf: bytearray,
    dtype: str,
    shape: Sequence[int],
    *,
    use_numpy: bool = True,
) -> Any:
    if dtype not in _DTYPE_ITEMSIZE:
        raise NyxProtocolMismatchError(f"unsupported binary array dtype: {dtype!r}")
    norm_shape: list[int] = []
    n_elems = 1
    for dim in shape:
        if not isinstance(dim, int) or isinstance(dim, bool) or dim < 0:
            raise NyxProtocolMismatchError(f"invalid binary array shape: {shape!r}")
        norm_shape.append(dim)
        n_elems *= dim
    expected = n_elems * _DTYPE_ITEMSIZE[dtype]
    if len(buf) != expected:
        raise NyxProtocolMismatchError(
            f"binary frame length mismatch: got {len(buf)} bytes, expected {expected} "
            f"for dtype={dtype!r} shape={norm_shape!r}"
        )

    if use_numpy:
        np = _try_import_numpy()
        if np is not None:
            return np.frombuffer(buf, dtype=dtype).reshape(norm_shape)

    arr = array.array("d")
    arr.frombytes(buf)
    if sys.byteorder != "little":
        arr.byteswap()
    if dtype == "<c16":
        flat: list[Any] = [complex(arr[i], arr[i + 1]) for i in range(0, len(arr), 2)]
    else:
        flat = list(arr)
    return _reshape_list(flat, norm_shape)


def _map_rpc_error(
    error_obj: Any,
    *,
    cmd: str | None = None,
    stderr_tail: str = "",
) -> NyxError:
    if isinstance(error_obj, Mapping):
        raw_code = error_obj.get("code")
        code = raw_code if isinstance(raw_code, int) and not isinstance(raw_code, bool) else None
        raw_msg = error_obj.get("message")
        msg = raw_msg if isinstance(raw_msg, str) else json.dumps(error_obj)
        data = error_obj.get("data")
    else:
        code = None
        msg = str(error_obj)
        data = None

    if code == -32000:
        return NyxProtocolMismatchError(msg, code=code, data=data, stderr_tail=stderr_tail)
    if code == -32800:
        return NyxCancelledError(msg, code=code, data=data, stderr_tail=stderr_tail)
    return NyxCommandError(msg, cmd=cmd, code=code, data=data, stderr_tail=stderr_tail)


class _WireReader:
    """Line-buffered NDJSON and exact-length binary frame reader over a binary stream."""

    def __init__(self, stream: Any) -> None:
        self._stream = stream
        self._pending = bytearray()

    def _read_chunk(self) -> bytes:
        read1 = getattr(self._stream, "read1", None)
        if callable(read1):
            data = read1(65536)
        else:
            data = self._stream.read(65536)
        return data or b""

    def read_line(self) -> bytes:
        while True:
            nl = self._pending.find(b"\n")
            if nl != -1:
                line = bytes(self._pending[: nl + 1])
                del self._pending[: nl + 1]
                return line
            chunk = self._read_chunk()
            if not chunk:
                if self._pending:
                    line = bytes(self._pending)
                    self._pending.clear()
                    return line
                return b""
            self._pending.extend(chunk)

    def read_exact_into(self, buf: bytearray) -> None:
        total = len(buf)
        offset = 0
        if self._pending:
            take = min(total, len(self._pending))
            buf[:take] = self._pending[:take]
            del self._pending[:take]
            offset = take
        readinto = getattr(self._stream, "readinto", None)
        mv = memoryview(buf)
        try:
            while offset < total:
                if callable(readinto):
                    n = readinto(mv[offset:])
                    if not n:
                        raise NyxProcessCrashedError(
                            f"premature EOF reading binary frame ({offset} of {total} bytes)"
                        )
                    offset += n
                else:
                    chunk = self._stream.read(total - offset)
                    if not chunk:
                        raise NyxProcessCrashedError(
                            f"premature EOF reading binary frame ({offset} of {total} bytes)"
                        )
                    end = offset + len(chunk)
                    buf[offset:end] = chunk
                    offset = end
        finally:
            mv.release()


def _stripped_child_env() -> dict[str, str]:
    env = os.environ.copy()
    for key in list(env):
        if key.upper() in _STRIPPED_LOADER_ENV_VARS:
            env.pop(key, None)
    return env


class Session:
    """Synchronous JSON-RPC 2.0 session with a ``nyx`` / ``nyx-mcp`` stdio child process."""

    def __init__(
        self,
        executable: str | os.PathLike[str] | None = None,
        *,
        workspace: str | os.PathLike[str] | None = None,
        workflow: str | None = None,
        store: bool = True,
        sandbox: str | os.PathLike[str] | None = None,
        isolate: bool = False,
        owner: str = "python",
        ephemeral: bool = False,
        timeout: float | None = None,
        cancel_timeout: float = 5.0,
    ) -> None:
        base_argv, exe_path = find_nyx_binary(executable)
        argv = list(base_argv)
        if workspace is not None:
            argv.extend(["--workspace", os.fspath(workspace)])
            if not store:
                argv.append("--no-store")
        if workflow is not None:
            argv.extend(["--workflow", workflow])
        if sandbox is not None:
            argv.extend(["--sandbox", os.fspath(sandbox)])
        if isolate:
            argv.append("--isolate")
        if owner:
            argv.extend(["--owner", owner])
        if ephemeral:
            argv.append("--ephemeral")

        popen_kwargs: dict[str, Any] = {
            "stdin": subprocess.PIPE,
            "stdout": subprocess.PIPE,
            "stderr": subprocess.PIPE,
            "bufsize": 0,
            "env": _stripped_child_env(),
        }
        if sys.platform == "win32":
            create_no_window = getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
            create_new_group = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x00000200)
            popen_kwargs["creationflags"] = create_no_window | create_new_group
        else:
            popen_kwargs["start_new_session"] = True

        try:
            proc = subprocess.Popen(argv, **popen_kwargs)
        except FileNotFoundError as exc:
            raise NyxNotFoundError(f"nyx executable not found: {exe_path}") from exc
        except OSError as exc:
            raise NyxProcessCrashedError(f"failed to start nyx process {argv!r}: {exc}") from exc
        assert proc.stdin is not None
        assert proc.stdout is not None
        assert proc.stderr is not None

        self.executable: Path | None = exe_path
        self.argv: list[str] = argv
        self._init_transport(
            proc.stdin,
            proc.stdout,
            proc.stderr,
            proc=proc,
            timeout=timeout,
            cancel_timeout=cancel_timeout,
        )
        try:
            self._initialize()
        except Exception:
            self.close()
            raise

    @classmethod
    def _from_streams(
        cls,
        stdin: Any,
        stdout: Any,
        stderr: Any = None,
        *,
        proc: Any = None,
        timeout: float | None = None,
        cancel_timeout: float = 5.0,
        initialize: bool = True,
    ) -> Session:
        """Internal constructor for testing with mock or pipe streams."""
        obj = cls.__new__(cls)
        obj.executable = None
        obj.argv = []
        obj._init_transport(
            stdin,
            stdout,
            stderr,
            proc=proc,
            timeout=timeout,
            cancel_timeout=cancel_timeout,
        )
        if initialize:
            try:
                obj._initialize()
            except Exception:
                obj.close()
                raise
        return obj

    def _init_transport(
        self,
        stdin: Any,
        stdout: Any,
        stderr: Any,
        *,
        proc: Any,
        timeout: float | None,
        cancel_timeout: float,
    ) -> None:
        self._proc = proc
        self._stdin = stdin
        self._stdout = stdout
        self._stderr = stderr
        self._timeout = timeout
        self._cancel_timeout = cancel_timeout

        self._closed = False
        self._shutdown_sent = False
        self._next_req_id = 0
        self._write_lock = threading.Lock()
        self._rx_queue: queue.Queue[tuple[str, Any]] = queue.Queue()
        self._stashed: dict[Any, tuple[Any, bytearray | None]] = {}
        self._catalog_cache: list[dict[str, Any]] | None = None
        self._default_save_fields: bool | None = None
        self._default_store_fields: str | None = None
        self.server_info: dict[str, Any] = {}

        self._stderr_lock = threading.Lock()
        self._stderr_chunks: deque[bytes] = deque()
        self._stderr_size = 0
        self._stderr_thread: threading.Thread | None = None
        if stderr is not None:
            self._stderr_thread = threading.Thread(
                target=self._drain_stderr,
                name="nyx-rpc-stderr",
                daemon=True,
            )
            self._stderr_thread.start()

        self._reader_thread = threading.Thread(
            target=self._reader_loop,
            name="nyx-rpc-stdout",
            daemon=True,
        )
        self._reader_thread.start()

    @property
    def stderr_tail(self) -> str:
        """Last 64 KiB of UTF-8 decoded stderr output from the child process."""
        with self._stderr_lock:
            raw = b"".join(self._stderr_chunks)
        return raw.decode("utf-8", errors="replace")

    def _append_stderr(self, chunk: bytes) -> None:
        if not chunk:
            return
        with self._stderr_lock:
            self._stderr_chunks.append(chunk)
            self._stderr_size += len(chunk)
            while self._stderr_size > _STDERR_MAX_BYTES and self._stderr_chunks:
                if len(self._stderr_chunks) == 1 and len(self._stderr_chunks[0]) > _STDERR_MAX_BYTES:
                    self._stderr_chunks[0] = self._stderr_chunks[0][-_STDERR_MAX_BYTES:]
                    self._stderr_size = len(self._stderr_chunks[0])
                    break
                removed = self._stderr_chunks.popleft()
                self._stderr_size -= len(removed)

    def _drain_stderr(self) -> None:
        try:
            while True:
                chunk = self._stderr.read(4096)
                if not chunk:
                    break
                self._append_stderr(chunk)
        except Exception:
            pass

    def _reader_loop(self) -> None:
        reader = _WireReader(self._stdout)
        try:
            while True:
                raw_line = reader.read_line()
                if not raw_line:
                    self._rx_queue.put((_EOF, None))
                    return
                stripped = raw_line.rstrip(b"\r\n")
                if not stripped:
                    continue
                try:
                    msg = json.loads(stripped.decode("utf-8"))
                except Exception as exc:
                    self._rx_queue.put(
                        (
                            _ERROR,
                            NyxProcessCrashedError(
                                f"invalid JSON from nyx server: {exc}",
                                stderr_tail=self.stderr_tail,
                            ),
                        )
                    )
                    return

                # Skip unsolicited JSON-RPC notifications (messages without an "id").
                if isinstance(msg, dict) and "id" not in msg:
                    continue
                if (
                    isinstance(msg, dict)
                    and msg.get("id") is None
                    and "method" in msg
                    and "error" not in msg
                    and "result" not in msg
                ):
                    continue

                buf: bytearray | None = None
                if (
                    isinstance(msg, dict)
                    and isinstance(msg.get("result"), dict)
                    and isinstance(msg["result"].get("binary_bytes"), int)
                    and not isinstance(msg["result"].get("binary_bytes"), bool)
                ):
                    n_bytes = msg["result"]["binary_bytes"]
                    if n_bytes < 0:
                        self._rx_queue.put(
                            (
                                _ERROR,
                                NyxProtocolMismatchError(
                                    f"negative binary_bytes from server: {n_bytes}",
                                    stderr_tail=self.stderr_tail,
                                ),
                            )
                        )
                        return
                    buf = bytearray(n_bytes)
                    if n_bytes > 0:
                        reader.read_exact_into(buf)

                self._rx_queue.put((_MSG, (msg, buf)))
        except NyxProcessCrashedError as exc:
            self._rx_queue.put((_ERROR, exc))
        except Exception as exc:
            self._rx_queue.put(
                (
                    _ERROR,
                    NyxProcessCrashedError(
                        f"stdout reader failed: {exc}",
                        stderr_tail=self.stderr_tail,
                    ),
                )
            )

    def _alloc_id(self) -> int:
        self._next_req_id += 1
        return self._next_req_id

    def _send_json(self, payload: Any) -> None:
        line = json.dumps(payload, separators=(",", ":"), allow_nan=False).encode("utf-8") + b"\n"
        with self._write_lock:
            if self._closed:
                raise NyxError("nyx session is closed")
            try:
                self._stdin.write(line)
                self._stdin.flush()
            except OSError as exc:
                rc = self._wait_exit_code()
                raise NyxProcessCrashedError(
                    f"failed writing to nyx stdin: {exc}",
                    returncode=rc,
                    stderr_tail=self.stderr_tail,
                ) from exc

    def _wait_exit_code(self, wait_s: float = 0.2) -> int | None:
        if self._proc is None:
            return None
        rc = self._proc.poll()
        if rc is None and wait_s > 0:
            try:
                rc = self._proc.wait(timeout=wait_s)
            except Exception:
                rc = self._proc.poll()
        return rc

    def _crashed_error(self, message: str) -> NyxProcessCrashedError:
        rc = self._wait_exit_code()
        if self._stderr_thread is not None and self._stderr_thread.is_alive() and (
            self._proc is None or rc is not None
        ):
            self._stderr_thread.join(timeout=0.1)
        return NyxProcessCrashedError(message, returncode=rc, stderr_tail=self.stderr_tail)

    def _wait_for_message(
        self,
        expected: int | set[int],
        *,
        timeout: float | None = None,
    ) -> tuple[Any, bytearray | None]:
        if isinstance(expected, int) and expected in self._stashed:
            return self._stashed.pop(expected)

        deadline = None if timeout is None else time.monotonic() + max(0.0, timeout)
        while True:
            step = _WAIT_POLL_STEP_S
            if deadline is not None:
                rem = deadline - time.monotonic()
                if rem <= 0:
                    raise TimeoutError("timed out waiting for nyx RPC response")
                step = min(step, rem)
            try:
                kind, payload = self._rx_queue.get(timeout=step)
            except queue.Empty:
                continue

            if kind == _EOF:
                raise self._crashed_error("nyx process closed stdout unexpectedly")
            if kind == _ERROR:
                exc = payload
                if isinstance(exc, NyxProcessCrashedError) and exc.returncode is None:
                    exc = NyxProcessCrashedError(
                        exc.message,
                        returncode=self._wait_exit_code(),
                        code=exc.code,
                        data=exc.data,
                        stderr_tail=exc.stderr_tail or self.stderr_tail,
                    )
                elif isinstance(exc, NyxError) and not exc.stderr_tail:
                    exc.stderr_tail = self.stderr_tail
                raise exc

            msg, buf = payload
            if isinstance(expected, set):
                if isinstance(msg, list):
                    return (msg, None)
                if isinstance(msg, dict) and msg.get("id") is None and "error" in msg:
                    raise _map_rpc_error(msg["error"], stderr_tail=self.stderr_tail)
                if isinstance(msg, dict) and "id" in msg:
                    self._stashed[msg["id"]] = (msg, buf)
                continue

            if isinstance(msg, dict):
                msg_id = msg.get("id")
                if msg_id == expected:
                    return (msg, buf)
                if msg_id is None and "error" in msg:
                    raise _map_rpc_error(msg["error"], stderr_tail=self.stderr_tail)
                self._stashed[msg_id] = (msg, buf)

    def _wait_with_cancel(
        self,
        expected: int | set[int],
        cancel_ids: Sequence[int],
        *,
        timeout: float | None,
    ) -> tuple[Any, bytearray | None]:
        try:
            return self._wait_for_message(expected, timeout=timeout)
        except KeyboardInterrupt:
            try:
                for cid in cancel_ids:
                    self._send_json(
                        {
                            "jsonrpc": "2.0",
                            "method": "notifications/cancelled",
                            "params": {"id": cid},
                        }
                    )
            except Exception:
                self._terminate_abruptly()
                raise
            try:
                self._wait_for_message(expected, timeout=self._cancel_timeout)
            except (KeyboardInterrupt, TimeoutError, NyxError):
                self._terminate_abruptly()
                raise KeyboardInterrupt
            raise

    def _request_raw(
        self,
        method: str,
        params: Any = None,
        *,
        cmd: str | None = None,
        timeout: float | None = None,
    ) -> tuple[Any, bytearray | None]:
        if self._closed:
            raise NyxError("nyx session is closed")
        with self._write_lock:
            req_id = self._alloc_id()
            req: dict[str, Any] = {"jsonrpc": "2.0", "id": req_id, "method": method}
            if params is not None:
                req["params"] = params
            line = json.dumps(req, separators=(",", ":"), allow_nan=False).encode("utf-8") + b"\n"
            if self._closed:
                raise NyxError("nyx session is closed")
            try:
                self._stdin.write(line)
                self._stdin.flush()
            except OSError as exc:
                raise self._crashed_error(f"failed writing {method!r} to nyx stdin: {exc}") from exc

        eff_timeout = self._timeout if timeout is None else timeout
        msg, buf = self._wait_with_cancel(req_id, (req_id,), timeout=eff_timeout)
        if isinstance(msg, dict) and "error" in msg and msg["error"] is not None:
            raise _map_rpc_error(msg["error"], cmd=cmd, stderr_tail=self.stderr_tail)
        return (msg.get("result") if isinstance(msg, dict) else None, buf)

    def _initialize(self) -> None:
        result, _ = self._request_raw(
            "initialize",
            {
                "protocol_min": PROTOCOL_VERSION,
                "protocol_max": PROTOCOL_VERSION,
                "client_version": __version__,
            },
        )
        if not isinstance(result, dict):
            raise NyxProtocolMismatchError(
                f"invalid initialize response from server: {result!r}",
                stderr_tail=self.stderr_tail,
            )
        proto = result.get("protocol_version")
        if isinstance(proto, bool) or proto != PROTOCOL_VERSION:
            raise NyxProtocolMismatchError(
                f"expected protocol_version={PROTOCOL_VERSION}, got {proto!r}",
                stderr_tail=self.stderr_tail,
            )
        self.server_info = dict(result)

    def ping(self) -> dict[str, Any]:
        """Send a lightweight JSON-RPC ``ping`` health check."""
        res, _ = self._request_raw("ping", {})
        return dict(res) if isinstance(res, dict) else {}

    def commands(self) -> list[dict[str, Any]]:
        """Return the engine command catalog, fetching and caching on first call."""
        if self._catalog_cache is None:
            res, _ = self._request_raw("catalog", {})
            if isinstance(res, dict) and isinstance(res.get("commands"), list):
                items = res["commands"]
            elif isinstance(res, list):
                items = res
            else:
                raise NyxProtocolMismatchError(
                    f"unexpected catalog response shape: {type(res).__name__}",
                    stderr_tail=self.stderr_tail,
                )
            self._catalog_cache = [dict(item) if isinstance(item, Mapping) else item for item in items]
        return list(self._catalog_cache)

    def catalog(self) -> list[dict[str, Any]]:
        """Alias for ``commands()`` returning the cached engine command catalog."""
        return self.commands()

    def _apply_call_defaults(self, cmd: str, args: dict[str, Any]) -> dict[str, Any]:
        if cmd == "solve_run" and self._default_save_fields is not None and "save_fields" not in args:
            args["save_fields"] = self._default_save_fields
        if cmd in ("solve_run", "sweep_run") and self._default_store_fields is not None and "store_fields" not in args:
            args["store_fields"] = self._default_store_fields
        return args

    def call(
        self,
        cmd: str,
        args: Mapping[str, Any] | None = None,
        /,
        **kwargs: Any,
    ) -> Any:
        """Invoke any nyx engine command by name with a dict and/or keyword arguments."""
        if not isinstance(cmd, str) or not cmd:
            raise TypeError("cmd must be a non-empty string")
        if args is None:
            merged: dict[str, Any] = {}
        elif isinstance(args, Mapping):
            merged = dict(args)
        else:
            raise TypeError(f"args must be a mapping or None, not {type(args).__name__}")
        if kwargs:
            merged.update(kwargs)
        self._apply_call_defaults(cmd, merged)
        res, _ = self._request_raw("call", {"cmd": cmd, "args": merged}, cmd=cmd)
        return res

    def __getattr__(self, name: str) -> Any:
        if name.startswith("_"):
            raise AttributeError(f"{type(self).__name__!r} object has no attribute {name!r}")

        def _command_proxy(args: Mapping[str, Any] | None = None, /, **kwargs: Any) -> Any:
            return self.call(name, args, **kwargs)

        _command_proxy.__name__ = name
        _command_proxy.__qualname__ = f"{type(self).__name__}.{name}"
        return _command_proxy

    def batch(self, calls: Sequence[tuple[str, Mapping[str, Any] | None]]) -> list[Any]:
        """Execute a sequence of ``(cmd, args)`` pairs via JSON-RPC 2.0 batching."""
        calls_list = list(calls)
        if not calls_list:
            return []
        out: list[Any] = []
        for start in range(0, len(calls_list), _MAX_BATCH_LEN):
            out.extend(self._batch_chunk(calls_list[start : start + _MAX_BATCH_LEN]))
        return out

    def _batch_chunk(self, chunk: Sequence[tuple[str, Mapping[str, Any] | None]]) -> list[Any]:
        if self._closed:
            raise NyxError("nyx session is closed")
        req_ids: list[int] = []
        reqs: list[dict[str, Any]] = []
        cmds: list[str] = []
        with self._write_lock:
            for cmd, raw_args in chunk:
                if not isinstance(cmd, str) or not cmd:
                    raise TypeError("batch command name must be a non-empty string")
                if raw_args is None:
                    merged: dict[str, Any] = {}
                elif isinstance(raw_args, Mapping):
                    merged = dict(raw_args)
                else:
                    raise TypeError(f"batch args must be a mapping or None, not {type(raw_args).__name__}")
                self._apply_call_defaults(cmd, merged)
                req_id = self._alloc_id()
                req_ids.append(req_id)
                cmds.append(cmd)
                reqs.append(
                    {
                        "jsonrpc": "2.0",
                        "id": req_id,
                        "method": "call",
                        "params": {"cmd": cmd, "args": merged},
                    }
                )
            line = json.dumps(reqs, separators=(",", ":"), allow_nan=False).encode("utf-8") + b"\n"
            if self._closed:
                raise NyxError("nyx session is closed")
            try:
                self._stdin.write(line)
                self._stdin.flush()
            except OSError as exc:
                raise self._crashed_error(f"failed writing batch to nyx stdin: {exc}") from exc

        id_set = set(req_ids)
        resp_list, _ = self._wait_with_cancel(id_set, req_ids, timeout=self._timeout)

        by_id: dict[Any, dict[str, Any]] = {}
        for item in resp_list:
            if isinstance(item, dict) and "id" in item:
                by_id[item["id"]] = item

        results: list[Any] = []
        for req_id, cmd in zip(req_ids, cmds):
            item = by_id.get(req_id)
            if item is None:
                raise self._crashed_error(f"missing batch response for id={req_id}")
            if "error" in item and item["error"] is not None:
                raise _map_rpc_error(item["error"], cmd=cmd, stderr_tail=self.stderr_tail)
            results.append(item.get("result"))
        return results

    def _request_array(self, kind: str, args: dict[str, Any]) -> tuple[Any, dict[str, Any]]:
        result, buf = self._request_raw(
            "array",
            {"kind": kind, "args": args},
            cmd=kind,
        )
        if not isinstance(result, dict):
            raise NyxProtocolMismatchError(
                f"invalid array response header for {kind!r}: {result!r}",
                stderr_tail=self.stderr_tail,
            )
        if buf is None:
            raise NyxProtocolMismatchError(
                f"missing binary payload for array response {kind!r}",
                stderr_tail=self.stderr_tail,
            )
        dtype = result.get("dtype")
        shape = result.get("shape")
        if not isinstance(dtype, str) or not isinstance(shape, list):
            raise NyxProtocolMismatchError(
                f"array header missing dtype/shape for {kind!r}: {result!r}",
                stderr_tail=self.stderr_tail,
            )
        values = _decode_array(buf, dtype, shape)
        return (values, result)

    def slice_grid_array(
        self,
        expr: Any,
        *,
        nx: int = 64,
        ny: int = 64,
        bounds: Any = None,
        origin: Any = None,
        u: Any = None,
        v: Any = None,
        plane: str | None = None,
        offset: float | None = None,
        physics: str | None = None,
        solution: int = 0,
        wavelength: float | None = None,
    ) -> SliceGrid:
        """Evaluate ``expr`` on a 2D regular grid and return a ``SliceGrid`` via binary stdio."""
        args: dict[str, Any] = {
            "expr": expr,
            "nx": nx,
            "ny": ny,
            "solution": solution,
        }
        optional: dict[str, Any] = {
            "bounds": bounds,
            "origin": origin,
            "u": u,
            "v": v,
            "plane": plane,
            "offset": offset,
            "physics": physics,
            "wavelength": wavelength,
        }
        for key, val in optional.items():
            if val is not None:
                args[key] = val

        values, header = self._request_array("slice_grid", args)
        meta = dict(header.get("meta") or {})
        shape_tuple = tuple(int(d) for d in header["shape"])
        n_total = 1
        for d in shape_tuple:
            n_total *= d
        age_raw = meta.get("age_s")
        return SliceGrid(
            values=values,
            u_coords=[float(x) for x in meta.get("u_coords", [])],
            v_coords=[float(x) for x in meta.get("v_coords", [])],
            origin=[float(x) for x in meta.get("origin", [])],
            u=[float(x) for x in meta.get("u", [])],
            v=[float(x) for x in meta.get("v", [])],
            complex=bool(meta.get("complex", header.get("dtype") == "<c16")),
            shape=shape_tuple,
            inside_count=int(meta.get("inside_count", n_total)),
            total_points=int(meta.get("total_points", n_total)),
            stale=bool(meta.get("stale", False)),
            age_s=float(age_raw) if age_raw is not None else None,
            validated=meta.get("validated"),
            physics=(
                [meta["physics"]]
                if isinstance(meta.get("physics"), str)
                else [str(p) for p in (meta.get("physics") or [])]
            ),
            meta=meta,
        )

    def field_array(
        self,
        physics: str,
        field: str,
        *,
        solution: int = 0,
        cell: bool | None = None,
    ) -> tuple[Any, dict[str, Any]]:
        """Fetch an untruncated field array and its metadata via binary stdio."""
        args: dict[str, Any] = {
            "physics": physics,
            "field": field,
            "solution": solution,
        }
        if cell is not None:
            args["cell"] = cell
        values, header = self._request_array("field", args)
        return (values, dict(header.get("meta") or {}))

    def mesh_points(self, *, physics: str | None = None) -> tuple[Any, dict[str, Any]]:
        """Fetch the current mesh vertex coordinates ``(n_points, dim)`` via binary stdio."""
        args: dict[str, Any] = {}
        if physics is not None:
            args["physics"] = physics
        values, header = self._request_array("mesh_points", args)
        return (values, dict(header.get("meta") or {}))

    @contextmanager
    def ephemeral_loop(self) -> Iterator[Session]:
        """Default ``save_fields=False`` on ``solve_run`` inside this block."""
        prev = self._default_save_fields
        self._default_save_fields = False
        try:
            yield self
        finally:
            self._default_save_fields = prev

    @contextmanager
    def store_fields_policy(self, policy: str | None) -> Iterator[Session]:
        """Default ``store_fields`` (``'none' | 'scalars' | 'fields'``) on ``solve_run`` / ``sweep_run`` inside this block."""
        prev = self._default_store_fields
        self._default_store_fields = policy
        try:
            yield self
        finally:
            self._default_store_fields = prev

    def open_or_create_workflow(
        self,
        title: str,
        *,
        workspace: str | os.PathLike[str] | None = None,
    ) -> Any:
        """Reuse or create ``<workspace>/workflows/<slug(title)>`` and bind the active project."""
        args: dict[str, Any] = {"workflow": title}
        if workspace is not None:
            args["workspace"] = os.fspath(workspace)
        return self.call("store_save", args)

    def export_nys(self, path: str | os.PathLike[str] | None = None) -> str:
        """Export the active project as a replayable ``.nys`` Python script."""
        res = self.call("project_script")
        if not isinstance(res, dict) or not isinstance(res.get("script"), str):
            raise NyxProtocolMismatchError(
                f"unexpected project_script response: {res!r}",
                stderr_tail=self.stderr_tail,
            )
        script = res["script"]
        if path is not None:
            out_path = Path(path)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            out_path.write_text(script, encoding="utf-8")
        return script

    def open_h5(self, path: str | os.PathLike[str]) -> Any:
        """Open a nyx HDF5 results archive in read-only mode using ``h5py``."""
        try:
            import h5py  # type: ignore[import-not-found]
        except ImportError as exc:
            raise ImportError(
                "Session.open_h5() requires 'h5py'. "
                "Install it with: pip install 'nyx-photonics[hdf5]'"
            ) from exc
        return h5py.File(os.fspath(path), "r")

    def shutdown(self) -> Any:
        """Ask the nyx RPC server to shut down cleanly."""
        if self._closed or self._shutdown_sent:
            return None
        self._shutdown_sent = True
        res, _ = self._request_raw("shutdown", {})
        return res

    def _terminate_abruptly(self) -> None:
        self._closed = True
        try:
            self._stdin.close()
        except Exception:
            pass
        if self._proc is not None:
            try:
                if self._proc.poll() is None:
                    self._proc.terminate()
                    try:
                        self._proc.wait(timeout=2.0)
                    except Exception:
                        self._proc.kill()
                        self._proc.wait(timeout=2.0)
            except Exception:
                pass
        self._join_threads()
        self._close_pipes()

    def _join_threads(self) -> None:
        current = threading.current_thread()
        for t in (self._reader_thread, self._stderr_thread):
            if t is not None and t is not current and t.is_alive():
                t.join(timeout=1.0)

    def _close_pipes(self) -> None:
        for stream in (self._stdin, self._stdout, self._stderr):
            if stream is not None:
                try:
                    stream.close()
                except Exception:
                    pass

    def close(self) -> None:
        """Shut down the session and wait cleanly for the child process and I/O threads."""
        if self._closed:
            return
        if not self._shutdown_sent and (self._proc is None or self._proc.poll() is None):
            try:
                self._shutdown_sent = True
                self._request_raw("shutdown", {}, timeout=1.5)
            except Exception:
                pass
        self._closed = True
        try:
            self._stdin.flush()
        except Exception:
            pass
        try:
            self._stdin.close()
        except Exception:
            pass

        if self._proc is not None:
            try:
                self._proc.wait(timeout=2.0)
            except Exception:
                try:
                    if self._proc.poll() is None:
                        self._proc.terminate()
                        self._proc.wait(timeout=2.0)
                except Exception:
                    try:
                        if self._proc.poll() is None:
                            self._proc.kill()
                            self._proc.wait(timeout=2.0)
                    except Exception:
                        pass

        self._join_threads()
        self._close_pipes()

    def __enter__(self) -> Session:
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            if not getattr(self, "_closed", True):
                self.close()
        except Exception:
            pass


def connect(
    executable: str | os.PathLike[str] | None = None,
    *,
    workspace: str | os.PathLike[str] | None = None,
    workflow: str | None = None,
    store: bool = True,
    sandbox: str | os.PathLike[str] | None = None,
    isolate: bool = False,
    owner: str = "python",
    ephemeral: bool = False,
    timeout: float | None = None,
    cancel_timeout: float = 5.0,
) -> Session:
    """Convenience constructor returning a connected ``nyx.Session``."""
    return Session(
        executable,
        workspace=workspace,
        workflow=workflow,
        store=store,
        sandbox=sandbox,
        isolate=isolate,
        owner=owner,
        ephemeral=ephemeral,
        timeout=timeout,
        cancel_timeout=cancel_timeout,
    )


__all__ = [
    "__version__",
    "NyxCancelledError",
    "NyxCommandError",
    "NyxError",
    "NyxNotFoundError",
    "NyxProcessCrashedError",
    "NyxProtocolMismatchError",
    "Session",
    "SliceGrid",
    "connect",
    "find_nyx_binary",
]
