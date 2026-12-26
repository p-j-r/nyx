#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
"""Auditable VVUQ Tier 1-3 release reuse gate for .github/workflows/release.yml.

Checks whether a trusted GitHub Actions workflow run (`release.yml` or `vvuq-ci.yml`
from `push`, `schedule`, `workflow_dispatch`, or `merge_group` in the same repository)
already passed all 11 required Tier 1-3 jobs on an ancestor commit whose VVUQ source
tree hash (`VVUQ_PATHS`) is byte-for-byte identical to the release commit.

Fails closed (`run_vvuq=true`) whenever any check is missing, ambiguous, or errors.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import urllib.request

VVUQ_PATHS = (
    "Cargo.toml",
    "Cargo.lock",
    "rust-toolchain.toml",
    "deny.toml",
    "crates",
    "materials",
    "benchmarks",
    "examples",
    "docs/scripting-samples",
    "docs/architecture/contracts",
    "tools/vvuq_telemetry.py",
    "tools/vvuq_ci.sh",
    "tools/vvuq_ci.ps1",
)

REQUIRED_VVUQ_JOB_SUFFIXES = (
    "Tier 1: PR Fast Gate (ubuntu-latest)",
    "Tier 1: PR Fast Gate (windows-latest)",
    "Tier 2: Workspace & Parity (ubuntu-latest, core)",
    "Tier 2: Workspace & Parity (ubuntu-latest, solvers_fem)",
    "Tier 2: Workspace & Parity (ubuntu-latest, solvers_engine)",
    "Tier 2: Workspace & Parity (windows-latest, core)",
    "Tier 2: Workspace & Parity (windows-latest, solvers_fem)",
    "Tier 2: Workspace & Parity (windows-latest, solvers_engine)",
    "Tier 3: Cross-OS Deep, Determinism, Validation & Telemetry (ubuntu-latest)",
    "Tier 3: Cross-OS Deep, Determinism, Validation & Telemetry (windows-latest)",
    "Tier 3: Cross-OS Deep, Determinism, Validation & Telemetry (macos-latest)",
)

TRUSTED_EVENTS = frozenset({"push", "schedule", "workflow_dispatch", "merge_group"})
WORKFLOW_FILES = ("release.yml", "vvuq-ci.yml")
_BAD_CONCLUSIONS = frozenset({"failure", "cancelled", "timed_out", "action_required"})
_FS_SKIP_DIRS = frozenset(
    {".git", ".wot-ws", ".jj", "target", "__pycache__", ".venv", ".lake", ".vendor"}
)
_FS_SKIP_NAMES = frozenset({".DS_Store", "Thumbs.db"})
_FS_SKIP_DIR_EXTS = frozenset({".py", ".pyc", ".pyo", ".pyd", ".tmp", ".h5", ".hdf5", ".xdmf"})
_FS_SKIP_FILE_EXTS = frozenset({".pyc", ".pyo", ".pyd", ".tmp", ".h5", ".hdf5", ".xdmf"})


def _normalize_git_mode(mode_b: bytes) -> str:
    if mode_b == b"120000":
        return "120000"
    if mode_b == b"100755":
        return "100755"
    return "100644"


def canonical_vvuq_tree_digest_git(repo_dir: Path, commit_sha: str) -> str:
    """Return canonical SHA-256 hex digest over `<mode> <blob_sha256> <rel_path>\\n` from Git."""
    cmd = ["git", "ls-tree", "-r", "-z", commit_sha, "--", *VVUQ_PATHS]
    proc = subprocess.run(cmd, cwd=repo_dir, capture_output=True, check=False)
    if proc.returncode != 0:
        err = proc.stderr.decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"git ls-tree failed for {commit_sha}: {err}")

    entries: list[tuple[str, str, bytes]] = []
    for rec in proc.stdout.split(b"\0"):
        if not rec:
            continue
        header, rel_path_b = rec.split(b"\t", 1)
        mode_b, obj_type_b, oid_b = header.split(b" ")
        if obj_type_b != b"blob":
            continue
        entries.append((rel_path_b.decode("utf-8"), _normalize_git_mode(mode_b), oid_b))

    if not entries:
        raise RuntimeError(f"git ls-tree returned empty VVUQ tree for {commit_sha}")

    batch_input = b"\n".join(oid for _, _, oid in entries) + b"\n"
    cat = subprocess.run(
        ["git", "cat-file", "--batch"],
        cwd=repo_dir,
        input=batch_input,
        capture_output=True,
        check=False,
    )
    if cat.returncode != 0:
        err = cat.stderr.decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"git cat-file --batch failed for {commit_sha}: {err}")

    buf = memoryview(cat.stdout)
    pos = 0
    blob_hashes: dict[bytes, str] = {}
    for _, _, oid in entries:
        nl = cat.stdout.find(b"\n", pos)
        if nl < 0:
            raise RuntimeError(f"unexpected EOF in git cat-file output for {oid!r}")
        hdr = bytes(buf[pos:nl]).decode("utf-8", errors="replace")
        pos = nl + 1
        parts = hdr.split(" ")
        if len(parts) < 3 or parts[1] == "missing":
            raise RuntimeError(f"missing object in git cat-file output: {hdr}")
        size = int(parts[2])
        data = buf[pos : pos + size]
        pos += size
        if pos < len(buf) and cat.stdout[pos : pos + 1] == b"\n":
            pos += 1
        if oid not in blob_hashes:
            blob_hashes[oid] = hashlib.sha256(data).hexdigest()

    manifest_rows = {rel: (mode_str, blob_hashes[oid]) for rel, mode_str, oid in entries}
    manifest = "".join(
        f"{manifest_rows[rel][0]} {manifest_rows[rel][1]} {rel}\n"
        for rel in sorted(manifest_rows.keys(), key=lambda p: p.encode("utf-8"))
    ).encode("utf-8")
    return hashlib.sha256(manifest).hexdigest()


def _hash_fs_entry(path: Path) -> tuple[str, str]:
    if path.is_symlink():
        return "120000", hashlib.sha256(os.readlink(path).encode("utf-8")).hexdigest()
    st = path.stat()
    mode_str = "100755" if (os.name == "posix" and (st.st_mode & 0o111)) else "100644"
    return mode_str, hashlib.sha256(path.read_bytes()).hexdigest()


def canonical_vvuq_tree_digest_fs(repo_dir: Path) -> str:
    """Return canonical SHA-256 hex digest over `<mode> <blob_sha256> <rel_path>\\n` from a Wot/FS tree."""
    manifest_rows: dict[str, tuple[str, str]] = {}
    for rel_spec in VVUQ_PATHS:
        target = repo_dir / rel_spec
        if not target.exists() and not target.is_symlink():
            continue
        if target.is_symlink() or target.is_file():
            if target.name in _FS_SKIP_NAMES or target.suffix.lower() in _FS_SKIP_FILE_EXTS:
                continue
            rel = target.relative_to(repo_dir).as_posix()
            manifest_rows[rel] = _hash_fs_entry(target)
        elif target.is_dir():
            for root, dirs, files in os.walk(target, topdown=True, followlinks=False):
                dirs[:] = [d for d in sorted(dirs) if d not in _FS_SKIP_DIRS]
                root_path = Path(root)
                for fname in sorted(files):
                    fpath = root_path / fname
                    if fname in _FS_SKIP_NAMES or fpath.suffix.lower() in _FS_SKIP_DIR_EXTS:
                        continue
                    rel = fpath.relative_to(repo_dir).as_posix()
                    manifest_rows[rel] = _hash_fs_entry(fpath)

    if not manifest_rows:
        raise RuntimeError(f"filesystem walk returned empty VVUQ tree under {repo_dir}")

    manifest = "".join(
        f"{manifest_rows[rel][0]} {manifest_rows[rel][1]} {rel}\n"
        for rel in sorted(manifest_rows.keys(), key=lambda p: p.encode("utf-8"))
    ).encode("utf-8")
    return hashlib.sha256(manifest).hexdigest()


def vvuq_tree_digest(repo_dir: Path, commit_sha: str, vcs: str = "auto") -> str:
    """Return canonical SHA-256 VVUQ tree digest across Git and zero-.git Wot workspaces."""
    if vcs == "wot":
        return canonical_vvuq_tree_digest_fs(repo_dir)
    if vcs == "git":
        return canonical_vvuq_tree_digest_git(repo_dir, commit_sha)
    if vcs != "auto":
        raise ValueError(f"unsupported vcs mode: {vcs!r}")
    if ((repo_dir / ".wot-ws").is_dir() and not (repo_dir / ".git").exists()) or commit_sha in {
        "WOT",
        "WORKING_TREE",
    }:
        return canonical_vvuq_tree_digest_fs(repo_dir)
    return canonical_vvuq_tree_digest_git(repo_dir, commit_sha)


def is_ancestor(repo_dir: Path, candidate_sha: str, head_sha: str) -> bool:
    """Return True iff `candidate_sha` exists locally and is an ancestor of `head_sha`."""
    exists = subprocess.run(
        ["git", "cat-file", "-e", f"{candidate_sha}^{{commit}}"],
        cwd=repo_dir,
        capture_output=True,
        check=False,
    )
    if exists.returncode != 0:
        return False
    anc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", candidate_sha, head_sha],
        cwd=repo_dir,
        capture_output=True,
        check=False,
    )
    return anc.returncode == 0


def matches_job_suffix(job_name: str, suffix: str) -> bool:
    """Return True if `job_name` equals `suffix` or ends with `' / ' + suffix`."""
    return job_name == suffix or job_name.endswith(" / " + suffix)


def jobs_satisfy_vvuq_gate(jobs: list[dict]) -> tuple[bool, list[str], str]:
    """Verify all required Tier 1-3 jobs completed with success and no Tier job failed."""
    for job in jobs:
        name = str(job.get("name", ""))
        if "Tier 1:" in name or "Tier 2:" in name or "Tier 3:" in name:
            conclusion = job.get("conclusion")
            if conclusion in _BAD_CONCLUSIONS:
                return (
                    False,
                    [],
                    f"job {name!r} had conclusion={conclusion!r}",
                )

    matched: list[str] = []
    missing: list[str] = []
    for suffix in REQUIRED_VVUQ_JOB_SUFFIXES:
        found = next(
            (
                job
                for job in jobs
                if matches_job_suffix(str(job.get("name", "")), suffix)
                and job.get("status") == "completed"
                and job.get("conclusion") == "success"
            ),
            None,
        )
        if found is None:
            missing.append(suffix)
        else:
            matched.append(str(found.get("name", suffix)))

    if missing:
        return False, matched, f"missing/unsuccessful required jobs: {', '.join(missing)}"
    return True, matched, f"matched all {len(matched)} required Tier 1-3 jobs"


def github_api_json(url: str, token: str) -> dict:
    """Fetch a GitHub REST API JSON endpoint using stdlib urllib."""
    req = urllib.request.Request(
        url,
        headers={
            "Authorization": f"Bearer {token}",
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2022-11-28",
            "User-Agent": "nyx-vvuq-release-gate",
        },
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))


def fetch_run_jobs(
    repo: str,
    run_id: int | str,
    token: str,
    api_get=github_api_json,
) -> list[dict]:
    """Fetch up to 5 pages (500 jobs) for a workflow run."""
    jobs: list[dict] = []
    for page in range(1, 6):
        url = (
            f"https://api.github.com/repos/{repo}/actions/runs/{run_id}/jobs"
            f"?per_page=100&page={page}"
        )
        data = api_get(url, token)
        batch = data.get("jobs", []) or []
        jobs.extend(batch)
        total_count = int(data.get("total_count") or 0)
        if len(batch) < 100 or (total_count and len(jobs) >= total_count):
            break
    return jobs


def evaluate_gate(
    repo_dir: Path,
    repo: str,
    head_sha: str,
    token: str = "",
    current_run_id: str = "",
    force_vvuq: bool = False,
    api_get=github_api_json,
) -> dict:
    """Decide whether the full VVUQ 3-Tier Release Gate must run."""
    tree_digest = vvuq_tree_digest(repo_dir, head_sha)
    base = {
        "run_vvuq": True,
        "verified_run_url": "",
        "verified_run_id": "",
        "verified_sha": "",
        "tree_digest": tree_digest,
        "matched_jobs": [],
        "reason": "",
    }
    if force_vvuq:
        base["reason"] = "FORCE_VVUQ requested"
        return base
    if not repo or not token:
        base["reason"] = "missing GITHUB_REPOSITORY or GH_TOKEN; failing closed"
        return base

    checked_runs = 0
    try:
        for wf in WORKFLOW_FILES:
            url = f"https://api.github.com/repos/{repo}/actions/workflows/{wf}/runs?per_page=30"
            data = api_get(url, token)
            for run in data.get("workflow_runs", []) or []:
                run_id = run.get("id")
                if current_run_id and str(run_id) == str(current_run_id):
                    continue
                if run.get("status") != "completed":
                    continue
                if run.get("event") not in TRUSTED_EVENTS:
                    continue
                head_repo = run.get("head_repository") or {}
                full_name = head_repo.get("full_name")
                if full_name and full_name != repo:
                    continue
                cand_sha = str(run.get("head_sha") or "")
                if not cand_sha:
                    continue
                if not is_ancestor(repo_dir, cand_sha, head_sha):
                    continue
                try:
                    cand_digest = vvuq_tree_digest(repo_dir, cand_sha)
                except RuntimeError:
                    continue
                if cand_digest != tree_digest:
                    continue
                checked_runs += 1
                jobs = fetch_run_jobs(repo, run_id, token, api_get=api_get)
                ok, matched, _why = jobs_satisfy_vvuq_gate(jobs)
                if ok:
                    return {
                        "run_vvuq": False,
                        "verified_run_url": str(run.get("html_url") or ""),
                        "verified_run_id": str(run_id or ""),
                        "verified_sha": cand_sha,
                        "tree_digest": tree_digest,
                        "matched_jobs": matched,
                        "reason": (
                            f"reusing {wf} run {run_id} ({run.get('event')}) on ancestor {cand_sha[:12]} "
                            f"with identical VVUQ tree digest {tree_digest[:12]}"
                        ),
                    }
    except Exception as exc:  # noqa: BLE001 - fail closed on any API/network/parse error
        print(f"warning: VVUQ release gate API query failed ({exc}); failing closed", file=sys.stderr)
        base["reason"] = f"GitHub API query failed ({exc}); failing closed"
        return base

    base["reason"] = (
        f"no trusted completed run matched VVUQ tree digest {tree_digest[:12]} "
        f"(inspected {checked_runs} digest-matching candidate runs); running full VVUQ gate"
    )
    return base


def _write_github_outputs(result: dict) -> None:
    out_path = os.environ.get("GITHUB_OUTPUT")
    if out_path:
        with open(out_path, "a", encoding="utf-8", newline="\n") as fh:
            fh.write(f"run_vvuq={'true' if result['run_vvuq'] else 'false'}\n")
            fh.write(f"verified_run_url={result['verified_run_url']}\n")
            fh.write(f"verified_sha={result['verified_sha']}\n")
            fh.write(f"tree_digest={result['tree_digest']}\n")

    summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary_path:
        status = "RERUN FULL VVUQ GATE" if result["run_vvuq"] else "REUSE VERIFIED VVUQ GATE"
        lines = [
            f"### VVUQ Release Gate: `{status}`",
            "",
            f"- **VVUQ tree digest (`sha256`):** `{result['tree_digest']}`",
            f"- **Decision (`run_vvuq`):** `{'true' if result['run_vvuq'] else 'false'}`",
            f"- **Reason:** {result['reason']}",
        ]
        if result["verified_run_url"]:
            lines.append(f"- **Verified run:** {result['verified_run_url']}")
        if result["verified_sha"]:
            lines.append(f"- **Verified commit:** `{result['verified_sha']}`")
        if result["matched_jobs"]:
            lines.append(f"- **Matched required Tier 1-3 jobs ({len(result['matched_jobs'])}):**")
            for name in result["matched_jobs"]:
                lines.append(f"  - `{name}`")
        lines.append("")
        with open(summary_path, "a", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(lines))


def _resolve_head_sha(repo_dir: Path, vcs: str) -> str:
    if vcs == "wot" or (
        vcs == "auto" and (repo_dir / ".wot-ws").is_dir() and not (repo_dir / ".git").exists()
    ):
        for var in ("NYX_BUILD_WOT_REV", "WOT_REV"):
            val = os.environ.get(var, "").replace("\0", "").strip()
            if val:
                return val
        shim_state = repo_dir / ".wot-ws" / "shim-state.json"
        if shim_state.is_file():
            try:
                data = json.loads(shim_state.read_text(encoding="utf-8"))
                rev40 = str(data.get("rev_id_40") or "").replace("\0", "").strip()
                short_rev = str(data.get("short_rev") or "").replace("\0", "").strip()
                if rev40:
                    return rev40
                if short_rev:
                    return short_rev
            except Exception:
                pass
        return "WOT"
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo_dir, text=True).strip()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Auditable VVUQ Tier 1-3 release reuse gate.")
    parser.add_argument(
        "--vcs",
        choices=("auto", "git", "wot"),
        default="auto",
        help="Tree digest backend (default: auto-detect .wot-ws vs .git).",
    )
    parser.add_argument(
        "--print-digest",
        action="store_true",
        help="Print only the canonical 64-char SHA-256 VVUQ tree digest and exit.",
    )
    parser.add_argument(
        "--rev",
        default="",
        help="Optional Git commit / revision to hash (defaults to HEAD / WOT).",
    )
    args = parser.parse_args(argv)

    repo_dir = Path.cwd()
    head_sha = (args.rev or os.environ.get("HEAD_SHA", "")).strip()
    if not head_sha:
        head_sha = _resolve_head_sha(repo_dir, args.vcs)

    if args.print_digest:
        print(vvuq_tree_digest(repo_dir, head_sha, vcs=args.vcs))
        return 0

    token = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN") or ""
    repo = os.environ.get("GITHUB_REPOSITORY", "")
    current_run_id = os.environ.get("GITHUB_RUN_ID", "").strip()
    force_vvuq = os.environ.get("FORCE_VVUQ", "").strip().lower() in {"1", "true", "yes"}

    result = evaluate_gate(
        repo_dir=repo_dir,
        repo=repo,
        head_sha=head_sha,
        token=token,
        current_run_id=current_run_id,
        force_vvuq=force_vvuq,
    )
    _write_github_outputs(result)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
