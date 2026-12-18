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


def vvuq_tree_digest(repo_dir: Path, commit_sha: str) -> str:
    """Return SHA-256 hex digest of `git ls-tree -r <commit_sha> -- <VVUQ_PATHS>`."""
    cmd = ["git", "ls-tree", "-r", commit_sha, "--", *VVUQ_PATHS]
    proc = subprocess.run(cmd, cwd=repo_dir, capture_output=True, check=False)
    if proc.returncode != 0:
        err = proc.stderr.decode("utf-8", errors="replace").strip()
        raise RuntimeError(f"git ls-tree failed for {commit_sha}: {err}")
    if not proc.stdout.strip():
        raise RuntimeError(f"git ls-tree returned empty VVUQ tree for {commit_sha}")
    return hashlib.sha256(proc.stdout).hexdigest()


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


def main() -> int:
    repo_dir = Path.cwd()
    token = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN") or ""
    repo = os.environ.get("GITHUB_REPOSITORY", "")
    head_sha = os.environ.get("HEAD_SHA", "").strip()
    if not head_sha:
        head_sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo_dir, text=True).strip()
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
