#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
"""Unit tests for tools/vvuq_release_gate.py."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
import io
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib
import unittest
from unittest import mock

TOOLS_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import vvuq_release_gate as gate  # noqa: E402


def _all_required_jobs(prefix: str = "") -> list[dict]:
    return [
        {
            "name": f"{prefix}{suffix}",
            "status": "completed",
            "conclusion": "success",
        }
        for suffix in gate.REQUIRED_VVUQ_JOB_SUFFIXES
    ]


def _fresh_ts() -> str:
    return (datetime.now(timezone.utc) - timedelta(hours=1)).strftime("%Y-%m-%dT%H:%M:%SZ")


class TestVvuqReleaseGate(unittest.TestCase):
    def test_reuses_release_run_where_only_publish_failed(self) -> None:
        jobs = _all_required_jobs(prefix="VVUQ 3-Tier Release Gate / ") + [
            {"name": "VVUQ 3-Tier Release Gate / Tier 3: Linux Nightly Scoped Miri (tier1)", "status": "completed", "conclusion": "skipped"},
            {"name": "Checksums & GitHub Release", "status": "completed", "conclusion": "failure"},
        ]

        def fake_api(url: str, _token: str) -> dict:
            if "workflows/release.yml/runs" in url:
                return {
                    "workflow_runs": [
                        {
                            "id": 50232551660,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/50232551660",
                            "status": "completed",
                            "conclusion": "failure",
                            "event": "push",
                            "head_sha": "97825d57a5cac9f41d70145c56bec593702194ac",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                            "updated_at": _fresh_ts(),
                        }
                    ]
                }
            if "/runs/50232551660/jobs" in url:
                return {"total_count": len(jobs), "jobs": jobs}
            return {"workflow_runs": []}

        with mock.patch.object(gate, "is_ancestor", return_value=True), mock.patch.object(
            gate, "vvuq_tree_digest", return_value="a" * 64
        ):
            res = gate.evaluate_gate(
                repo_dir=REPO_ROOT,
                repo="p-j-r/nyx",
                head_sha="e1cb05d8d72fe4d5c958fd8359ea7638e744a088",
                token="tok",
                current_run_id="999999",
                api_get=fake_api,
            )

        self.assertFalse(res["run_vvuq"])
        self.assertEqual(
            res["verified_run_url"],
            "https://github.com/p-j-r/nyx/actions/runs/50232551660",
        )
        self.assertEqual(len(res["matched_jobs"]), 11)

    def test_reuses_nightly_vvuq_ci_schedule_run(self) -> None:
        jobs = _all_required_jobs(prefix="")

        def fake_api(url: str, _token: str) -> dict:
            if "workflows/vvuq-ci.yml/runs" in url:
                return {
                    "workflow_runs": [
                        {
                            "id": 4242,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/4242",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "schedule",
                            "head_sha": "abc123",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                            "updated_at": _fresh_ts(),
                        }
                    ]
                }
            if "/runs/4242/jobs" in url:
                return {"total_count": len(jobs), "jobs": jobs}
            return {"workflow_runs": []}

        with mock.patch.object(gate, "is_ancestor", return_value=True), mock.patch.object(
            gate, "vvuq_tree_digest", return_value="b" * 64
        ):
            res = gate.evaluate_gate(
                repo_dir=REPO_ROOT,
                repo="p-j-r/nyx",
                head_sha="headsha",
                token="tok",
                api_get=fake_api,
            )

        self.assertFalse(res["run_vvuq"])
        self.assertEqual(res["verified_run_id"], "4242")

    def test_reruns_when_vvuq_tree_digest_differs(self) -> None:
        jobs = _all_required_jobs()

        def fake_api(url: str, _token: str) -> dict:
            if "workflows/release.yml/runs" in url:
                return {
                    "workflow_runs": [
                        {
                            "id": 100,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/100",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "push",
                            "head_sha": "oldsha",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                            "updated_at": _fresh_ts(),
                        }
                    ]
                }
            if "/runs/100/jobs" in url:
                return {"total_count": len(jobs), "jobs": jobs}
            return {"workflow_runs": []}

        def fake_digest(_repo: pathlib.Path, sha: str) -> str:
            return "1" * 64 if sha == "newsha" else "2" * 64

        with mock.patch.object(gate, "is_ancestor", return_value=True), mock.patch.object(
            gate, "vvuq_tree_digest", side_effect=fake_digest
        ):
            res = gate.evaluate_gate(
                repo_dir=REPO_ROOT,
                repo="p-j-r/nyx",
                head_sha="newsha",
                token="tok",
                api_get=fake_api,
            )

        self.assertTrue(res["run_vvuq"])

    def test_reruns_when_tier3_job_missing_or_tier2_or_supply_chain_failed(self) -> None:
        missing_macos = _all_required_jobs()[:-1]
        ok_missing, _, _ = gate.jobs_satisfy_vvuq_gate(missing_macos)
        self.assertFalse(ok_missing)

        failed_tier2 = _all_required_jobs()
        failed_tier2[2]["conclusion"] = "failure"
        ok_failed, _, _ = gate.jobs_satisfy_vvuq_gate(failed_tier2)
        self.assertFalse(ok_failed)

        failed_sc = _all_required_jobs() + [
            {"name": "Supply Chain Audit & Dependency Bans", "status": "completed", "conclusion": "failure"}
        ]
        ok_sc, _, _ = gate.jobs_satisfy_vvuq_gate(failed_sc)
        self.assertFalse(ok_sc)

        def fake_api(url: str, _tok: str) -> dict:
            if "workflows/vvuq-ci.yml/runs" in url:
                return {
                    "workflow_runs": [
                        {
                            "id": 200,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/200",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "schedule",
                            "head_sha": "cand",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                            "updated_at": _fresh_ts(),
                        }
                    ]
                }
            if "/runs/200/jobs" in url:
                return {"total_count": len(missing_macos), "jobs": missing_macos}
            return {"workflow_runs": []}

        with mock.patch.object(gate, "is_ancestor", return_value=True), mock.patch.object(
            gate, "vvuq_tree_digest", return_value="c" * 64
        ):
            res = gate.evaluate_gate(
                repo_dir=REPO_ROOT,
                repo="p-j-r/nyx",
                head_sha="headsha",
                token="tok",
                api_get=fake_api,
            )

        self.assertTrue(res["run_vvuq"])

    def test_rejects_pull_request_foreign_repo_self_run_and_non_ancestor(self) -> None:
        jobs = _all_required_jobs()

        def fake_api(url: str, _token: str) -> dict:
            if "workflows/release.yml/runs" in url:
                return {
                    "workflow_runs": [
                        {
                            "id": 300,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/300",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "push",
                            "head_sha": "anc_ok",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                            "updated_at": _fresh_ts(),
                        },
                        {
                            "id": 301,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/301",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "pull_request",
                            "head_sha": "anc_ok",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                            "updated_at": _fresh_ts(),
                        },
                        {
                            "id": 302,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/302",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "push",
                            "head_sha": "anc_ok",
                            "head_repository": {"full_name": "evil/fork"},
                            "updated_at": _fresh_ts(),
                        },
                        {
                            "id": 303,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/303",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "push",
                            "head_sha": "not_anc",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                            "updated_at": _fresh_ts(),
                        },
                    ]
                }
            if "/jobs" in url:
                return {"total_count": len(jobs), "jobs": jobs}
            return {"workflow_runs": []}

        with mock.patch.object(
            gate,
            "is_ancestor",
            side_effect=lambda _d, cand, _h: cand == "anc_ok",
        ), mock.patch.object(gate, "vvuq_tree_digest", return_value="d" * 64):
            res = gate.evaluate_gate(
                repo_dir=REPO_ROOT,
                repo="p-j-r/nyx",
                head_sha="headsha",
                token="tok",
                current_run_id="300",
                api_get=fake_api,
            )

        self.assertTrue(res["run_vvuq"])

    def test_force_vvuq_overrides_cached_match(self) -> None:
        with mock.patch.object(gate, "vvuq_tree_digest", return_value="e" * 64):
            res = gate.evaluate_gate(
                repo_dir=REPO_ROOT,
                repo="p-j-r/nyx",
                head_sha="headsha",
                token="tok",
                force_vvuq=True,
                api_get=lambda *_a: self.fail("API should not be called when force_vvuq=True"),
            )
        self.assertTrue(res["run_vvuq"])
        self.assertIn("FORCE_VVUQ", res["reason"])

    def test_api_error_fails_closed(self) -> None:
        def boom(_url: str, _token: str) -> dict:
            raise OSError("network unreachable")

        with mock.patch.object(gate, "vvuq_tree_digest", return_value="f" * 64):
            res = gate.evaluate_gate(
                repo_dir=REPO_ROOT,
                repo="p-j-r/nyx",
                head_sha="headsha",
                token="tok",
                api_get=boom,
            )
        self.assertTrue(res["run_vvuq"])
        self.assertIn("failing closed", res["reason"])

    def test_real_repo_head_tree_digest(self) -> None:
        if not (REPO_ROOT / ".git").exists() or not shutil.which("git"):
            self.skipTest("git checkout unavailable")
        digest = gate.vvuq_tree_digest(REPO_ROOT, "HEAD")
        self.assertEqual(len(digest), 64)
        self.assertTrue(all(c in "0123456789abcdef" for c in digest))

    def test_wot_fs_digest_skips_ignored_files_and_prints_digest(self) -> None:
        with tempfile.TemporaryDirectory(prefix="nyx-gate-wot-") as tmp:
            wot_repo = pathlib.Path(tmp) / "wot_repo"
            (wot_repo / "crates" / "demo").mkdir(parents=True)
            (wot_repo / "tools").mkdir()
            (wot_repo / "python" / "src" / "nyx").mkdir(parents=True)
            (wot_repo / "Cargo.toml").write_text("[workspace]\n", encoding="utf-8", newline="\n")
            (wot_repo / "crates" / "demo" / "lib.rs").write_text("pub fn x() {}\n", encoding="utf-8", newline="\n")
            (wot_repo / "tools" / "vvuq_telemetry.py").write_text("print('ok')\n", encoding="utf-8", newline="\n")
            (wot_repo / "python" / "src" / "nyx" / "_client.py").write_text("VER = 1\n", encoding="utf-8", newline="\n")
            (wot_repo / ".wot-ws").mkdir()
            (wot_repo / ".wot-ws" / "workspace.toml").write_text("mode = \"local_full\"\n", encoding="utf-8", newline="\n")
            d1 = gate.vvuq_tree_digest(wot_repo, "WOT", vcs="auto")
            self.assertEqual(len(d1), 64)

            # Scratch/ignored files inside or beside VVUQ_PATHS must not alter the canonical digest.
            (wot_repo / "target").mkdir()
            (wot_repo / "target" / "ignored.rs").write_text("bad\n", encoding="utf-8", newline="\n")
            (wot_repo / "crates" / "demo" / "target").mkdir()
            (wot_repo / "crates" / "demo" / "target" / "scratch.rs").write_text("bad\n", encoding="utf-8", newline="\n")
            (wot_repo / "crates" / "demo" / "scratch.h5").write_bytes(b"H5")
            (wot_repo / "crates" / "demo" / "scratch.py").write_text("x=1\n", encoding="utf-8", newline="\n")
            (wot_repo / "python" / "build").mkdir()
            (wot_repo / "python" / "build" / "temp.py").write_text("bad\n", encoding="utf-8", newline="\n")
            (wot_repo / "python" / "src" / "nyx_photonics.egg-info").mkdir()
            (wot_repo / "python" / "src" / "nyx_photonics.egg-info" / "PKG-INFO").write_text("x\n", encoding="utf-8", newline="\n")
            d2 = gate.canonical_vvuq_tree_digest_fs(wot_repo)
            self.assertEqual(d1, d2)

            # Edits to tracked Python source files inside `python/` must change the digest.
            (wot_repo / "python" / "src" / "nyx" / "_client.py").write_text("VER = 2\n", encoding="utf-8", newline="\n")
            d3 = gate.canonical_vvuq_tree_digest_fs(wot_repo)
            self.assertNotEqual(d1, d3)

            old_cwd = os.getcwd()
            buf = io.StringIO()
            try:
                os.chdir(wot_repo)
                with mock.patch("sys.stdout", buf):
                    rc = gate.main(["--vcs", "wot", "--print-digest"])
            finally:
                os.chdir(old_cwd)
            self.assertEqual(rc, 0)
            self.assertEqual(buf.getvalue().strip(), d3)

    def test_canonical_digest_matches_between_git_bare_mirror_and_wot_fs(self) -> None:
        git_exe = shutil.which("git")
        if not git_exe:
            self.skipTest("git executable unavailable")
        with tempfile.TemporaryDirectory(prefix="nyx-gate-parity-") as tmp:
            root = pathlib.Path(tmp)
            git_repo = root / "git_repo"
            bare_repo = root / "bare.git"
            wot_repo = root / "wot_repo"
            git_repo.mkdir()
            (git_repo / "crates" / "demo").mkdir(parents=True)
            (git_repo / "python" / "src" / "nyx").mkdir(parents=True)
            (git_repo / "tools").mkdir()
            (git_repo / "Cargo.toml").write_text("[workspace]\n", encoding="utf-8", newline="\n")
            (git_repo / "Cargo.lock").write_text("version = 4\n", encoding="utf-8", newline="\n")
            (git_repo / "crates" / "demo" / "lib.rs").write_text("pub fn x() {}\n", encoding="utf-8", newline="\n")
            (git_repo / "python" / "src" / "nyx" / "__init__.py").write_text("__version__ = '0.8.1'\n", encoding="utf-8", newline="\n")
            (git_repo / "tools" / "vvuq_telemetry.py").write_text("print('ok')\n", encoding="utf-8", newline="\n")

            subprocess.run([git_exe, "init", "-b", "main"], cwd=git_repo, check=True, capture_output=True)
            subprocess.run([git_exe, "config", "core.autocrlf", "false"], cwd=git_repo, check=True)
            subprocess.run([git_exe, "config", "user.email", "ci@example.com"], cwd=git_repo, check=True)
            subprocess.run([git_exe, "config", "user.name", "CI"], cwd=git_repo, check=True)
            subprocess.run([git_exe, "add", "."], cwd=git_repo, check=True)
            subprocess.run([git_exe, "commit", "-m", "init"], cwd=git_repo, check=True, capture_output=True)
            head_oid = subprocess.check_output([git_exe, "rev-parse", "HEAD"], cwd=git_repo, text=True).strip()

            subprocess.run([git_exe, "clone", "--bare", "--quiet", str(git_repo), str(bare_repo)], check=True)

            shutil.copytree(git_repo, wot_repo, ignore=shutil.ignore_patterns(".git"))
            (wot_repo / ".wot-ws").mkdir()
            (wot_repo / ".wot-ws" / "workspace.toml").write_text("mode = \"local_full\"\n", encoding="utf-8", newline="\n")
            (wot_repo / "target").mkdir()
            (wot_repo / "target" / "ignored.rs").write_text("bad\n", encoding="utf-8", newline="\n")
            (wot_repo / "crates" / "demo" / "scratch.h5").write_bytes(b"H5")
            (wot_repo / "crates" / "demo" / "scratch.py").write_text("x=1\n", encoding="utf-8", newline="\n")
            (wot_repo / "python" / "dist").mkdir()
            (wot_repo / "python" / "dist" / "scratch.whl").write_text("zip\n", encoding="utf-8", newline="\n")

            d_git = gate.canonical_vvuq_tree_digest_git(git_repo, "HEAD")
            d_bare = gate.canonical_vvuq_tree_digest_git(wot_repo, head_oid, git_dir=bare_repo)
            d_wot = gate.canonical_vvuq_tree_digest_fs(wot_repo)
            self.assertEqual(d_git, d_wot)
            self.assertEqual(d_bare, d_wot)

    def test_wot_base_rev_precedence_and_non_git_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory(prefix="nyx-gate-baserev-") as tmp:
            wot_repo = pathlib.Path(tmp)
            (wot_repo / ".wot-ws").mkdir()
            (wot_repo / "Cargo.toml").write_text("[workspace]\n", encoding="utf-8", newline="\n")
            (wot_repo / ".wot-ws" / "shim-state.json").write_text('{"short_rev": "oldshim"}\n', encoding="utf-8")
            (wot_repo / ".wot-ws" / "base-rev").write_text('{"short_base_rev": "base1234abcd"}\n', encoding="utf-8")
            old_env = {k: os.environ.pop(k, None) for k in ("NYX_BUILD_WOT_REV", "WOT_REV")}
            try:
                self.assertEqual(gate._resolve_head_sha(wot_repo, "auto"), "base1234abcd")
            finally:
                for k, v in old_env.items():
                    if v is not None:
                        os.environ[k] = v
            res = gate.evaluate_gate(wot_repo, "p-j-r/nyx", "blake3:" + "0" * 64, token="tok")
            self.assertTrue(res["run_vvuq"])
            self.assertIn("non-Git revision", res["reason"])

    def test_pagination_over_100_runs_and_max_age_staleness(self) -> None:
        git_exe = shutil.which("git")
        if not git_exe:
            self.skipTest("git executable unavailable")
        with tempfile.TemporaryDirectory(prefix="nyx-gate-age-") as tmp:
            repo = pathlib.Path(tmp)
            (repo / "Cargo.toml").write_text("[workspace]\n", encoding="utf-8")
            subprocess.run([git_exe, "init", "-b", "main"], cwd=repo, check=True, capture_output=True)
            subprocess.run([git_exe, "config", "user.email", "ci@example.com"], cwd=repo, check=True)
            subprocess.run([git_exe, "config", "user.name", "CI"], cwd=repo, check=True)
            subprocess.run([git_exe, "add", "."], cwd=repo, check=True)
            subprocess.run([git_exe, "commit", "-m", "init"], cwd=repo, check=True, capture_output=True)
            sha = subprocess.check_output([git_exe, "rev-parse", "HEAD"], cwd=repo, text=True).strip()

            jobs = _all_required_jobs()
            now = datetime(2026, 12, 31, 12, 0, 0, tzinfo=timezone.utc)
            stale_ts = (now - timedelta(days=45)).strftime("%Y-%m-%dT%H:%M:%SZ")
            fresh_ts = (now - timedelta(hours=2)).strftime("%Y-%m-%dT%H:%M:%SZ")

            # Stale (45d) must fail closed; max_age_days=0 disables freshness limit.
            def fake_stale(url: str, _tok: str) -> dict:
                if "workflows/vvuq-ci.yml/runs" in url:
                    return {
                        "workflow_runs": [
                            {
                                "id": 11,
                                "html_url": "https://example.invalid/11",
                                "status": "completed",
                                "conclusion": "success",
                                "event": "push",
                                "head_sha": sha,
                                "head_repository": {"full_name": "p-j-r/nyx"},
                                "updated_at": stale_ts,
                            }
                        ]
                    }
                if "/runs/11/jobs" in url:
                    return {"total_count": len(jobs), "jobs": jobs}
                return {"workflow_runs": []}

            r_stale = gate.evaluate_gate(repo, "p-j-r/nyx", sha, token="t", api_get=fake_stale, max_age_days=14, now_utc=now)
            self.assertTrue(r_stale["run_vvuq"])
            r_unbounded = gate.evaluate_gate(repo, "p-j-r/nyx", sha, token="t", api_get=fake_stale, max_age_days=0, now_utc=now)
            self.assertFalse(r_unbounded["run_vvuq"])

            # Match sitting on page 2 (index 105 with per_page=100) must be found.
            all_runs = [
                {
                    "id": 1000 + i,
                    "status": "completed",
                    "conclusion": "failure",
                    "event": "pull_request",
                    "head_sha": sha,
                    "head_repository": {"full_name": "p-j-r/nyx"},
                    "updated_at": fresh_ts,
                }
                for i in range(105)
            ] + [
                {
                    "id": 2005,
                    "html_url": "https://example.invalid/2005",
                    "status": "completed",
                    "conclusion": "success",
                    "event": "schedule",
                    "head_sha": sha,
                    "head_repository": {"full_name": "p-j-r/nyx"},
                    "updated_at": fresh_ts,
                }
            ]

            def fake_paged(url: str, _tok: str) -> dict:
                if "workflows/vvuq-ci.yml/runs" in url:
                    per_page = 100
                    page = 1
                    for part in url.split("?", 1)[1].split("&"):
                        if part.startswith("per_page="):
                            per_page = int(part.split("=", 1)[1])
                        elif part.startswith("page="):
                            page = int(part.split("=", 1)[1])
                    start = (page - 1) * per_page
                    return {"total_count": len(all_runs), "workflow_runs": all_runs[start : start + per_page]}
                if "/runs/2005/jobs" in url:
                    return {"total_count": len(jobs), "jobs": jobs}
                return {"workflow_runs": []}

            r_paged = gate.evaluate_gate(repo, "p-j-r/nyx", sha, token="t", api_get=fake_paged, max_age_days=14, now_utc=now)
            self.assertFalse(r_paged["run_vvuq"])
            self.assertEqual(r_paged["verified_run_id"], "2005")

    def test_vvuq_paths_and_advisory_ignore_parity(self) -> None:
        wf_path = REPO_ROOT / ".github/workflows/vvuq-ci.yml"
        wf_text = wf_path.read_text(encoding="utf-8")
        for p in gate.VVUQ_PATHS:
            if p in {".github/workflows/vvuq-ci.yml", ".github/workflows/release.yml"}:
                self.assertIn(p, wf_text, f"{p} missing from vvuq-ci.yml paths-filter")
            else:
                prefix = p if "." in pathlib.Path(p).name else f"{p}/**"
                self.assertTrue(
                    (f"'{p}'" in wf_text)
                    or (f"'{p}/**'" in wf_text)
                    or (p.startswith("tools/vvuq_ci.") and "'tools/vvuq_ci.*'" in wf_text)
                    or (prefix in wf_text),
                    f"VVUQ_PATHS entry {p!r} missing from vvuq-ci.yml paths-filter",
                )

        deny_cfg = tomllib.loads((REPO_ROOT / "deny.toml").read_text(encoding="utf-8"))
        audit_cfg = tomllib.loads((REPO_ROOT / ".cargo/audit.toml").read_text(encoding="utf-8"))
        deny_ignores = [
            item["id"] if isinstance(item, dict) else str(item)
            for item in deny_cfg.get("advisories", {}).get("ignore", [])
        ]
        audit_ignores = [str(item) for item in audit_cfg.get("advisories", {}).get("ignore", [])]
        self.assertEqual(sorted(deny_ignores), sorted(audit_ignores))
        self.assertTrue(re.search(r"event_name\s*==\s*'schedule'", wf_text))


if __name__ == "__main__":
    unittest.main()
