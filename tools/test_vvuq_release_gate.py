#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
"""Unit tests for tools/vvuq_release_gate.py."""

from __future__ import annotations

import pathlib
import sys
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

    def test_reruns_when_tier3_job_missing_or_tier2_failed(self) -> None:
        missing_macos = _all_required_jobs()[:-1]
        ok_missing, _, _ = gate.jobs_satisfy_vvuq_gate(missing_macos)
        self.assertFalse(ok_missing)

        failed_tier2 = _all_required_jobs()
        failed_tier2[2]["conclusion"] = "failure"
        ok_failed, _, _ = gate.jobs_satisfy_vvuq_gate(failed_tier2)
        self.assertFalse(ok_failed)

        def fake_api(url: str, _token: str) -> dict:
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
                        },
                        {
                            "id": 301,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/301",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "pull_request",
                            "head_sha": "anc_ok",
                            "head_repository": {"full_name": "p-j-r/nyx"},
                        },
                        {
                            "id": 302,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/302",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "push",
                            "head_sha": "anc_ok",
                            "head_repository": {"full_name": "evil/fork"},
                        },
                        {
                            "id": 303,
                            "html_url": "https://github.com/p-j-r/nyx/actions/runs/303",
                            "status": "completed",
                            "conclusion": "success",
                            "event": "push",
                            "head_sha": "not_anc",
                            "head_repository": {"full_name": "p-j-r/nyx"},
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
        digest = gate.vvuq_tree_digest(REPO_ROOT, "HEAD")
        self.assertEqual(len(digest), 64)
        self.assertTrue(all(c in "0123456789abcdef" for c in digest))


if __name__ == "__main__":
    unittest.main()
