#!/usr/bin/env python3
"""
Automated verification runner for nyx tutorials, showcase figures, and benchmarks.

Used by `.github/workflows/release-benchmarks-tutorials.yml` (on `v*` tags such
as `v0.3` and published GitHub Releases) and locally via
`tools/verify_tutorials_and_benchmarks.sh`.

Uses Python 3 standard library only (zero external runtime dependencies).
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any


GUI_CODE_RE = re.compile(
    r"\{%\s*<gui_code\s+([^>]*)>\s*%\}(.*?)\{%\s*</gui_code>\s*%\}",
    re.DOTALL,
)
ID_ATTR_RE = re.compile(r'id\s*=\s*"([^"]+)"')
KIND_ATTR_RE = re.compile(r'^kind\s*=\s*"([^"]+)"', re.MULTILINE)

VALIDATION_TESTS = [
    "validation_photonics",
    "validation_cqed_cross_code",
    "validation_cqed_experiment",
    "validation_cqed_tls_scqubits",
    "validation_mems_piezo",
    "validation_thermal_nafems",
]


def resolve_repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def resolve_nyx_bin(repo_root: Path, explicit: str | None) -> Path:
    if explicit:
        p = Path(explicit).expanduser().resolve()
        if p.is_file():
            return p
        raise FileNotFoundError(f"--nyx-bin not found: {p}")

    target_dir = Path(os.environ.get("CARGO_TARGET_DIR", str(repo_root / "target")))
    ext = ".exe" if os.name == "nt" else ""
    candidates = [
        target_dir / "release" / f"nyx{ext}",
        repo_root / "target" / "release" / f"nyx{ext}",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand.resolve()

    which_hit = shutil.which("nyx")
    if which_hit:
        return Path(which_hit).resolve()

    raise FileNotFoundError(
        "nyx executable not found; build with "
        "'cargo build --release -p nyx -p nyx-engine --bin nyx-worker -p nyx-script' "
        "or pass --nyx-bin <path>."
    )


def run_cmd(
    cmd: list[str],
    cwd: Path,
    env: dict[str, str],
    timeout_s: int = 1800,
) -> dict[str, Any]:
    t0 = time.monotonic()
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout_s,
    )
    elapsed = round(time.monotonic() - t0, 3)
    stdout_tail = (proc.stdout or "")[-4000:]
    stderr_tail = (proc.stderr or "")[-4000:]
    return {
        "cmd": cmd,
        "returncode": proc.returncode,
        "status": "pass" if proc.returncode == 0 else "fail",
        "elapsed_s": elapsed,
        "stdout_tail": stdout_tail,
        "stderr_tail": stderr_tail,
    }


def extract_tutorial_scripts(tutorials_dir: Path) -> list[dict[str, Any]]:
    extracted: list[dict[str, Any]] = []
    for md_path in sorted(tutorials_dir.glob("*.md")):
        if md_path.name == "_index.md":
            continue
        text = md_path.read_text(encoding="utf-8")
        kind_m = KIND_ATTR_RE.search(text)
        is_app_note = (kind_m is not None and kind_m.group(1) == "application_note") or md_path.name.startswith("101-")

        for idx, match in enumerate(GUI_CODE_RE.finditer(text), start=1):
            attrs, body = match.group(1), match.group(2)
            if "---CODE---" not in body:
                continue
            code = body.split("---CODE---", 1)[1].strip()
            # Strip accidental markdown code fences if present
            if code.startswith("```"):
                lines = code.splitlines()
                if lines and lines[0].startswith("```"):
                    lines = lines[1:]
                if lines and lines[-1].strip() == "```":
                    lines = lines[:-1]
                code = "\n".join(lines).strip()

            id_m = ID_ATTR_RE.search(attrs)
            block_id = id_m.group(1) if id_m else f"{md_path.stem}_{idx}"
            extracted.append(
                {
                    "source_md": md_path.name,
                    "block_id": block_id,
                    "is_app_note": is_app_note,
                    "code": code + "\n",
                }
            )
    return extracted


def verify_tutorials(
    repo_root: Path,
    nyx_bin: Path,
    env: dict[str, str],
    include_app_notes: bool,
    check_figures: bool,
) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    tutorials_dir = repo_root / "website" / "content" / "tutorials"
    scripts = extract_tutorial_scripts(tutorials_dir)
    if not scripts:
        raise RuntimeError(f"No tutorial scripts extracted under {tutorials_dir}")

    with tempfile.TemporaryDirectory(prefix="nyx-tutorial-verify-") as tmp:
        ws = Path(tmp)
        shutil.copytree(repo_root / "examples", ws / "examples")
        if (repo_root / "materials").is_dir():
            shutil.copytree(repo_root / "materials", ws / "materials")
        (ws / "out").mkdir(exist_ok=True)
        scripts_dir = ws / "scripts"
        scripts_dir.mkdir(exist_ok=True)

        for item in scripts:
            script_path = scripts_dir / f"{item['block_id']}.nys"
            script_path.write_text(item["code"], encoding="utf-8")

            check_res = run_cmd(
                [str(nyx_bin), "check", str(script_path), "--json"],
                cwd=ws,
                env=env,
                timeout_s=120,
            )
            check_res["name"] = f"tutorial:check:{item['block_id']}"
            check_res["source_md"] = item["source_md"]
            results.append(check_res)

            should_execute = (not item["is_app_note"]) or include_app_notes
            if should_execute and check_res["status"] == "pass":
                timeout_s = 600 if item["is_app_note"] else 240
                run_res = run_cmd(
                    [
                        str(nyx_bin),
                        "run",
                        str(script_path),
                        "--workspace",
                        str(ws),
                        "--seconds",
                        str(timeout_s),
                    ],
                    cwd=ws,
                    env=env,
                    timeout_s=timeout_s + 60,
                )
                run_res["name"] = f"tutorial:run:{item['block_id']}"
                run_res["source_md"] = item["source_md"]
                results.append(run_res)
            elif item["is_app_note"] and not include_app_notes:
                results.append(
                    {
                        "name": f"tutorial:run:{item['block_id']}",
                        "source_md": item["source_md"],
                        "cmd": ["nyx", "run", script_path.name],
                        "returncode": 0,
                        "status": "checked_only",
                        "elapsed_s": 0.0,
                        "stdout_tail": "Static nyx check passed; pass --include-app-notes to execute full 3D OMC sweeps.",
                        "stderr_tail": "",
                    }
                )

    if check_figures:
        fig_sh = repo_root / "tools" / "gen_site_figures.sh"
        fig_env = dict(env)
        fig_env["NYX_BIN"] = str(nyx_bin)
        fig_res = run_cmd(
            ["bash", str(fig_sh)],
            cwd=repo_root,
            env=fig_env,
            timeout_s=300,
        )
        fig_res["name"] = "figures:gen_site_figures"
        results.append(fig_res)

    return results


def verify_benchmarks(
    repo_root: Path,
    out_dir: Path,
    env: dict[str, str],
) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    squadds_out = out_dir / "squadds"
    cal_out = squadds_out / "calibrations"
    squadds_out.mkdir(parents=True, exist_ok=True)
    cal_out.mkdir(parents=True, exist_ok=True)

    for test_name in VALIDATION_TESTS:
        res = run_cmd(
            [
                "cargo",
                "test",
                "--release",
                "-p",
                "nyx-engine",
                "--test",
                "it",
                "--",
                f"{test_name}::",
                "--test-threads=1",
            ],
            cwd=repo_root,
            env=env,
            timeout_s=1800,
        )
        res["name"] = f"benchmark:{test_name}"
        results.append(res)

    for pkg, test_name in [
        ("nyx-analysis", "squadds_smoke"),
        ("nyx-engine", "squadds_engine_smoke"),
        ("nyx-engine", "fr25_33_e2e"),
    ]:
        res = run_cmd(
            [
                "cargo",
                "test",
                "--release",
                "-p",
                pkg,
                "--test",
                "it",
                "--",
                f"{test_name}::",
                "--test-threads=1",
            ],
            cwd=repo_root,
            env=env,
            timeout_s=1800,
        )
        res["name"] = f"benchmark:{pkg}:{test_name}"
        results.append(res)

    bug_res = run_cmd(
        [
            "cargo",
            "run",
            "--release",
            "-p",
            "nyx-engine",
            "--example",
            "squadds_bench",
            "--",
            "bug-checks",
            "--out",
            str(squadds_out / "bug_checks.jsonl"),
        ],
        cwd=repo_root,
        env=env,
        timeout_s=1800,
    )
    bug_res["name"] = "benchmark:squadds_bench:bug-checks"
    results.append(bug_res)

    cal_res = run_cmd(
        [
            "cargo",
            "run",
            "--release",
            "-p",
            "nyx-engine",
            "--example",
            "squadds_bench",
            "--",
            "calibrate",
            "--which",
            "all",
            "--out",
            str(cal_out),
        ],
        cwd=repo_root,
        env=env,
        timeout_s=1800,
    )
    cal_res["name"] = "benchmark:squadds_bench:calibrate"
    results.append(cal_res)

    return results


def _read_wot_rev(repo_root: Path) -> str | None:
    for var in ("NYX_BUILD_WOT_REV", "WOT_REV"):
        val = os.environ.get(var, "").replace("\0", "").strip()
        if val:
            return val
    for filename, short_key, full_key, full_len in (
        ("base-rev", "short_base_rev", "base_rev", 12),
        ("shim-state.json", "short_rev", "rev_id_40", 8),
    ):
        marker = repo_root / ".wot-ws" / filename
        if not marker.is_file():
            continue
        try:
            data = json.loads(marker.read_text(encoding="utf-8"))
            short_rev = str(data.get(short_key) or "").replace("\0", "").strip()
            if short_rev:
                return short_rev
            full_rev = str(data.get(full_key) or "").replace("\0", "").strip()
            if full_rev:
                return full_rev[:full_len]
        except Exception:
            pass
    return None


def git_info(repo_root: Path) -> tuple[str, str]:
    wot_rev = _read_wot_rev(repo_root)
    git_exe = shutil.which("git")
    sha = wot_rev or ""
    if not sha and git_exe:
        proc = subprocess.run(
            [git_exe, "rev-parse", "--short=8", "HEAD"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0:
            sha = proc.stdout.strip()
    tag = "untagged"
    if git_exe:
        proc = subprocess.run(
            [git_exe, "describe", "--tags", "--always"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            tag = proc.stdout.strip()
    return sha or "unknown", tag


def nyx_version(nyx_bin: Path, env: dict[str, str]) -> str:
    proc = subprocess.run(
        [str(nyx_bin), "--version"],
        capture_output=True,
        text=True,
        env=env,
    )
    return (proc.stdout or proc.stderr).strip() or "unknown"


def write_reports(
    out_dir: Path,
    metadata: dict[str, Any],
    results: list[dict[str, Any]],
) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "verification_report.json"
    md_path = out_dir / "verification_report.md"

    payload = {"metadata": metadata, "results": results}
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# nyx Release Benchmark & Tutorial Verification Report",
        "",
        f"- **Timestamp (UTC):** `{metadata['timestamp_utc']}`",
        f"- **nyx Version:** `{metadata['nyx_version']}`",
        f"- **Git Revision:** `{metadata['git_sha']}` (`{metadata['git_tag']}`)",
        f"- **Mode:** `{metadata['mode']}`",
        f"- **Summary:** `{metadata['passed']}` passed, `{metadata['checked_only']}` static-checked only, `{metadata['failed']}` failed",
        "",
        "| Check | Status | Elapsed (s) | Notes |",
        "|---|---|---:|---|",
    ]
    for r in results:
        note = ""
        if r["status"] == "fail":
            tail = (r.get("stderr_tail") or r.get("stdout_tail") or "").strip().splitlines()
            note = tail[-1][:120].replace("|", "\\|") if tail else "non-zero exit"
        elif r["status"] == "checked_only":
            note = "static nyx check ok"
        lines.append(f"| `{r['name']}` | `{r['status']}` | {r['elapsed_s']:.2f} | {note} |")

    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return json_path, md_path


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify nyx tutorials, showcase figures, and validation benchmarks."
    )
    parser.add_argument(
        "--nyx-bin",
        default=None,
        help="Path to nyx binary (defaults to target/release/nyx or PATH).",
    )
    parser.add_argument(
        "--mode",
        choices=["all", "tutorials", "benchmarks"],
        default="all",
        help="Subset to verify (default: all).",
    )
    parser.add_argument(
        "--include-app-notes",
        action="store_true",
        help="Also execute long 3D OMC sweeps in Application Note 101 via `nyx run`.",
    )
    parser.add_argument(
        "--check-figures",
        action="store_true",
        help="Also run tools/gen_site_figures.sh to verify showcase figure generation.",
    )
    parser.add_argument(
        "--out",
        default="runs/release-verify",
        help="Output directory for JSON/Markdown reports and SQuADDS artifacts.",
    )
    args = parser.parse_args()

    repo_root = resolve_repo_root()
    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = (repo_root / out_dir).resolve()

    env = dict(os.environ)
    env.setdefault("NYX_QUEUE_LEASE_DEAD_SECS", "60")
    if (repo_root / "materials").is_dir():
        env.setdefault("NYX_MATERIALS", str(repo_root / "materials"))

    nyx_bin = resolve_nyx_bin(repo_root, args.nyx_bin)
    env["PATH"] = str(nyx_bin.parent) + os.pathsep + env.get("PATH", "")

    all_results: list[dict[str, Any]] = []
    if args.mode in ("all", "tutorials"):
        print(f"=== Running tutorial verification using {nyx_bin} ===", flush=True)
        all_results.extend(
            verify_tutorials(
                repo_root=repo_root,
                nyx_bin=nyx_bin,
                env=env,
                include_app_notes=args.include_app_notes,
                check_figures=args.check_figures,
            )
        )

    if args.mode in ("all", "benchmarks"):
        print("=== Running V&V 20 & SQuADDS benchmark suites ===", flush=True)
        all_results.extend(
            verify_benchmarks(
                repo_root=repo_root,
                out_dir=out_dir,
                env=env,
            )
        )

    passed = sum(1 for r in all_results if r["status"] == "pass")
    checked_only = sum(1 for r in all_results if r["status"] == "checked_only")
    failed = sum(1 for r in all_results if r["status"] == "fail")
    sha, tag = git_info(repo_root)
    metadata = {
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "nyx_version": nyx_version(nyx_bin, env),
        "git_sha": sha,
        "git_tag": tag,
        "mode": args.mode,
        "include_app_notes": args.include_app_notes,
        "check_figures": args.check_figures,
        "passed": passed,
        "checked_only": checked_only,
        "failed": failed,
    }
    json_path, md_path = write_reports(out_dir, metadata, all_results)
    print(
        f"Verification finished: passed={passed}, checked_only={checked_only}, failed={failed}\n"
        f"Reports: {json_path} and {md_path}",
        flush=True,
    )
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
