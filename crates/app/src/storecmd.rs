// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Workspace disk accounting and HDF5 blob pruning (`nyx store usage`, `nyx store prune`).

use nyx_engine::facade::store::flow::{workflows_root, WorkflowDir, WorkflowLock};
use nyx_engine::facade::store::runs::{self, RunPatch, RunRecord};
use nyx_engine::facade::store::util::{now_secs, parse_iso};
use nyx_engine::facade::store::workspace::{resolve_workspace_root, Workspace};
use serde_json::{json, Value};
use std::io::IsTerminal as _;
use std::path::{Path, PathBuf};

pub type Exit = (i32, String);

const USAGE_BODY: &str = "\
usage: nyx store usage [WORKSPACE] [--experiment ID] [--json]
       nyx store prune [WORKSPACE] (--strip-fields | --repack) [--keep-last N]
                       [--experiment ID] [--older-than-days N] [--dry-run] [--yes] [--json]";

fn usage_err(what: &str) -> Exit {
    (2, format!("{what}\n{USAGE_BODY}"))
}

fn help_text() -> String {
    format!(
        "{USAGE_BODY}\n\n\
         Subcommands:\n  \
           usage   Scan workspace workflow disk usage (lock-free)\n  \
           prune   Strip or repack heavy blobs/<rid>.h5 files safely under WorkflowLock\n\n\
         Options:\n  \
           --strip-fields         Delete blobs/<rid>.h5 while preserving runs.jsonl, specs/, analyses, and logs\n  \
           --repack               Losslessly repack blobs/<rid>.h5 in-place\n  \
           --keep-last N          Keep blobs/<rid>.h5 for the newest N matching runs (starred runs stay protected)\n  \
           --experiment ID        Restrict scan/prune to one experiment id (e.g. e1)\n  \
           --older-than-days N    Only target runs strictly older than N days\n  \
           --dry-run              Preview candidates and reclaimable bytes without modifying files or acquiring locks\n  \
           --yes                  Skip interactive confirmation prompt\n  \
           --json                 Emit machine-readable JSON output\n  \
           -h, --help             Show this help message and exit"
    )
}

fn dir_bytes_no_symlink(dir: &Path) -> u64 {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return 0;
    };
    let mut total: u64 = 0;
    for ent in rd.flatten() {
        let p = ent.path();
        let Ok(meta) = std::fs::symlink_metadata(&p) else {
            continue;
        };
        if meta.file_type().is_symlink() {
            continue;
        }
        if meta.is_dir() {
            total = total.saturating_add(dir_bytes_no_symlink(&p));
        } else if meta.is_file() {
            total = total.saturating_add(meta.len());
        }
    }
    total
}

fn fmt_bytes(b: u64) -> String {
    if b >= 1_000_000_000 {
        format!("{:.2} GB", b as f64 / 1e9)
    } else if b >= 1_000_000 {
        format!("{:.2} MB", b as f64 / 1e6)
    } else if b >= 1_000 {
        format!("{:.1} KB", b as f64 / 1e3)
    } else {
        format!("{b} B")
    }
}

fn workflow_dirs(ws_root: &Path) -> Vec<PathBuf> {
    let wf_root = workflows_root(ws_root);
    let Ok(rd) = std::fs::read_dir(&wf_root) else {
        return Vec::new();
    };
    let mut dirs: Vec<PathBuf> = rd
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.join("workflow.json").is_file())
        .collect();
    dirs.sort();
    dirs
}

fn run_exp(r: &RunRecord) -> &str {
    if r.exp.is_empty() {
        "e1"
    } else {
        r.exp.as_str()
    }
}

fn resolve_ws_arg(ws_arg: Option<String>) -> PathBuf {
    match ws_arg {
        Some(s) => PathBuf::from(s),
        None => resolve_workspace_root(),
    }
}

struct UsageOpts {
    workspace: Option<String>,
    experiment: Option<String>,
    json: bool,
}

fn parse_usage_opts(args: &[String]) -> Result<UsageOpts, Exit> {
    let mut o = UsageOpts {
        workspace: None,
        experiment: None,
        json: false,
    };
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if let Some(v) = a.strip_prefix("--experiment=") {
            if v.trim().is_empty() {
                return Err(usage_err("--experiment needs an id"));
            }
            o.experiment = Some(v.to_string());
        } else {
            match a {
                "--json" => o.json = true,
                "--experiment" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .filter(|s| !s.trim().is_empty())
                        .ok_or_else(|| usage_err("--experiment needs an id"))?;
                    o.experiment = Some(v.clone());
                }
                arg if arg.starts_with('-') => {
                    return Err(usage_err(&format!("unknown option {arg}")))
                }
                arg if o.workspace.is_none() => o.workspace = Some(arg.to_string()),
                arg => return Err(usage_err(&format!("unexpected argument '{arg}'"))),
            }
        }
        i += 1;
    }
    Ok(o)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum PruneMode {
    StripFields,
    Repack,
}

struct PruneOpts {
    workspace: Option<String>,
    mode: PruneMode,
    keep_last: Option<usize>,
    experiment: Option<String>,
    older_than_days: Option<u32>,
    dry_run: bool,
    yes: bool,
    json: bool,
}

fn parse_prune_opts(args: &[String]) -> Result<PruneOpts, Exit> {
    let mut workspace: Option<String> = None;
    let mut strip = false;
    let mut repack = false;
    let mut keep_last: Option<usize> = None;
    let mut experiment: Option<String> = None;
    let mut older_than_days: Option<u32> = None;
    let mut dry_run = false;
    let mut yes = false;
    let mut json = false;

    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if let Some(v) = a.strip_prefix("--keep-last=") {
            keep_last = Some(
                v.parse()
                    .map_err(|_| usage_err("--keep-last needs a non-negative integer"))?,
            );
        } else if let Some(v) = a.strip_prefix("--experiment=") {
            if v.trim().is_empty() {
                return Err(usage_err("--experiment needs an id"));
            }
            experiment = Some(v.to_string());
        } else if let Some(v) = a.strip_prefix("--older-than-days=") {
            older_than_days = Some(
                v.parse()
                    .map_err(|_| usage_err("--older-than-days needs a non-negative integer"))?,
            );
        } else {
            match a {
                "--strip-fields" => strip = true,
                "--repack" => repack = true,
                "--dry-run" => dry_run = true,
                "--yes" | "-y" => yes = true,
                "--json" => json = true,
                "--keep-last" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .ok_or_else(|| usage_err("--keep-last needs a non-negative integer"))?;
                    keep_last = Some(
                        v.parse()
                            .map_err(|_| usage_err("--keep-last needs a non-negative integer"))?,
                    );
                }
                "--experiment" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .filter(|s| !s.trim().is_empty())
                        .ok_or_else(|| usage_err("--experiment needs an id"))?;
                    experiment = Some(v.clone());
                }
                "--older-than-days" => {
                    i += 1;
                    let v = args.get(i).ok_or_else(|| {
                        usage_err("--older-than-days needs a non-negative integer")
                    })?;
                    older_than_days = Some(v.parse().map_err(|_| {
                        usage_err("--older-than-days needs a non-negative integer")
                    })?);
                }
                arg if arg.starts_with('-') => {
                    return Err(usage_err(&format!("unknown option {arg}")))
                }
                arg if workspace.is_none() => workspace = Some(arg.to_string()),
                arg => return Err(usage_err(&format!("unexpected argument '{arg}'"))),
            }
        }
        i += 1;
    }

    let mode = match (strip, repack) {
        (true, false) => PruneMode::StripFields,
        (false, true) => PruneMode::Repack,
        (true, true) => {
            return Err(usage_err(
                "specify either --strip-fields or --repack, not both",
            ))
        }
        (false, false) => {
            return Err(usage_err(
                "missing required mode flag: --strip-fields or --repack",
            ))
        }
    };

    Ok(PruneOpts {
        workspace,
        mode,
        keep_last,
        experiment,
        older_than_days,
        dry_run,
        yes,
        json,
    })
}

pub fn run_usage(args: &[String]) -> Result<Value, Exit> {
    let o = parse_usage_opts(args)?;
    let ws_root = resolve_ws_arg(o.workspace);
    if !ws_root.exists() {
        return Err((
            1,
            format!("{}: workspace does not exist", ws_root.display()),
        ));
    }
    let ws = Workspace::open(&ws_root).map_err(|e| (1, e))?;
    let policy = ws.load_policy().map_err(|e| (1, e))?;
    let total_bytes = ws.disk_usage_bytes();

    let mut wf_rows = Vec::new();
    let mut sum_h5_bytes = 0u64;
    let mut sum_runs = 0usize;
    let mut sum_runs_with_h5 = 0usize;

    for dir in workflow_dirs(&ws_root) {
        let Ok(wf) = WorkflowDir::open_with(&dir, nyx_engine::store_link::card_of) else {
            continue;
        };
        let wf_bytes = dir_bytes_no_symlink(&wf.root);
        let (runs_all, bad_lines) = wf.runs_all();
        let filtered: Vec<&RunRecord> = runs_all
            .iter()
            .filter(|r| o.experiment.as_deref().is_none_or(|eid| run_exp(r) == eid))
            .collect();
        let mut h5_bytes = 0u64;
        let mut log_bytes = 0u64;
        let mut runs_with_h5 = 0usize;
        for r in &filtered {
            let p_h5 = wf.blob_h5(&r.id);
            if p_h5.is_file() {
                h5_bytes =
                    h5_bytes.saturating_add(std::fs::metadata(&p_h5).map(|m| m.len()).unwrap_or(0));
                runs_with_h5 += 1;
            }
            let p_log = wf.blob_log(&r.id);
            if p_log.is_file() {
                log_bytes = log_bytes
                    .saturating_add(std::fs::metadata(&p_log).map(|m| m.len()).unwrap_or(0));
            }
        }
        sum_h5_bytes = sum_h5_bytes.saturating_add(h5_bytes);
        sum_runs += filtered.len();
        sum_runs_with_h5 += runs_with_h5;
        wf_rows.push(json!({
            "id": wf.wf.id,
            "title": wf.wf.title,
            "path": wf.root.to_string_lossy(),
            "total_bytes": wf_bytes,
            "blobs_h5_bytes": h5_bytes,
            "blobs_log_bytes": log_bytes,
            "runs": filtered.len(),
            "runs_with_h5": runs_with_h5,
            "corrupt_ledger_lines": bad_lines,
        }));
    }

    let report = json!({
        "workspace": ws_root.to_string_lossy(),
        "total_bytes": total_bytes,
        "blobs_h5_bytes": sum_h5_bytes,
        "runs": sum_runs,
        "runs_with_h5": sum_runs_with_h5,
        "max_workspace_gb": policy.as_ref().and_then(|p| p.max_workspace_gb),
        "quota_policy": policy.as_ref().and_then(|p| p.quota_policy.clone()),
        "workflows": wf_rows,
    });

    if o.json {
        crate::outln!(
            "{}",
            serde_json::to_string_pretty(&report).unwrap_or_default()
        );
    } else {
        crate::outln!(
            "Workspace: {} ({} total, {} HDF5 blobs across {} runs / {} workflows)",
            ws_root.display(),
            fmt_bytes(total_bytes),
            fmt_bytes(sum_h5_bytes),
            sum_runs,
            report["workflows"].as_array().map_or(0, Vec::len),
        );
        for row in report["workflows"].as_array().into_iter().flatten() {
            crate::outln!(
                "  {:<28} {:>10}  ({} runs, {} with .h5, {} HDF5)",
                row["id"].as_str().unwrap_or(""),
                fmt_bytes(row["total_bytes"].as_u64().unwrap_or(0)),
                row["runs"].as_u64().unwrap_or(0),
                row["runs_with_h5"].as_u64().unwrap_or(0),
                fmt_bytes(row["blobs_h5_bytes"].as_u64().unwrap_or(0)),
            );
        }
    }
    Ok(report)
}

pub fn run_prune(args: &[String]) -> Result<Value, Exit> {
    let o = parse_prune_opts(args)?;
    let ws_root = resolve_ws_arg(o.workspace);
    if !ws_root.exists() {
        return Err((
            1,
            format!("{}: workspace does not exist", ws_root.display()),
        ));
    }
    let now = now_secs();
    let cutoff = o
        .older_than_days
        .map(|d| now.saturating_sub(d as i64 * 86_400));

    let dirs = workflow_dirs(&ws_root);
    let mut total_before: u64 = 0;
    let mut total_after: u64 = 0;
    let mut runs_affected: usize = 0;
    let mut workflows_modified: usize = 0;
    let mut wf_reports: Vec<Value> = Vec::new();

    struct PlanItem {
        wf: WorkflowDir,
        targets: Vec<(String, PathBuf, u64)>,
    }
    let mut plans = Vec::new();

    for dir in dirs {
        let wf =
            WorkflowDir::open_with(&dir, nyx_engine::store_link::card_of).map_err(|e| (1, e))?;
        let (runs_all, _) = wf.runs_all();
        let mut eligible: Vec<(&RunRecord, PathBuf, u64)> = Vec::new();
        for r in &runs_all {
            if let Some(ref eid) = o.experiment {
                if run_exp(r) != eid {
                    continue;
                }
            }
            if o.mode == PruneMode::StripFields && r.star {
                continue;
            }
            let h5 = wf.blob_h5(&r.id);
            if !h5.is_file() {
                continue;
            }
            let bytes = std::fs::metadata(&h5).map(|m| m.len()).unwrap_or(0);
            eligible.push((r, h5, bytes));
        }

        let slice_end = match o.keep_last {
            Some(k) => eligible.len().saturating_sub(k),
            None => eligible.len(),
        };
        let mut targets = Vec::new();
        for (r, h5, bytes) in &eligible[..slice_end] {
            if let Some(ts_limit) = cutoff {
                let Some(ts) = parse_iso(&r.t) else {
                    continue;
                };
                if ts > ts_limit {
                    continue;
                }
            }
            targets.push((r.id.clone(), h5.clone(), *bytes));
        }
        plans.push(PlanItem { wf, targets });
    }

    if !o.dry_run
        && !o.yes
        && !o.json
        && std::io::stdin().is_terminal()
        && std::io::stdout().is_terminal()
    {
        let cand_runs: usize = plans.iter().map(|p| p.targets.len()).sum();
        let cand_bytes: u64 = plans
            .iter()
            .flat_map(|p| p.targets.iter().map(|(_, _, b)| *b))
            .sum();
        if cand_runs > 0 {
            use std::io::Write as _;
            let action = if o.mode == PruneMode::StripFields {
                "strip HDF5 fields from"
            } else {
                "repack"
            };
            eprint!(
                "nyx store prune: {action} {cand_runs} run(s) ({})? [y/N] ",
                fmt_bytes(cand_bytes)
            );
            let _ = std::io::stderr().flush();
            let mut reply = String::new();
            std::io::stdin()
                .read_line(&mut reply)
                .map_err(|e| (1, format!("failed reading confirmation: {e}")))?;
            if !matches!(reply.trim().to_ascii_lowercase().as_str(), "y" | "yes") {
                return Err((1, "aborted".into()));
            }
        }
    }

    for mut plan in plans {
        if plan.targets.is_empty() {
            continue;
        }
        let before_wf: u64 = plan.targets.iter().map(|(_, _, b)| *b).sum();
        total_before = total_before.saturating_add(before_wf);

        if o.dry_run {
            let after_wf = match o.mode {
                PruneMode::StripFields => 0,
                PruneMode::Repack => before_wf,
            };
            total_after = total_after.saturating_add(after_wf);
            runs_affected += plan.targets.len();
            workflows_modified += 1;
            wf_reports.push(json!({
                "workflow": plan.wf.wf.id,
                "runs": plan.targets.iter().map(|(id, _, _)| id.clone()).collect::<Vec<_>>(),
                "bytes_before": before_wf,
                "bytes_after": after_wf,
                "bytes_reclaimed": before_wf.saturating_sub(after_wf),
            }));
            continue;
        }

        let wf_lock = match WorkflowLock::acquire(&plan.wf.root) {
            Ok(Ok(lock)) => lock,
            Ok(Err(holder)) => {
                return Err((
                    1,
                    format!(
                        "{}: workflow locked by pid {} on host '{}' (token {})",
                        plan.wf.root.display(),
                        holder.pid,
                        holder.host_id,
                        holder.token
                    ),
                ));
            }
            Err(e) => return Err((1, e)),
        };

        let after_wf = match o.mode {
            PruneMode::StripFields => {
                let ids: Vec<String> = plan.targets.iter().map(|(id, _, _)| id.clone()).collect();
                let freed = plan.wf.strip_runs_h5(&ids).map_err(|e| (1, e))?;
                before_wf.saturating_sub(freed)
            }
            PruneMode::Repack => {
                #[cfg(not(feature = "hdf5"))]
                {
                    let _ = &wf_lock;
                    return Err((
                        1,
                        "--repack requires a build with the `hdf5` feature".into(),
                    ));
                }
                #[cfg(feature = "hdf5")]
                {
                    let (runs_now, _) = plan.wf.runs_all();
                    let by_id: std::collections::HashMap<String, RunRecord> =
                        runs_now.into_iter().map(|r| (r.id.clone(), r)).collect();
                    let mut sum_after = 0u64;
                    for (rid, h5_path, old_bytes) in &plan.targets {
                        let (_, new_bytes) =
                            nyx_engine::h5io::repack_h5_lossless(h5_path).map_err(|e| (1, e))?;
                        sum_after = sum_after.saturating_add(new_bytes);
                        if new_bytes != *old_bytes {
                            if let Some(rec) = by_id.get(rid) {
                                let mut updated = rec.artifacts.clone();
                                for a in &mut updated {
                                    if a.kind == "result" || a.path.ends_with(".h5") {
                                        a.bytes = new_bytes;
                                    }
                                }
                                runs::append_patch(
                                    &plan.wf.runs_path(),
                                    rid,
                                    RunPatch {
                                        artifacts: Some(updated),
                                        ..Default::default()
                                    },
                                )
                                .map_err(|e| (1, e))?;
                            }
                        }
                    }
                    sum_after
                }
            }
        };
        drop(wf_lock);

        total_after = total_after.saturating_add(after_wf);
        runs_affected += plan.targets.len();
        workflows_modified += 1;
        wf_reports.push(json!({
            "workflow": plan.wf.wf.id,
            "runs": plan.targets.iter().map(|(id, _, _)| id.clone()).collect::<Vec<_>>(),
            "bytes_before": before_wf,
            "bytes_after": after_wf,
            "bytes_reclaimed": before_wf.saturating_sub(after_wf),
        }));
    }

    let reclaimed = total_before.saturating_sub(total_after);
    let summary = json!({
        "mode": match o.mode { PruneMode::StripFields => "strip_fields", PruneMode::Repack => "repack" },
        "dry_run": o.dry_run,
        "workspace": ws_root.to_string_lossy(),
        "workflows_modified": workflows_modified,
        "runs_affected": runs_affected,
        "bytes_before": total_before,
        "bytes_after": total_after,
        "bytes_reclaimed": reclaimed,
        "workflows": wf_reports,
    });

    if o.json {
        crate::outln!(
            "{}",
            serde_json::to_string_pretty(&summary).unwrap_or_default()
        );
    } else {
        let prefix = if o.dry_run {
            "Dry run: would affect"
        } else {
            "Pruned"
        };
        crate::outln!(
            "{prefix} {runs_affected} run(s) across {workflows_modified} workflow(s); reclaimed {} ({} -> {})",
            fmt_bytes(reclaimed),
            fmt_bytes(total_before),
            fmt_bytes(total_after),
        );
    }
    Ok(summary)
}

pub fn run(args: &[String]) -> Result<(), Exit> {
    if args.is_empty() || matches!(args.first().map(String::as_str), Some("--help" | "-h")) {
        crate::outln!("{}", help_text());
        return Ok(());
    }
    let sub = args[0].as_str();
    let rest = &args[1..];
    if rest.iter().any(|a| matches!(a.as_str(), "--help" | "-h")) {
        crate::outln!("{}", help_text());
        return Ok(());
    }
    match sub {
        "usage" => run_usage(rest).map(|_| ()),
        "prune" => run_prune(rest).map(|_| ()),
        other => Err(usage_err(&format!("unknown store subcommand '{other}'"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vec_s(items: &[&str]) -> Vec<String> {
        items.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn store_help_and_arg_validation() {
        assert!(run(&vec_s(&["--help"])).is_ok());
        assert!(run(&vec_s(&["usage", "--help"])).is_ok());
        assert!(run(&vec_s(&["prune", "--help"])).is_ok());
        assert_eq!(run(&vec_s(&["prune"])).unwrap_err().0, 2);
        assert_eq!(
            run(&vec_s(&["prune", "--strip-fields", "--repack"]))
                .unwrap_err()
                .0,
            2
        );
        assert_eq!(run(&vec_s(&["bogus"])).unwrap_err().0, 2);
    }

    #[test]
    fn store_usage_and_prune_strip_fields_reclaims_bytes_and_refuses_lock_contention() {
        let root = std::env::temp_dir().join(format!("nyx-storecmd-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();

        let p = nyx_engine::project::Project::new("StoreCmdTest", 2);
        let mut wf = WorkflowDir::create_with(
            &root,
            Some("sweep-test"),
            "sweep-test",
            "cli",
            &p.to_json(),
            nyx_engine::store_link::card_of,
        )
        .unwrap();
        let blobs = wf.blobs_dir();
        std::fs::create_dir_all(&blobs).unwrap();
        for (i, sz) in [(1usize, 4096usize), (2, 8192), (3, 12288)] {
            let rid = format!("r000{i}_aaaa");
            let blob = vec![0x42u8; sz];
            std::fs::write(wf.blob_h5(&rid), &blob).unwrap();
            std::fs::write(wf.blob_log(&rid), b"kept log\n").unwrap();
            let mut metrics = std::collections::BTreeMap::new();
            metrics.insert("neff_re".into(), 2.4 + i as f64 * 0.01);
            let rec = RunRecord {
                id: rid.clone(),
                t: format!("2026-01-0{}T00:00:00Z", i),
                sec: 0.5,
                exp: "e1".into(),
                metrics,
                artifacts: vec![
                    nyx_engine::facade::store::runs::Artifact {
                        kind: "result".into(),
                        path: format!("blobs/{rid}.h5"),
                        bytes: sz as u64,
                    },
                    nyx_engine::facade::store::runs::Artifact {
                        kind: "log".into(),
                        path: format!("blobs/{rid}.log"),
                        bytes: 9,
                    },
                ],
                ..Default::default()
            };
            wf.record_run("e1", rec, &p.to_json()).unwrap();
        }

        let usage = run_usage(&vec_s(&[root.to_str().unwrap(), "--json"])).unwrap();
        assert_eq!(usage["blobs_h5_bytes"].as_u64(), Some(4096 + 8192 + 12288));
        assert_eq!(usage["runs_with_h5"].as_u64(), Some(3));

        // Held WorkflowLock must refuse prune immediately.
        let lock = WorkflowLock::acquire(&wf.root).unwrap().unwrap();
        let (code, err) = run_prune(&vec_s(&[
            root.to_str().unwrap(),
            "--strip-fields",
            "--keep-last",
            "1",
            "--json",
        ]))
        .unwrap_err();
        assert_eq!(code, 1);
        assert!(err.contains("locked"), "{err}");
        lock.release().unwrap();

        // Dry run keeps everything intact.
        let dry = run_prune(&vec_s(&[
            root.to_str().unwrap(),
            "--strip-fields",
            "--keep-last",
            "1",
            "--dry-run",
            "--json",
        ]))
        .unwrap();
        assert_eq!(dry["bytes_reclaimed"].as_u64(), Some(4096 + 8192));
        assert!(wf.blob_h5("r0001_aaaa").is_file());

        // Real prune reclaims exact bytes, keeps newest 1, preserves logs & metrics, and writes RunPatch.
        let pruned = run_prune(&vec_s(&[
            root.to_str().unwrap(),
            "--strip-fields",
            "--keep-last",
            "1",
            "--yes",
            "--json",
        ]))
        .unwrap();
        assert_eq!(pruned["bytes_reclaimed"].as_u64(), Some(4096 + 8192));
        assert_eq!(pruned["runs_affected"].as_u64(), Some(2));
        assert!(!wf.blob_h5("r0001_aaaa").exists());
        assert!(!wf.blob_h5("r0002_aaaa").exists());
        assert!(wf.blob_h5("r0003_aaaa").is_file());
        assert!(
            wf.blob_log("r0001_aaaa").is_file(),
            "logs must remain preserved"
        );
        let (runs_after, bad) = wf.runs_all();
        assert_eq!(bad, 0);
        assert_eq!(runs_after.len(), 3);
        assert!(runs_after[0]
            .artifacts
            .iter()
            .all(|a| !a.path.ends_with(".h5")));
        assert!((runs_after[0].metrics["neff_re"] - 2.41).abs() < 1e-12);
        assert!(runs_after[2]
            .artifacts
            .iter()
            .any(|a| a.path.ends_with(".h5")));

        let usage_after = run_usage(&vec_s(&[root.to_str().unwrap(), "--json"])).unwrap();
        assert_eq!(usage_after["blobs_h5_bytes"].as_u64(), Some(12288));
        assert_eq!(usage_after["runs_with_h5"].as_u64(), Some(1));

        let _ = std::fs::remove_dir_all(&root);
    }
}
