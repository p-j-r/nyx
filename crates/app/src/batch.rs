// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Headless runs without a window, for workstations and clusters:
//!
//! ```text
//! nyx --batch model.nyx.json [--physics ems,sms] [--progress] [--memory MB]
//! ```
//!
//! The project is read, meshed and solved by the engine, the same code as the window and the MCP server, and the summary and the stage log
//! of every solved physics are printed. Without `--physics` the active physics is solved (with those it takes fields from).

use nyx_engine::facade::physics::Scalar;
use nyx_engine::Engine;
use serde_json::json;

const BATCH_USAGE: &str =
    "usage: nyx --batch PROJECT.nyx.json [--physics dfs|sms|ems[,...]] [--progress] [--memory MB]";

fn resolve_example_path(raw: &str) -> String {
    let p = std::path::Path::new(raw);
    if p.exists() || p.is_absolute() {
        return raw.to_string();
    }
    let norm = raw.replace('\\', "/");
    if !norm.starts_with("examples/") {
        return raw.to_string();
    }
    if let Ok(exe) = std::env::current_exe() {
        if let Some(dir) = exe.parent() {
            for rel_base in [dir.to_path_buf(), dir.join(".."), dir.join("../Resources")] {
                let cand = rel_base.join(&norm);
                if cand.is_file() {
                    return cand.to_string_lossy().into_owned();
                }
            }
        }
    }
    raw.to_string()
}

pub fn run(args: &[String]) -> Result<(), (i32, String)> {
    if args.iter().any(|a| matches!(a.as_str(), "-h" | "--help")) {
        crate::outln!("{BATCH_USAGE}");
        return Ok(());
    }
    let mut path = None;
    let mut physics: Option<Vec<String>> = None;
    let mut progress = false;
    let mut memory_mb: Option<u64> = None;
    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        if let Some(v) = arg.strip_prefix("--memory=") {
            memory_mb = Some(
                v.parse::<u64>()
                    .map_err(|_| (2, "--memory needs a number of megabytes".to_string()))?,
            );
        } else {
            match arg {
                "--physics" => {
                    i += 1;
                    let v = args.get(i).ok_or_else(|| {
                        (
                            2,
                            "--physics needs the code of a physics (dfs, sms, ems), or several separated by commas".to_string(),
                        )
                    })?;
                    physics = Some(
                        v.split(',')
                            .map(|s| s.trim().to_string())
                            .filter(|s| !s.is_empty())
                            .collect(),
                    );
                }
                "--progress" => progress = true,
                "--memory" => {
                    i += 1;
                    let v = args
                        .get(i)
                        .ok_or_else(|| (2, "--memory needs a number of megabytes".to_string()))?;
                    memory_mb =
                        Some(v.parse::<u64>().map_err(|_| {
                            (2, "--memory needs a number of megabytes".to_string())
                        })?);
                }
                a if a.starts_with('-') && a != "-" => {
                    return Err((2, format!("unknown option {a}\n{BATCH_USAGE}")));
                }
                a => path = Some(a.to_string()),
            }
        }
        i += 1;
    }
    let path = path
        .map(|p| resolve_example_path(&p))
        .ok_or_else(|| (2, BATCH_USAGE.to_string()))?;
    let mut engine = Engine::new();
    if let Some(mb) = memory_mb {
        engine.set_memory_ceiling(Some(mb << 20));
    }
    if progress {
        engine.set_progress_sink(Some(std::sync::Arc::new(|line: &str| {
            crate::errln!("[progress] {line}");
        })));
    }
    engine
        .call("project_open", &json!({ "path": path }))
        .map_err(|e| (1, e.to_string()))?;
    let mesh = engine.mesh_now().map_err(|e| (1, e.to_string()))?;
    crate::outln!(
        "{} cells, {} points",
        mesh["mesh"]["cells"],
        engine.model().map(|m| m.mesh().n_points()).unwrap_or(0)
    );
    engine.solve_now(physics).map_err(|e| (1, e.to_string()))?;
    let mut ids: Vec<String> = engine
        .project()
        .physics
        .iter()
        .map(|s| s.physics.clone())
        .collect();
    ids.retain(|id| engine.result(id).is_some());
    for id in ids {
        let (result, _) = engine.result(&id).expect("listed");
        crate::outln!(
            "{id}: solved in {:.2} s, {} dofs, {} solution(s)",
            result.seconds,
            result.dofs,
            result.solutions.len()
        );
        for (n, v) in &result.scalars {
            match v {
                Scalar::Num(x) => crate::outln!("  {n} = {x}"),
                Scalar::Text(t) => crate::outln!("  {n} = {t}"),
            }
        }
        if !result.log.is_empty() {
            crate::outln!("what the solver did:");
            for l in &result.log {
                crate::outln!("  {l}");
            }
        }
    }
    Ok(())
}
