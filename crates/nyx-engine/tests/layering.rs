// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The layering of the workspace (ADR 26; ROUGH_SPOTS R18, R15, R16): which crate may depend on which. The table below is the target
//! structure of `docs/history/architecture/RESTRUCTURE_PLAN.md` section 2, plus a list of edges that exist for the time being and that a named phase removes
//! (empty since restructure phase 7).
//!
//! * a dependency between workspace crates that is in neither list fails the test: change the structure on purpose, in the same commit as
//!   this table, and say why in the commit message;
//! * an entry of `TEMPORARY` that no longer exists fails too, so the table cannot keep an edge that is gone: delete the row.
//!
//! Only normal dependencies count (not dev- or build-dependencies).

use std::collections::{BTreeMap, BTreeSet};

/// crate -> the workspace crates it may depend on in the finished structure
const ALLOWED: &[(&str, &[&str])] = &[
    ("geom", &[]),
    ("femcore", &["geom"]),
    ("nyx-physics", &["femcore"]),
    // the physics crates keep femcore: the kernels use its mesh, fem and linalg
    ("nyx-dfs", &["nyx-physics", "femcore"]),
    ("nyx-sms", &["nyx-physics", "femcore"]),
    ("nyx-ems", &["nyx-physics", "femcore"]),
    ("nyx-analysis", &["nyx-physics", "femcore", "geom"]), // femcore & geom: mesh/CAD geometry and quadrature rules for analyses and figures
    ("nyx-store", &[]),
    ("nyx-storage", &[]),
    ("nyx-materials", &[]),
    (
        "nyx-engine",
        &[
            "nyx-physics",
            "nyx-dfs",
            "nyx-sms",
            "nyx-ems",
            "nyx-analysis",
            "nyx-store",
            "nyx-storage",
            "nyx-materials",
            "femcore",
            "geom",
        ],
    ),
    ("nyx-connect", &[]),
    // nyx-install depends on leaf nyx-store so user workspace config (`config.json`) validation and resolution stay single-sourced.
    ("nyx-install", &["nyx-connect", "nyx-store"]),
    ("nyx-mcp", &["nyx-engine", "nyx-script"]), // the script tools (S7, ADR 94)
    ("nyx-script", &["nyx-engine"]),            // a third front-end (S4): scripts over Engine::call
    ("nyx", &["nyx-engine", "nyx-connect", "nyx-script"]), // crates/app
];

/// edges that exist today and the phase that removes each
const TEMPORARY: &[(&str, &str, &str)] = &[];

/// a crate that is not in `ALLOWED` may not exist (it must be put in the table)
const ONLY_TEMPORARY_CRATES: &[&str] = &[];

fn workspace_graph() -> BTreeMap<String, BTreeSet<String>> {
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".into());
    let out = std::process::Command::new(cargo)
        .args(["metadata", "--format-version", "1", "--no-deps", "--offline"])
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .output()
        .expect("run cargo metadata");
    assert!(out.status.success(), "cargo metadata failed: {}", String::from_utf8_lossy(&out.stderr));
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let members: BTreeSet<String> =
        v["packages"].as_array().unwrap().iter().map(|p| p["name"].as_str().unwrap().to_string()).collect();
    let mut g = BTreeMap::new();
    for p in v["packages"].as_array().unwrap() {
        let name = p["name"].as_str().unwrap().to_string();
        let deps: BTreeSet<String> = p["dependencies"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|d| d["kind"].is_null() && d["path"].is_string())
            .map(|d| d["name"].as_str().unwrap().to_string())
            .filter(|d| members.contains(d))
            .collect();
        g.insert(name, deps);
    }
    g
}

#[test]
fn the_workspace_follows_the_layering_table() {
    let g = workspace_graph();
    let allowed: BTreeMap<&str, BTreeSet<&str>> =
        ALLOWED.iter().map(|(c, d)| (*c, d.iter().copied().collect())).collect();
    let mut errors = vec![];
    for (name, deps) in &g {
        let known = allowed.contains_key(name.as_str()) || ONLY_TEMPORARY_CRATES.contains(&name.as_str());
        if !known {
            errors.push(format!(
                "crate {name} is not in the layering table (ALLOWED): add it with the dependencies it may have"
            ));
            continue;
        }
        for d in deps {
            let ok = allowed.get(name.as_str()).is_some_and(|a| a.contains(d.as_str()))
                || TEMPORARY.iter().any(|(c, dd, _)| c == name && dd == d);
            if !ok {
                errors.push(format!("{name} depends on {d}, which the layering table does not allow"));
            }
        }
    }
    for (c, d, why) in TEMPORARY {
        match g.get(*c) {
            None => {
                errors.push(format!("TEMPORARY names the crate {c}, which no longer exists: delete the row ({why})"))
            }
            Some(deps) if !deps.contains(*d) => {
                errors.push(format!("{c} no longer depends on {d}: delete the TEMPORARY row ({why})"))
            }
            _ => {}
        }
    }
    for c in allowed.keys() {
        if !g.contains_key(*c) {
            errors.push(format!("the table lists {c}, which is not a workspace crate"));
        }
    }
    assert!(errors.is_empty(), "layering violations:\n{}", errors.join("\n"));
}

#[test]
fn no_physics_depends_on_another_physics_and_only_the_engine_names_them() {
    let g = workspace_graph();
    let physics = ["nyx-dfs", "nyx-sms", "nyx-ems"];
    for (name, deps) in &g {
        for d in deps {
            if physics.contains(&d.as_str()) {
                assert!(name == "nyx-engine", "{name} depends on the physics crate {d}: only nyx-engine may (nothing outside the physics crates names a physics)");
            }
        }
    }
    assert!(g["femcore"].iter().all(|d| !d.starts_with("nyx-")), "femcore must not depend on a nyx crate");
}

/// `geom` is a lean kernel (ADR 3; `docs/knowledge/decisions/0003-geom-lean-kernel.md`): besides no workspace crate (the table above) it has no external dependency but `serde`
/// and the optional `rayon`. A new dependency is a decision: change this list in the same commit and say why.
#[test]
fn geom_depends_on_serde_and_optional_rayon_only() {
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".into());
    let out = std::process::Command::new(cargo)
        .args(["metadata", "--format-version", "1", "--no-deps", "--offline"])
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .output()
        .expect("run cargo metadata");
    assert!(out.status.success(), "cargo metadata failed: {}", String::from_utf8_lossy(&out.stderr));
    let v: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    let geom = v["packages"].as_array().unwrap().iter().find(|p| p["name"] == "geom").expect("the geom package");
    let mut deps: Vec<(String, bool)> = geom["dependencies"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|d| d["kind"].is_null())
        .map(|d| (d["name"].as_str().unwrap().to_string(), d["optional"].as_bool().unwrap_or(false)))
        .collect();
    deps.sort();
    assert_eq!(
        deps,
        vec![("rayon".to_string(), true), ("serde".to_string(), false)],
        "the normal dependencies of geom"
    );
}

fn repo_root() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").canonicalize().expect("canonicalize repo root")
}

fn split_frontmatter(text: &str) -> (Option<String>, &str) {
    let norm = text.strip_prefix('\u{feff}').unwrap_or(text);
    let Some(rest) = norm.strip_prefix("---\n").or_else(|| norm.strip_prefix("---\r\n")) else {
        return (None, text);
    };
    if let Some(idx) = rest.find("\n---") {
        let fm = &rest[..idx];
        let after = &rest[idx + 4..];
        let body = after.strip_prefix("\r\n").or_else(|| after.strip_prefix('\n')).unwrap_or(after);
        return (Some(fm.to_string()), body);
    }
    (None, text)
}

fn yaml_scalar<'a>(fm: &'a str, key: &str) -> Option<&'a str> {
    let prefix = format!("{key}:");
    for line in fm.lines() {
        let t = line.trim();
        if let Some(val) = t.strip_prefix(&prefix) {
            let v = val.trim().trim_matches('"').trim_matches('\'');
            return Some(v);
        }
    }
    None
}

fn yaml_list(fm: &str, key: &str) -> Vec<String> {
    let mut out = vec![];
    let mut in_key = false;
    let prefix = format!("{key}:");
    for line in fm.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        if !line.starts_with(' ') && !line.starts_with('\t') {
            in_key = trimmed == prefix || trimmed.starts_with(&prefix);
            continue;
        }
        if in_key {
            if let Some(item) = trimmed.strip_prefix("- ") {
                out.push(item.trim().trim_matches('"').trim_matches('\'').to_string());
            } else if !trimmed.starts_with('-') {
                in_key = false;
            }
        }
    }
    out
}

fn extract_relative_md_links(text: &str) -> Vec<String> {
    let mut links = vec![];
    let mut in_code = false;
    for raw_line in text.lines() {
        let line = raw_line.trim();
        if line.starts_with("```") {
            in_code = !in_code;
            continue;
        }
        if in_code {
            continue;
        }
        let bytes = raw_line.as_bytes();
        let mut i = 0usize;
        while i + 3 < bytes.len() {
            if bytes[i] == b']' && bytes[i + 1] == b'(' {
                // Skip image syntax `![...](...)` if outside links, or check anyway.
                if let Some(rel_end) = raw_line[i + 2..].find(')') {
                    let target = raw_line[i + 2..i + 2 + rel_end].trim();
                    let target = target.split_whitespace().next().unwrap_or("");
                    if !target.is_empty()
                        && !target.starts_with('#')
                        && !target.starts_with("http://")
                        && !target.starts_with("https://")
                        && !target.starts_with("mailto:")
                        && !target.starts_with("file://")
                    {
                        links.push(target.to_string());
                    }
                    i += 2 + rel_end + 1;
                    continue;
                }
            }
            i += 1;
        }
    }
    links
}

#[test]
fn docs_knowledge_is_valid_okf_and_matches_layering_dag() {
    let root = repo_root();
    let okf_root = root.join("docs/knowledge");
    let root_index_path = okf_root.join("index.md");
    let root_index = std::fs::read_to_string(&root_index_path)
        .unwrap_or_else(|e| panic!("missing {}: {e}", root_index_path.display()));

    let (root_fm, root_body) = split_frontmatter(&root_index);
    let root_fm = root_fm.expect("docs/knowledge/index.md must have YAML frontmatter with okf_version");
    assert!(yaml_scalar(&root_fm, "okf_version").is_some(), "docs/knowledge/index.md must declare okf_version");

    // 1. Verify Mermaid crate DAG in docs/knowledge/index.md matches ALLOWED edges exact set-for-set.
    let mut in_mermaid = false;
    let mut dag_edges: BTreeSet<(String, String)> = BTreeSet::new();
    for raw in root_body.lines() {
        let t = raw.trim();
        if t == "```mermaid" {
            in_mermaid = true;
            continue;
        }
        if in_mermaid && t == "```" {
            break;
        }
        if !in_mermaid || t.starts_with("%%") || t.starts_with("flowchart ") || t.starts_with("graph ") || t.is_empty()
        {
            continue;
        }
        if let Some((lhs, rhs)) = t.split_once("-->") {
            let from = lhs.trim().to_string();
            for dep in rhs.split('&') {
                let to = dep.trim().to_string();
                if !to.is_empty() {
                    dag_edges.insert((from.clone(), to));
                }
            }
        }
    }
    let allowed_edges: BTreeSet<(String, String)> =
        ALLOWED.iter().flat_map(|(c, deps)| deps.iter().map(move |d| (c.to_string(), d.to_string()))).collect();
    assert_eq!(dag_edges, allowed_edges, "docs/knowledge/index.md Mermaid crate DAG drifted from layering.rs::ALLOWED");

    // 2. Verify sub-indexes, OKF frontmatter types, owned_files, relative links, and full crate coverage (uncapped).
    let mut all_md_files = vec![root_index_path.clone()];
    let mut feature_crates = BTreeSet::new();

    for (subdir, expected_types) in
        [("decisions", &["decision"][..]), ("features", &["reference"][..]), ("concepts", &["concept", "howto"][..])]
    {
        let dir = okf_root.join(subdir);
        let sub_idx_path = dir.join("index.md");
        let sub_idx = std::fs::read_to_string(&sub_idx_path)
            .unwrap_or_else(|e| panic!("missing {}: {e}", sub_idx_path.display()));
        let (sub_fm, _) = split_frontmatter(&sub_idx);
        assert!(sub_fm.is_none(), "{} must NOT have YAML frontmatter per OKF sub-index rule", sub_idx_path.display());
        assert!(
            root_body.contains(&format!("{subdir}/index.md")),
            "docs/knowledge/index.md must link to {subdir}/index.md"
        );
        all_md_files.push(sub_idx_path);

        let mut entries: Vec<_> = std::fs::read_dir(&dir)
            .unwrap_or_else(|e| panic!("read_dir {}: {e}", dir.display()))
            .filter_map(Result::ok)
            .map(|e| e.path())
            .filter(|p| p.extension().and_then(|x| x.to_str()) == Some("md"))
            .collect();
        entries.sort();

        for path in entries {
            let fname = path.file_name().and_then(|n| n.to_str()).unwrap();
            if fname == "index.md" {
                continue;
            }
            all_md_files.push(path.clone());
            let content = std::fs::read_to_string(&path).unwrap();
            let (fm, _) = split_frontmatter(&content);
            let fm = fm.unwrap_or_else(|| panic!("{} missing OKF YAML frontmatter", path.display()));
            let ty =
                yaml_scalar(&fm, "type").unwrap_or_else(|| panic!("{} missing `type:` in frontmatter", path.display()));
            assert!(
                expected_types.contains(&ty),
                "{} has type '{ty}', expected one of {:?}",
                path.display(),
                expected_types
            );
            assert!(sub_idx.contains(fname), "{} is not indexed in {}/index.md", fname, subdir);
            for owned in yaml_list(&fm, "owned_files") {
                let target = root.join(&owned);
                assert!(target.exists(), "{}: owned_files entry '{}' does not exist on disk", path.display(), owned);
            }
            if subdir == "features" {
                if let Some(c) = yaml_scalar(&fm, "crate") {
                    feature_crates.insert(c.to_string());
                }
            }
        }
    }

    // Check every crate in ALLOWED has at least one feature card.
    for (crate_name, _) in ALLOWED {
        assert!(
            feature_crates.contains(*crate_name),
            "workspace crate '{crate_name}' has no OKF feature card in docs/knowledge/features/"
        );
    }

    // 3. Verify every relative Markdown link in docs/knowledge/**/*.md resolves on disk.
    for md_path in all_md_files {
        let dir = md_path.parent().unwrap();
        let text = std::fs::read_to_string(&md_path).unwrap();
        for rel in extract_relative_md_links(&text) {
            let file_part = rel.split('#').next().unwrap_or("");
            if file_part.is_empty() {
                continue;
            }
            let dest = dir.join(file_part);
            assert!(
                dest.exists(),
                "broken link in {}: '{}' -> {} does not exist",
                md_path.display(),
                rel,
                dest.display()
            );
        }
    }
}
