// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Embeds every top-level `materials/*.toml` file inside `crates/nyx-materials/materials/`.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};

fn main() {
    let manifest_dir =
        PathBuf::from(env::var_os("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR"));
    let mat_dir = manifest_dir.join("materials");
    println!("cargo:rerun-if-changed={}", mat_dir.display());

    let mut entries: Vec<(String, String)> = Vec::new();
    let rd =
        fs::read_dir(&mat_dir).unwrap_or_else(|e| panic!("read_dir {}: {e}", mat_dir.display()));
    for entry in rd {
        let entry = entry.expect("dir entry");
        let path = entry.path();
        if !path.is_file() || path.extension().and_then(|s| s.to_str()) != Some("toml") {
            continue;
        }
        println!("cargo:rerun-if-changed={}", path.display());
        let file_name = path
            .file_name()
            .and_then(|s| s.to_str())
            .expect("UTF-8 TOML filename")
            .to_string();
        let stem = path
            .file_stem()
            .and_then(|s| s.to_str())
            .expect("UTF-8 TOML stem")
            .to_string();
        entries.push((stem, file_name));
    }
    entries.sort_by(|a, b| a.0.cmp(&b.0));

    let out_dir = Path::new(&env::var_os("OUT_DIR").expect("OUT_DIR")).to_path_buf();
    let mut generated = String::from(
        "/// Built-in materials compiled into `nyx`, sorted alphabetically by TOML stem.\n\
         pub const EMBEDDED_MATERIALS: &[(&str, &str)] = &[\n",
    );
    for (stem, file_name) in &entries {
        generated.push_str(&format!(
            "    ({stem:?}, include_str!(concat!(env!(\"CARGO_MANIFEST_DIR\"), \"/materials/\", {file_name:?}))),\n"
        ));
    }
    generated.push_str("];\n");

    fs::write(out_dir.join("embedded.rs"), generated).expect("write generated embedded.rs");
}
