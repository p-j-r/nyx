// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Leaf crate exposing the embedded default material TOML library.

include!(concat!(env!("OUT_DIR"), "/embedded.rs"));

#[cfg(test)]
mod tests {
    use super::EMBEDDED_MATERIALS;
    use std::collections::BTreeMap;
    use std::path::Path;

    #[test]
    fn embedded_materials_are_nonempty_and_sorted() {
        assert!(
            !EMBEDDED_MATERIALS.is_empty(),
            "EMBEDDED_MATERIALS must not be empty"
        );
        let stems: Vec<&str> = EMBEDDED_MATERIALS.iter().map(|(s, _)| *s).collect();
        let mut sorted = stems.clone();
        sorted.sort_unstable();
        assert_eq!(stems, sorted, "EMBEDDED_MATERIALS must be sorted by stem");
        assert!(stems.contains(&"air"));
        assert!(stems.contains(&"silicon"));
        assert!(stems.contains(&"sapphire"));
        for (stem, body) in EMBEDDED_MATERIALS {
            assert!(
                !body.trim().is_empty(),
                "embedded material '{stem}' is empty"
            );
        }
    }

    #[test]
    fn crate_materials_match_repo_root_materials_byte_for_byte() {
        let crate_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("materials");
        let repo_dir = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../..")
            .join("materials");
        // In a packaged tarball (`cargo package`), repo_dir does not exist; in the workspace it must.
        if !repo_dir.exists() {
            return;
        }
        let read_dir_map = |dir: &Path| -> BTreeMap<String, Vec<u8>> {
            let mut map = BTreeMap::new();
            for entry in
                std::fs::read_dir(dir).unwrap_or_else(|e| panic!("read {}: {e}", dir.display()))
            {
                let path = entry.unwrap().path();
                if path.is_file() && path.extension().and_then(|s| s.to_str()) == Some("toml") {
                    let name = path.file_name().unwrap().to_str().unwrap().to_string();
                    let bytes = std::fs::read(&path).unwrap();
                    map.insert(name, bytes);
                }
            }
            map
        };
        let crate_map = read_dir_map(&crate_dir);
        let repo_map = read_dir_map(&repo_dir);
        let crate_keys: Vec<_> = crate_map.keys().collect();
        let repo_keys: Vec<_> = repo_map.keys().collect();
        assert_eq!(
            crate_keys, repo_keys,
            "crates/nyx-materials/materials/*.toml out of sync with materials/*.toml"
        );
        for (name, repo_bytes) in &repo_map {
            assert_eq!(
                crate_map.get(name).unwrap(),
                repo_bytes,
                "byte mismatch for materials/{name} vs crates/nyx-materials/materials/{name}"
            );
        }
    }
}
