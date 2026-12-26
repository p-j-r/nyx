use std::fs;
use std::path::Path;

const SCANNED_EXTENSIONS: &[&str] = &[
    "json", "scss", "css", "md", "html", "js", "toml", "svg", "txt",
];

const SKIP_DIRS: &[&str] = &["public", "target", ".git", ".jj", ".wot-ws", "node_modules"];

/// Rejects local machine / agent-brain filesystem paths accidentally committed to website sources.
const LEAKED_PATH_PATTERNS: &[&str] = &[
    "file:///",
    "c:\\users\\",
    "c:/users/",
    "/users/",
    "/home/",
    ".gemini/antigravity/brain",
];

pub fn contains_local_path_leak(text: &str) -> Option<&'static str> {
    let lower = text.to_ascii_lowercase();
    LEAKED_PATH_PATTERNS.iter().copied().find(|pat| {
        if *pat == "/users/" {
            // Only flag absolute Unix home paths like `/Users/alice`, not URL paths such as `/users/guide`.
            lower.contains("`/users/")
                || lower.contains("(/users/")
                || lower.contains(" \"/users/")
                || lower.starts_with("/users/")
        } else if *pat == "/home/" {
            lower.contains("`/home/")
                || lower.contains("(/home/")
                || lower.contains(" \"/home/")
                || lower.starts_with("/home/")
        } else {
            lower.contains(pat)
        }
    })
}

/// Scans all generated and authored site files under `root` for local machine path leaks.
/// Skips `public/` and `target/` build directories.
pub fn scan_website_tree(root: &Path) -> Result<usize, String> {
    let mut violations = Vec::new();
    let mut scanned = 0usize;
    scan_dir_recursive(root, &mut scanned, &mut violations)?;
    if !violations.is_empty() {
        for v in &violations {
            eprintln!("HYGIENE VIOLATION: {v}");
        }
        return Err(format!(
            "website hygiene gate failed with {} match(es) across {} scanned files",
            violations.len(),
            scanned
        ));
    }
    Ok(scanned)
}

fn scan_dir_recursive(
    dir: &Path,
    scanned: &mut usize,
    violations: &mut Vec<String>,
) -> Result<(), String> {
    let entries = fs::read_dir(dir)
        .map_err(|e| format!("failed to read directory {}: {e}", dir.display()))?;
    let mut paths: Vec<_> = entries.filter_map(Result::ok).map(|e| e.path()).collect();
    paths.sort();

    for path in paths {
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default();
        if path.is_dir() {
            if SKIP_DIRS.contains(&name) {
                continue;
            }
            scan_dir_recursive(&path, scanned, violations)?;
            continue;
        }
        let ext = path
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase)
            .unwrap_or_default();
        if !SCANNED_EXTENSIONS.contains(&ext.as_str()) {
            continue;
        }
        *scanned += 1;
        let bytes =
            fs::read(&path).map_err(|e| format!("failed to read {}: {e}", path.display()))?;
        let content = String::from_utf8_lossy(&bytes);
        for (idx, line) in content.lines().enumerate() {
            if let Some(pat) = contains_local_path_leak(line) {
                violations.push(format!("{}:{}: matched '{}'", path.display(), idx + 1, pat));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn allows_clean_docs_and_flags_local_paths() {
        assert_eq!(
            contains_local_path_leak("isosurface3d mesh_build silicon"),
            None
        );
        assert_eq!(
            contains_local_path_leak("Single-crystal sapphire and tantalum"),
            None
        );
        assert!(contains_local_path_leak("see file:///C:/Users/alice/notes.md").is_some());
        assert!(contains_local_path_leak(r"path = C:\Users\alice\repo").is_some());
        assert!(contains_local_path_leak("open `/home/alice/project`").is_some());
    }

    #[test]
    fn skips_wot_ws_metadata_dir() {
        let dir = std::env::temp_dir().join(format!("nyx-site-prep-wot-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(dir.join(".wot-ws")).unwrap();
        fs::write(
            dir.join(".wot-ws/shim-state.json"),
            r#"{"short_rev":"abcd1234","author_email":"file:///C:/Users/alice/repo"}"#,
        )
        .unwrap();
        fs::write(dir.join("index.md"), "# clean page\n").unwrap();

        let scanned = scan_website_tree(&dir).expect("clean tree skipping .wot-ws");
        assert_eq!(scanned, 1);

        let _ = fs::remove_dir_all(&dir);
    }
}
