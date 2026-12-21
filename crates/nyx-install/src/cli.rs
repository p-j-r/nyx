// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Zero-dependency CLI parser, interactive TTY fallback, and subcommand dispatcher shared by `nyx-setup` and `nyx-uninstall`.

use crate::bundle::PayloadSource;
use crate::connect_hook::ConnectPolicy;
use crate::manifest::InstallScope;
use crate::platform::windows::{evacuate_to_temp_and_relaunch, is_inside_dir, run_reap_final};
use crate::platform::{native_backend, HostPaths};
use crate::process::OsProcessInspector;
use crate::report::InstallReport;
use crate::tx::{
    exit_code_of, locate_manifest, run_doctor, run_install_or_upgrade, run_repair, run_status,
    run_uninstall, ExitError, TxOptions, TxProgress,
};
use crate::update::{check_latest_release, download_and_verify_update, UpdateCheck};
use anyhow::{bail, Result};
use std::io::{IsTerminal, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    Install,
    Upgrade,
    Update,
    CheckUpdate,
    Repair,
    Uninstall,
    Status,
    Doctor,
    ReapFinal,
}

#[derive(Clone, Debug)]
pub struct ParsedArgs {
    pub action: Option<Action>,
    pub tx: TxOptions,
    pub bundle: Option<PathBuf>,
    pub from_dir: Option<PathBuf>,
    pub from_app: Option<PathBuf>,
    pub check: bool,
    pub prerelease: bool,
    pub yes: bool,
    pub quiet: bool,
    pub json: bool,
    pub cli_only: bool,
    pub desktop_explicit: bool,
    pub wait_pid: Option<u32>,
    pub reap_root: Option<PathBuf>,
}

fn resolved_workspace_display(paths: &HostPaths) -> String {
    paths
        .documents_dir
        .as_ref()
        .map(|p| p.display().to_string())
        .unwrap_or_else(|| "your nyx workspace".to_string())
}

fn absolutize_rel_path(p: &Path) -> PathBuf {
    if !p.is_relative() {
        return p.to_path_buf();
    }
    std::fs::canonicalize(p).unwrap_or_else(|_| {
        std::env::current_dir()
            .map(|cwd| cwd.join(p))
            .unwrap_or_else(|_| p.to_path_buf())
    })
}

pub fn print_help(prog_name: &str) {
    let ws_display = resolved_workspace_display(&HostPaths::detect());
    println!(
        "{prog_name} {} — installer, updater, and uninstaller for nyx\n\n\
         Usage:\n\
           {prog_name} [install|upgrade|update|check-update|repair|uninstall|status|doctor] [OPTIONS]\n\n\
         Options:\n\
           --user                 Install for current user only (default)\n\
           --system               Install system-wide (requires Admin/root)\n\
           --prefix DIR           Install into custom directory DIR\n\
           --workspace DIR        Set per-user projects/runs workspace DIR (not valid with --system)\n\
           --compute-profile MODE Performance profile: interactive | balanced | dedicated\n\
           --no-calibrate         Skip the post-install memory bandwidth speed check\n\
           --bundle FILE          Install from .nyxpack or .zip bundle instead of embedded payload\n\
           --from-dir DIR         Install from unpacked distribution directory\n\
           --from-app APP         Install macOS app bundle from existing Nyx.app\n\
           --check                (update) Check for newer release without downloading or installing\n\
           --prerelease           (update/check-update) Include pre-release builds\n\
           --no-path              Do not modify user/system PATH\n\
           --no-desktop           Do not create Start Menu / desktop entry\n\
           --desktop              Force desktop entry creation on headless Linux\n\
           --desktop-shortcut     Also create a Desktop shortcut (Windows)\n\
           --no-file-assoc        Do not register .nyx / .nys / OpenWith file associations\n\
           --file-assoc           Register file associations (default: enabled)\n\
           --connect SPEC         AI hosts: detected (default) | all | none | id1,id2\n\
           --purge-cache          (uninstall) Also clear temp cache & solve_history.jsonl; never touches {ws_display}\n\
           --dry-run              Preview planned changes without writing anything\n\
           --force                Terminate running nyx processes / overwrite non-empty targets\n\
           --allow-root-user      Allow --user install when running as root on Unix\n\
           --cli                  Force terminal CLI/TTY mode (skip GUI wizard)\n\
           -y, --yes              Non-interactive confirmation\n\
           -q, --quiet            Minimal output\n\
           --json                 Emit machine-readable JSON on stdout\n\
           -V, --version          Print version and exit\n\
           -h, --help             Print this help message and exit",
        env!("CARGO_PKG_VERSION")
    );
}

pub fn parse_args(args: &[String]) -> Result<ParsedArgs> {
    let mut action: Option<Action> = None;
    let mut tx = TxOptions::default_user();
    let mut bundle = None;
    let mut from_dir = None;
    let mut from_app = None;
    let mut check = false;
    let mut prerelease = false;
    let mut yes = false;
    let mut quiet = false;
    let mut json = false;
    let mut cli_only = false;
    let mut wait_pid = None;
    let mut reap_root = None;

    let need_val = |i: usize, flag: &str| -> Result<String> {
        args.get(i + 1)
            .cloned()
            .ok_or_else(|| ExitError::new(2, format!("{flag} requires a value")).into())
    };

    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "install" if action.is_none() => action = Some(Action::Install),
            "upgrade" if action.is_none() => action = Some(Action::Upgrade),
            "update" if action.is_none() => action = Some(Action::Update),
            "check-update" if action.is_none() => action = Some(Action::CheckUpdate),
            "repair" if action.is_none() => action = Some(Action::Repair),
            "uninstall" | "remove" if action.is_none() => action = Some(Action::Uninstall),
            "status" if action.is_none() => action = Some(Action::Status),
            "doctor" if action.is_none() => action = Some(Action::Doctor),
            "--_reap-final" => action = Some(Action::ReapFinal),
            "--wait-pid" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| ExitError::new(2, "--wait-pid requires a pid"))?;
                wait_pid = Some(
                    v.parse()
                        .map_err(|_| ExitError::new(2, "--wait-pid must be a u32"))?,
                );
            }
            "--root" => {
                reap_root = Some(PathBuf::from(need_val(i, "--root")?));
                i += 1;
            }
            "--user" => tx.scope = InstallScope::User,
            "--system" => tx.scope = InstallScope::System,
            "--prefix" => {
                tx.prefix = Some(PathBuf::from(need_val(i, "--prefix")?));
                i += 1;
            }
            "--workspace" => {
                tx.workspace_dir = Some(PathBuf::from(need_val(i, "--workspace")?));
                i += 1;
            }
            "--compute-profile" => {
                let raw = need_val(i, "--compute-profile")?;
                let mode = nyx_store::compute::ComputeMode::parse_str(&raw).ok_or_else(|| {
                    ExitError::new(
                        2,
                        format!("invalid --compute-profile '{raw}' (expected interactive, balanced, or dedicated)"),
                    )
                })?;
                tx.compute_profile = Some(mode);
                i += 1;
            }
            "--no-calibrate" => tx.calibrate = false,
            "--bundle" => {
                bundle = Some(PathBuf::from(need_val(i, "--bundle")?));
                i += 1;
            }
            "--from-dir" => {
                from_dir = Some(PathBuf::from(need_val(i, "--from-dir")?));
                i += 1;
            }
            "--from-app" => {
                from_app = Some(PathBuf::from(need_val(i, "--from-app")?));
                i += 1;
            }
            "--check" => check = true,
            "--prerelease" => prerelease = true,
            "--no-path" => tx.add_path = false,
            "--no-desktop" => tx.desktop = false,
            "--desktop" => {
                tx.desktop = true;
                tx.desktop_explicit = true;
            }
            "--desktop-shortcut" => tx.desktop_shortcut = true,
            "--no-file-assoc" => tx.file_assoc = false,
            "--file-assoc" => tx.file_assoc = true,
            "--connect" => {
                tx.connect_policy = ConnectPolicy::parse(&need_val(i, "--connect")?);
                i += 1;
            }
            "--purge-cache" => tx.purge_cache = true,
            "--dry-run" => tx.dry_run = true,
            "--force" => tx.force = true,
            "--allow-root-user" => tx.allow_root_user = true,
            "--cli" => cli_only = true,
            "-y" | "--yes" => yes = true,
            "-q" | "--quiet" => quiet = true,
            "--json" => json = true,
            "--install" if action.is_none() => action = Some(Action::Install),
            "--uninstall" if action.is_none() => action = Some(Action::Uninstall),
            "--repair" if action.is_none() => action = Some(Action::Repair),
            other => {
                bail!(ExitError::new(
                    2,
                    format!("unknown argument '{other}' (run --help)")
                ));
            }
        }
        i += 1;
    }

    let desktop_explicit = tx.desktop_explicit;
    Ok(ParsedArgs {
        action,
        tx,
        bundle,
        from_dir,
        from_app,
        check,
        prerelease,
        yes,
        quiet,
        json,
        cli_only,
        desktop_explicit,
        wait_pid,
        reap_root,
    })
}

fn invoked_as_uninstaller(argv0: Option<&Path>) -> bool {
    argv0
        .and_then(|p| p.file_stem())
        .and_then(|s| s.to_str())
        .is_some_and(|s| s.to_ascii_lowercase().starts_with("nyx-uninstall"))
}

fn has_gui_display(paths: &HostPaths) -> bool {
    if cfg!(any(windows, target_os = "macos")) {
        true
    } else {
        paths.display.is_some() || paths.wayland_display.is_some()
    }
}

pub fn format_human_report_summary(
    r: &InstallReport,
    os: crate::manifest::TargetOs,
    paths: &HostPaths,
    workspace_override: Option<&Path>,
) -> String {
    let mut out = format!(
        "nyx {} {}: {} ({})\n",
        r.action,
        if r.dry_run { "preview" } else { "complete" },
        r.install_root,
        r.nyx_version.as_deref().unwrap_or("unknown")
    );
    if !r.install_root.is_empty() && r.action != "uninstall" {
        let summary = crate::platform::compute_install_summary_paths(
            os,
            Path::new(&r.install_root),
            r.scope,
            paths,
            workspace_override,
        );
        out.push_str(&format!(
            "  executable:      {}\n",
            summary.executable.display()
        ));
        out.push_str(&format!(
            "  materials (lib): {}\n",
            summary.bundled_materials.display()
        ));
        if let Some(ref ws_mat) = summary.workspace_materials {
            out.push_str(&format!("  materials (ws):  {}\n", ws_mat.display()));
        }
    }
    if r.files_written > 0 {
        out.push_str(&format!("  files installed: {}\n", r.files_written));
    }
    if r.files_removed > 0 {
        out.push_str(&format!("  files removed:   {}\n", r.files_removed));
    }
    if r.path_updated {
        out.push_str("  PATH updated:    yes\n");
    }
    if r.desktop_updated {
        out.push_str("  desktop entries: updated\n");
    }
    if r.file_assoc_updated {
        out.push_str("  file assocs:     updated\n");
    }
    for h in &r.ai_hosts {
        out.push_str(&format!(
            "  AI host {:<15} {} ({})\n",
            h.id, h.action, h.status
        ));
    }
    for c in &r.doctor_checks {
        out.push_str(&format!(
            "  check {:<20} [{}] {}\n",
            c.name, c.status, c.detail
        ));
    }
    for n in &r.next_steps {
        out.push_str(&format!("next: {n}\n"));
    }
    out
}

fn print_human_report(
    r: &InstallReport,
    os: crate::manifest::TargetOs,
    paths: &HostPaths,
    workspace_override: Option<&Path>,
    quiet: bool,
) {
    if quiet {
        return;
    }
    print!(
        "{}",
        format_human_report_summary(r, os, paths, workspace_override)
    );
    for w in &r.warnings {
        eprintln!("warning: {w}");
    }
}

fn print_check_update(info: &UpdateCheck, json: bool, quiet: bool) {
    if json {
        let payload = serde_json::json!({
            "current": info.current,
            "latest": info.latest,
            "update_available": info.update_available,
            "release_url": info.release_url,
            "asset": info.asset_name,
        });
        println!(
            "{}",
            serde_json::to_string_pretty(&payload).unwrap_or_default()
        );
        return;
    }
    if quiet {
        return;
    }
    if info.update_available {
        println!("update available: nyx {} -> {}", info.current, info.latest);
        println!("  release: {}", info.release_url);
        println!("  asset:   {}", info.asset_name);
        println!("next: run `nyx-setup update` to download and install");
    } else {
        println!(
            "nyx {} is up to date (latest: {})",
            info.current, info.latest
        );
    }
}

fn confirm_tty(prompt: &str) -> bool {
    if !std::io::stdin().is_terminal() || !std::io::stdout().is_terminal() {
        return false;
    }
    print!("{prompt} [Y/n] ");
    let _ = std::io::stdout().flush();
    let mut line = String::new();
    if std::io::stdin().read_line(&mut line).is_err() {
        return false;
    }
    let ans = line.trim().to_ascii_lowercase();
    ans.is_empty() || ans == "y" || ans == "yes"
}

pub fn entry() -> i32 {
    let backend = native_backend();
    backend.harden_process();

    let raw_args: Vec<String> = std::env::args()
        .skip(1)
        .filter(|a| !a.starts_with("-psn_"))
        .collect();
    let argv0 = std::env::args().next().map(PathBuf::from);
    let prog_name = argv0
        .as_deref()
        .and_then(|p| p.file_name())
        .and_then(|n| n.to_str())
        .unwrap_or("nyx-setup");

    if matches!(
        raw_args.first().map(String::as_str),
        Some("--version" | "-V")
    ) {
        println!("{prog_name} {}", env!("CARGO_PKG_VERSION"));
        return 0;
    }
    if matches!(raw_args.first().map(String::as_str), Some("--help" | "-h")) {
        print_help(prog_name);
        return 0;
    }

    let mut parsed = match parse_args(&raw_args) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("{prog_name}: {e}");
            return exit_code_of(&e);
        }
    };

    if let Some(ref p) = parsed.bundle {
        parsed.bundle = Some(absolutize_rel_path(p));
    }
    if let Some(ref p) = parsed.from_dir {
        parsed.from_dir = Some(absolutize_rel_path(p));
    }
    if let Some(ref p) = parsed.from_app {
        parsed.from_app = Some(absolutize_rel_path(p));
    }

    if parsed.action == Some(Action::ReapFinal) {
        let Some(pid) = parsed.wait_pid else {
            eprintln!("--_reap-final requires --wait-pid");
            return 2;
        };
        let Some(root) = parsed.reap_root else {
            eprintln!("--_reap-final requires --root");
            return 2;
        };
        if let Err(e) = run_reap_final(pid, &root) {
            eprintln!("{e}");
            return 1;
        }
        return 0;
    }

    let paths = HostPaths::detect();
    let current_exe = std::env::current_exe().unwrap_or_default();

    let source = match PayloadSource::detect(
        &current_exe,
        parsed.bundle.as_deref(),
        parsed.from_dir.as_deref(),
        parsed.from_app.as_deref(),
    ) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("{prog_name}: {e}");
            return exit_code_of(&e);
        }
    };

    let uninstaller_mode = invoked_as_uninstaller(argv0.as_deref());
    let resolved_action = match parsed.action {
        Some(a) => a,
        None if uninstaller_mode => Action::Uninstall,
        None if source.is_some() => Action::Install,
        None => {
            print_help(prog_name);
            return 0;
        }
    };

    // Launch GUI wizard when compiled with `--features gui` and invoked interactively with display available.
    #[cfg(feature = "gui")]
    {
        let headless_flags =
            parsed.cli_only || parsed.yes || parsed.quiet || parsed.json || parsed.tx.dry_run;
        let interactive_action = matches!(
            resolved_action,
            Action::Install | Action::Upgrade | Action::Uninstall | Action::Repair
        );
        if !headless_flags && interactive_action && has_gui_display(&paths) {
            // Mode A on Windows: if launched as GUI from inside the installed root, evacuate to %TEMP% first!
            if cfg!(windows)
                && matches!(resolved_action, Action::Uninstall | Action::Repair)
                && locate_manifest(
                    parsed.tx.prefix.as_deref(),
                    Some(&current_exe),
                    backend.as_ref(),
                    parsed.tx.effective_scope(),
                    &paths,
                )
                .is_some_and(|(_, m)| is_inside_dir(&current_exe, Path::new(&m.install_root)))
            {
                match evacuate_to_temp_and_relaunch(&current_exe, &raw_args) {
                    Ok(true) => return 0,
                    Ok(false) => {}
                    Err(e) => {
                        eprintln!("{prog_name}: failed to evacuate uninstaller to TEMP: {e}");
                        return 1;
                    }
                }
            }
            if let Err(e) = crate::gui::run_wizard(resolved_action, parsed, source) {
                eprintln!("{prog_name}: GUI error: {e}");
                return 1;
            }
            return 0;
        }
    }
    let _ = (has_gui_display(&paths), evacuate_to_temp_and_relaunch);

    if matches!(
        resolved_action,
        Action::Install | Action::Upgrade | Action::Update
    ) && parsed.tx.compute_profile.is_none()
    {
        let cfg_env = paths.workspace_config_env(backend.os());
        if nyx_store::compute::read_compute_preferences_with(&cfg_env).is_none() {
            let non_interactive = !std::io::stdin().is_terminal()
                || parsed.cli_only
                || parsed.yes
                || parsed.quiet
                || parsed.json;
            parsed.tx.compute_profile = Some(default_cli_compute_profile(non_interactive));
        }
    }

    let inspector = OsProcessInspector;
    let mut progress_printer = |p: TxProgress| {
        if !parsed.quiet && !parsed.json {
            println!("[{}/{}] {}", p.phase, p.total_phases, p.message);
        }
    };

    if resolved_action == Action::CheckUpdate || (resolved_action == Action::Update && parsed.check)
    {
        let current_version = locate_manifest(
            parsed.tx.prefix.as_deref(),
            Some(&current_exe),
            backend.as_ref(),
            parsed.tx.effective_scope(),
            &paths,
        )
        .map(|(_, m)| m.nyx_version)
        .unwrap_or_else(|| env!("CARGO_PKG_VERSION").to_string());
        return match check_latest_release(&current_version, parsed.prerelease) {
            Ok(info) => {
                print_check_update(&info, parsed.json, parsed.quiet);
                0
            }
            Err(e) => {
                let code = exit_code_of(&e);
                if parsed.json {
                    let payload = serde_json::json!({
                        "ok": false,
                        "error": e.to_string(),
                    });
                    println!(
                        "{}",
                        serde_json::to_string_pretty(&payload).unwrap_or_default()
                    );
                } else {
                    eprintln!("{prog_name}: error: {e}");
                }
                code
            }
        };
    }

    let result: Result<InstallReport> = match resolved_action {
        Action::Update => {
            let current_version = locate_manifest(
                parsed.tx.prefix.as_deref(),
                Some(&current_exe),
                backend.as_ref(),
                parsed.tx.effective_scope(),
                &paths,
            )
            .map(|(_, m)| m.nyx_version)
            .unwrap_or_else(|| env!("CARGO_PKG_VERSION").to_string());
            let info = match check_latest_release(&current_version, parsed.prerelease) {
                Ok(info) => info,
                Err(e) => {
                    let code = exit_code_of(&e);
                    if parsed.json {
                        let mut err_report = InstallReport::new(
                            "upgrade",
                            parsed.tx.effective_scope(),
                            parsed
                                .tx
                                .prefix
                                .as_ref()
                                .map(|p| p.display().to_string())
                                .unwrap_or_default(),
                            parsed.tx.dry_run,
                        );
                        err_report.ok = false;
                        err_report.errors.push(e.to_string());
                        println!(
                            "{}",
                            serde_json::to_string_pretty(&err_report).unwrap_or_default()
                        );
                    } else {
                        eprintln!("{prog_name}: error: {e}");
                    }
                    return code;
                }
            };
            if !info.update_available {
                if !parsed.json {
                    if !parsed.quiet {
                        println!(
                            "nyx {} is already up to date (latest: {})",
                            info.current, info.latest
                        );
                    }
                    return 0;
                }
                let root = parsed
                    .tx
                    .prefix
                    .as_ref()
                    .map(|p| p.display().to_string())
                    .or_else(|| {
                        backend
                            .default_install_root(parsed.tx.effective_scope(), &paths)
                            .ok()
                            .map(|p| p.display().to_string())
                    })
                    .unwrap_or_default();
                let mut r = InstallReport::new(
                    "upgrade",
                    parsed.tx.effective_scope(),
                    root,
                    parsed.tx.dry_run,
                );
                r.nyx_version = Some(info.current.clone());
                r.previous_version = Some(info.current);
                r.next_steps.push("nyx is already up to date".into());
                Ok(r)
            } else {
                if !parsed.yes
                    && !parsed.tx.dry_run
                    && !confirm_tty(&format!("Update nyx {} -> {}?", info.current, info.latest))
                {
                    eprintln!("{prog_name}: aborted (pass --yes for non-interactive update)");
                    return 2;
                }
                if parsed.tx.dry_run {
                    let root = parsed
                        .tx
                        .prefix
                        .as_ref()
                        .map(|p| p.display().to_string())
                        .or_else(|| {
                            backend
                                .default_install_root(parsed.tx.effective_scope(), &paths)
                                .ok()
                                .map(|p| p.display().to_string())
                        })
                        .unwrap_or_default();
                    let mut r =
                        InstallReport::new("upgrade", parsed.tx.effective_scope(), root, true);
                    r.nyx_version = Some(info.latest.clone());
                    r.previous_version = Some(info.current);
                    r.next_steps
                        .push(format!("would download and verify {}", info.asset_name));
                    Ok(r)
                } else {
                    if !parsed.quiet && !parsed.json {
                        println!("Downloading nyx {} ({})...", info.latest, info.asset_name);
                    }
                    match download_and_verify_update(&info) {
                        Ok(verified) => {
                            if !parsed.quiet && !parsed.json {
                                println!("Verified SHA-256: {}", verified.sha256);
                            }
                            if cfg!(windows)
                                && locate_manifest(
                                    parsed.tx.prefix.as_deref(),
                                    Some(&current_exe),
                                    backend.as_ref(),
                                    parsed.tx.effective_scope(),
                                    &paths,
                                )
                                .is_some_and(|(_, m)| {
                                    is_inside_dir(&current_exe, Path::new(&m.install_root))
                                })
                            {
                                // Evacuate to %TEMP% and re-exec with `--bundle <verified.zip>` so
                                // Windows doesn't hold the running nyx-setup/nyx-uninstall locked
                                // while upgrading binaries in place.
                                let zip_keep = std::env::temp_dir().join(format!(
                                    "nyx-update-{}-{}.zip",
                                    info.latest,
                                    std::process::id()
                                ));
                                let _ = std::fs::copy(verified.path(), &zip_keep);
                                let mut relaunch_args = vec![
                                    "upgrade".to_string(),
                                    "--bundle".to_string(),
                                    zip_keep.display().to_string(),
                                    "--yes".to_string(),
                                ];
                                if let Some(ref p) = parsed.tx.prefix {
                                    relaunch_args.push("--prefix".to_string());
                                    relaunch_args.push(p.display().to_string());
                                }
                                if parsed.tx.scope == InstallScope::System {
                                    relaunch_args.push("--system".to_string());
                                }
                                if parsed.quiet {
                                    relaunch_args.push("--quiet".to_string());
                                }
                                if parsed.json {
                                    relaunch_args.push("--json".to_string());
                                }
                                match evacuate_to_temp_and_relaunch(&current_exe, &relaunch_args) {
                                    Ok(true) => return 0,
                                    Ok(false) => {
                                        let _ = std::fs::remove_file(&zip_keep);
                                    }
                                    Err(e) => {
                                        let _ = std::fs::remove_file(&zip_keep);
                                        return {
                                            eprintln!("{prog_name}: failed to evacuate updater to TEMP: {e}");
                                            1
                                        };
                                    }
                                }
                            }
                            let zip_source = PayloadSource::Zip {
                                path: verified.path().to_path_buf(),
                            };
                            run_install_or_upgrade(
                                "upgrade",
                                &zip_source,
                                &parsed.tx,
                                backend.as_ref(),
                                &inspector,
                                &paths,
                                &mut progress_printer,
                            )
                        }
                        Err(e) => Err(e),
                    }
                }
            }
        }
        Action::CheckUpdate => unreachable!(),
        Action::Install | Action::Upgrade => {
            let Some(ref src) = source else {
                eprintln!("{prog_name}: no embedded payload or --bundle / --from-dir / --from-app source found");
                return 2;
            };
            if !parsed.yes && !parsed.tx.dry_run {
                let target_preview = match parsed.tx.prefix.clone() {
                    Some(p) => p,
                    None => match backend.default_install_root(parsed.tx.effective_scope(), &paths)
                    {
                        Ok(p) => p,
                        Err(e) => {
                            eprintln!("{prog_name}: error: {e}");
                            return exit_code_of(&e);
                        }
                    },
                };
                if !confirm_tty(&format!("Install nyx into {}?", target_preview.display())) {
                    eprintln!("{prog_name}: aborted (pass --yes for non-interactive install)");
                    return 2;
                }
            }
            let act_str = if resolved_action == Action::Upgrade {
                "upgrade"
            } else {
                "install"
            };
            run_install_or_upgrade(
                act_str,
                src,
                &parsed.tx,
                backend.as_ref(),
                &inspector,
                &paths,
                &mut progress_printer,
            )
        }
        Action::Repair => {
            let Some(ref src) = source else {
                eprintln!("{prog_name}: repair requires an embedded payload or --bundle / --from-dir / --from-app");
                return 2;
            };
            if !parsed.yes && !parsed.tx.dry_run && !confirm_tty("Repair nyx installation?") {
                eprintln!("{prog_name}: aborted (pass --yes for non-interactive repair)");
                return 2;
            }
            run_repair(
                src,
                &parsed.tx,
                backend.as_ref(),
                &inspector,
                &paths,
                &mut progress_printer,
            )
        }
        Action::Uninstall => {
            if !parsed.yes
                && !parsed.tx.dry_run
                && !confirm_tty(&format!(
                    "Uninstall nyx? (Your projects in {} will NOT be deleted)",
                    resolved_workspace_display(&paths)
                ))
            {
                eprintln!("{prog_name}: aborted (pass --yes for non-interactive uninstall)");
                return 2;
            }
            run_uninstall(
                &parsed.tx,
                backend.as_ref(),
                &inspector,
                &paths,
                &mut progress_printer,
            )
        }
        Action::Status => run_status(&parsed.tx, backend.as_ref(), &paths),
        Action::Doctor => run_doctor(&parsed.tx, backend.as_ref(), &paths),
        Action::ReapFinal => unreachable!(),
    };

    match result {
        Ok(report) => {
            if parsed.json {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&report).unwrap_or_default()
                );
            } else {
                print_human_report(
                    &report,
                    backend.os(),
                    &paths,
                    parsed.tx.workspace_dir.as_deref(),
                    parsed.quiet,
                );
                if resolved_action == Action::Status && !parsed.quiet {
                    println!("  workspace:       {}", resolved_workspace_display(&paths));
                    let cfg_env = paths.workspace_config_env(backend.os());
                    let hw = nyx_store::hardware::probe_hardware();
                    let prefs = nyx_store::compute::read_compute_preferences_with(&cfg_env);
                    let env = nyx_store::compute::ComputeEnvOverrides::detect();
                    let plan = nyx_store::compute::derive_compute_plan(&hw, prefs.as_ref(), &env);
                    println!(
                        "  hardware:        {}",
                        nyx_store::hardware::format_hardware_summary(&hw)
                    );
                    println!(
                        "  compute profile: {} (up to {} parallel solves, {} threads solo, {} per slot)",
                        plan.mode.label(),
                        plan.max_concurrent_solves,
                        plan.single_job_threads,
                        plan.slot_threads,
                    );
                    let env_vars: Vec<String> = plan
                        .active_overrides
                        .iter()
                        .filter(|o| !o.source.starts_with("Settings"))
                        .map(|o| format!("{}={}", o.source, o.value))
                        .collect();
                    if !env_vars.is_empty() {
                        println!("  env overrides:   {}", env_vars.join(", "));
                    }
                    let all = crate::discovery::discover_all_installations(
                        parsed.tx.prefix.as_deref(),
                        Some(&current_exe),
                        backend.as_ref(),
                        &paths,
                    );
                    if all.len() > 1 || (!report.ok && !all.is_empty()) {
                        println!("Other detected installations:");
                        for inst in &all {
                            let scope_label = match inst.scope {
                                InstallScope::User => "user",
                                InstallScope::System => "system",
                                InstallScope::Custom => "custom",
                            };
                            let ver_label = inst.version.as_deref().unwrap_or("unmanifested");
                            let root_str = inst.install_root.display().to_string();
                            if root_str != report.install_root || !report.ok {
                                println!("  - [{scope_label}] {root_str} ({ver_label})");
                            }
                        }
                    }
                }
            }
            if report.ok {
                0
            } else {
                1
            }
        }
        Err(e) => {
            let code = exit_code_of(&e);
            if parsed.json {
                let mut err_report = InstallReport::new(
                    match resolved_action {
                        Action::Install => "install",
                        Action::Upgrade | Action::Update | Action::CheckUpdate => "upgrade",
                        Action::Repair => "repair",
                        Action::Uninstall => "uninstall",
                        Action::Status => "status",
                        Action::Doctor => "doctor",
                        Action::ReapFinal => "uninstall",
                    },
                    parsed.tx.effective_scope(),
                    parsed
                        .tx
                        .prefix
                        .as_ref()
                        .map(|p| p.display().to_string())
                        .unwrap_or_default(),
                    parsed.tx.dry_run,
                );
                err_report.ok = false;
                err_report.errors.push(e.to_string());
                println!(
                    "{}",
                    serde_json::to_string_pretty(&err_report).unwrap_or_default()
                );
            } else {
                eprintln!("{prog_name}: error: {e}");
            }
            code
        }
    }
}

fn default_cli_compute_profile(non_interactive: bool) -> nyx_store::compute::ComputeMode {
    if non_interactive {
        nyx_store::compute::ComputeMode::Dedicated
    } else {
        nyx_store::compute::ComputeMode::Balanced
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_args_supports_workspace_flag() {
        let args = vec![
            "install".to_string(),
            "--workspace".to_string(),
            "D:/research/nyx-ws".to_string(),
            "--yes".to_string(),
        ];
        let parsed = parse_args(&args).expect("parse --workspace");
        assert_eq!(parsed.action, Some(Action::Install));
        assert_eq!(
            parsed.tx.workspace_dir,
            Some(PathBuf::from("D:/research/nyx-ws"))
        );
        assert!(parsed.yes);
    }

    #[test]
    fn parse_args_handles_compute_profile_and_no_calibrate() {
        let parsed = parse_args(&[
            "install".into(),
            "--compute-profile".into(),
            "interactive".into(),
            "--no-calibrate".into(),
        ])
        .expect("parse compute flags");
        assert_eq!(
            parsed.tx.compute_profile,
            Some(nyx_store::compute::ComputeMode::Interactive)
        );
        assert!(!parsed.tx.calibrate);

        let err = parse_args(&[
            "install".into(),
            "--compute-profile".into(),
            "turbo_ultra".into(),
        ])
        .unwrap_err();
        assert_eq!(exit_code_of(&err), 2);
        assert_eq!(
            default_cli_compute_profile(true),
            nyx_store::compute::ComputeMode::Dedicated
        );
        assert_eq!(
            default_cli_compute_profile(false),
            nyx_store::compute::ComputeMode::Balanced
        );
    }
}
