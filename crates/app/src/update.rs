// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Quiet, privacy-minimal update checker against GitHub Releases (`p-j-r/nyx`).
//!
//! Uses only the pinned OS `curl` binary over HTTPS with strict timeouts and size limits,
//! sends zero cookies or telemetry, never opens a modal on startup, and skips automatically
//! in test, headless, script, offline (`NYX_OFFLINE` / `NYX_NO_UPDATE_CHECK`), or once-daily
//! throttled runs.

use eframe::egui;
use std::cmp::Ordering;
use std::fmt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::mpsc::{self, Receiver, TryRecvError};
use std::time::{SystemTime, UNIX_EPOCH};

/// GitHub Releases latest endpoint (strictly HTTPS, zero telemetry).
pub const RELEASES_API_URL: &str = "https://api.github.com/repos/p-j-r/nyx/releases/latest";
/// Fallback browser URL for release notes when `html_url` is absent or unexpected.
pub const RELEASES_HTML_URL: &str = "https://github.com/p-j-r/nyx/releases/latest";
/// Download / install guide page opened when in-app self-update cannot find a sibling installer.
pub const INSTALL_HTML_URL: &str = "https://nyxart.org/install/";
/// Minimum interval between automatic background update checks (24 hours).
pub const CHECK_INTERVAL_SECS: u64 = 86_400;

/// Parsed Semantic Version (`major.minor.patch[-prerelease]`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SemVer {
    pub major: u64,
    pub minor: u64,
    pub patch: u64,
    pub pre: Option<String>,
}

impl SemVer {
    /// Parses tags such as `"0.3.0"`, `"v0.3.1"`, `"v0.4.0-rc.1"`, or `"0.3.0-beta.2+build.9"`.
    pub fn parse(raw: &str) -> Option<Self> {
        let s = raw.trim();
        let s = s
            .strip_prefix('v')
            .or_else(|| s.strip_prefix('V'))
            .unwrap_or(s);
        // Strip optional SemVer build metadata (`+...`)
        let without_build = s.split('+').next()?;
        let (core, pre) = match without_build.split_once('-') {
            Some((c, p)) => {
                if p.is_empty() || p.split('.').any(|id| id.is_empty()) {
                    return None;
                }
                (c, Some(p.to_string()))
            }
            None => (without_build, None),
        };
        let mut parts = core.split('.');
        let major = parse_numeric_part(parts.next()?)?;
        let minor = parse_numeric_part(parts.next()?)?;
        let patch = parse_numeric_part(parts.next()?)?;
        if parts.next().is_some() {
            return None;
        }
        Some(Self {
            major,
            minor,
            patch,
            pre,
        })
    }
}

fn parse_numeric_part(s: &str) -> Option<u64> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse::<u64>().ok()
}

fn cmp_prerelease_id(a: &str, b: &str) -> Ordering {
    match (parse_numeric_part(a), parse_numeric_part(b)) {
        (Some(na), Some(nb)) => na.cmp(&nb),
        (Some(_), None) => Ordering::Less,
        (None, Some(_)) => Ordering::Greater,
        (None, None) => a.cmp(b),
    }
}

impl Ord for SemVer {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.major, self.minor, self.patch)
            .cmp(&(other.major, other.minor, other.patch))
            .then_with(|| match (&self.pre, &other.pre) {
                (None, None) => Ordering::Equal,
                (None, Some(_)) => Ordering::Greater,
                (Some(_), None) => Ordering::Less,
                (Some(a), Some(b)) => {
                    let mut ia = a.split('.');
                    let mut ib = b.split('.');
                    loop {
                        match (ia.next(), ib.next()) {
                            (Some(xa), Some(xb)) => {
                                let ord = cmp_prerelease_id(xa, xb);
                                if ord != Ordering::Equal {
                                    return ord;
                                }
                            }
                            (None, Some(_)) => return Ordering::Less,
                            (Some(_), None) => return Ordering::Greater,
                            (None, None) => return Ordering::Equal,
                        }
                    }
                }
            })
    }
}

impl PartialOrd for SemVer {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for SemVer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}.{}.{}", self.major, self.minor, self.patch)?;
        if let Some(pre) = &self.pre {
            write!(f, "-{pre}")?;
        }
        Ok(())
    }
}

/// Metadata for a newer release advertised by GitHub Releases.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReleaseInfo {
    pub tag: String,
    pub version: SemVer,
    pub html_url: String,
    pub published_at: Option<String>,
}

/// Lifecycle state of the non-intrusive update checker.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub enum UpdateStatus {
    #[default]
    Idle,
    Checking,
    UpToDate,
    Available(ReleaseInfo),
    Failed(String),
}

struct CheckOutcome {
    status: UpdateStatus,
    checked_at_secs: u64,
}

/// Non-blocking update checker owned by `App`.
#[derive(Default)]
pub struct UpdateChecker {
    pub status: UpdateStatus,
    /// When true, the top-bar update pill stays hidden for the rest of this session.
    pub dismissed: bool,
    /// Feedback note shown in Settings / About after clicking "Install update".
    pub install_note: Option<String>,
    auto_started: bool,
    rx: Option<Receiver<CheckOutcome>>,
}

impl UpdateChecker {
    /// Returns the release info if an update is available and has not been dismissed this session.
    pub fn visible_pill(&self) -> Option<&ReleaseInfo> {
        if self.dismissed {
            return None;
        }
        match &self.status {
            UpdateStatus::Available(rel) => Some(rel),
            _ => None,
        }
    }

    /// Starts the once-daily automatic check when enabled and not suppressed by mode or environment.
    pub fn start_auto_check(
        &mut self,
        check_updates: bool,
        last_check_secs: Option<u64>,
        headless_or_script: bool,
        ctx: egui::Context,
    ) {
        if self.auto_started {
            return;
        }
        self.auto_started = true;
        if !should_auto_check(
            check_updates,
            last_check_secs,
            current_unix_secs(),
            headless_or_script,
        ) {
            return;
        }
        self.start_check(ctx);
    }

    /// Starts a manual or automatic update check on a detached background thread.
    pub fn start_check(&mut self, ctx: egui::Context) {
        if matches!(self.status, UpdateStatus::Checking) {
            return;
        }
        self.install_note = None;
        if env_disabled() {
            self.status = UpdateStatus::Failed(
                "Update checks are disabled by NYX_OFFLINE or NYX_NO_UPDATE_CHECK.".into(),
            );
            return;
        }
        let (tx, rx) = mpsc::channel();
        self.rx = Some(rx);
        self.status = UpdateStatus::Checking;
        self.dismissed = false;
        let current = env!("CARGO_PKG_VERSION").to_string();
        std::thread::spawn(move || {
            let status = fetch_latest_release(&current);
            let outcome = CheckOutcome {
                status,
                checked_at_secs: current_unix_secs(),
            };
            let _ = tx.send(outcome);
            ctx.request_repaint();
        });
    }

    /// Non-blocking poll called from `App::poll`. Returns `Some(checked_at_secs)` when a check completes.
    pub fn poll(&mut self) -> Option<u64> {
        let rx = self.rx.as_ref()?;
        match rx.try_recv() {
            Ok(outcome) => {
                self.rx = None;
                self.status = outcome.status;
                Some(outcome.checked_at_secs)
            }
            Err(TryRecvError::Empty) => None,
            Err(TryRecvError::Disconnected) => {
                self.rx = None;
                if matches!(self.status, UpdateStatus::Checking) {
                    self.status = UpdateStatus::Failed("Update check ended unexpectedly.".into());
                }
                None
            }
        }
    }
}

fn env_truthy(name: &str) -> bool {
    std::env::var(name)
        .map(|v| {
            matches!(
                v.trim().to_ascii_lowercase().as_str(),
                "1" | "true" | "yes" | "on"
            )
        })
        .unwrap_or(false)
}

/// Returns true when `NYX_OFFLINE` or `NYX_NO_UPDATE_CHECK` disables update network checks.
pub fn env_disabled() -> bool {
    env_truthy("NYX_OFFLINE") || env_truthy("NYX_NO_UPDATE_CHECK")
}

/// Pure eligibility rule for automatic background update checks.
pub fn should_auto_check(
    check_updates: bool,
    last_check_secs: Option<u64>,
    now_secs: u64,
    headless_or_script: bool,
) -> bool {
    should_auto_check_inner(
        cfg!(test),
        env_disabled(),
        check_updates,
        last_check_secs,
        now_secs,
        headless_or_script,
    )
}

fn should_auto_check_inner(
    is_test: bool,
    env_off: bool,
    check_updates: bool,
    last_check_secs: Option<u64>,
    now_secs: u64,
    headless_or_script: bool,
) -> bool {
    if is_test || env_off || headless_or_script || !check_updates {
        return false;
    }
    if let Some(prev) = last_check_secs {
        if now_secs.saturating_sub(prev) < CHECK_INTERVAL_SECS {
            return false;
        }
    }
    true
}

fn current_unix_secs() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

/// Returns the pinned system `curl` path (`%SystemRoot%\System32\curl.exe` on Windows, `/usr/bin/curl` on Unix).
pub fn pinned_curl_path() -> PathBuf {
    #[cfg(windows)]
    {
        let root = std::env::var_os("SystemRoot")
            .filter(|v| !v.is_empty())
            .map(PathBuf::from)
            .unwrap_or_else(|| PathBuf::from(r"C:\Windows"));
        root.join("System32").join("curl.exe")
    }
    #[cfg(not(windows))]
    {
        PathBuf::from("/usr/bin/curl")
    }
}

fn fetch_latest_release(current_version: &str) -> UpdateStatus {
    let curl = pinned_curl_path();
    if !curl.is_file() {
        return UpdateStatus::Failed(format!("System curl not found at {}", curl.display()));
    }
    let ua = format!("User-Agent: nyx/{current_version}");
    let mut cmd = Command::new(&curl);
    cmd.args([
        "--proto",
        "=https",
        "--proto-redir",
        "=https",
        "--max-time",
        "8",
        "--max-filesize",
        "262144",
        "--silent",
        "--fail",
        "-H",
        "Accept: application/vnd.github+json",
        "-H",
        &ua,
        RELEASES_API_URL,
    ])
    .stdin(Stdio::null())
    .stdout(Stdio::piped())
    .stderr(Stdio::piped());

    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        cmd.creation_flags(CREATE_NO_WINDOW);
    }

    let output = match cmd.output() {
        Ok(o) => o,
        Err(e) => return UpdateStatus::Failed(format!("Could not run system curl: {e}")),
    };
    if !output.status.success() {
        return UpdateStatus::Failed(
            "Could not reach GitHub Releases (offline or rate-limited).".into(),
        );
    }
    if output.stdout.len() > 262_144 {
        return UpdateStatus::Failed("Release metadata response exceeded size limit.".into());
    }
    let body = match std::str::from_utf8(&output.stdout) {
        Ok(s) => s,
        Err(_) => return UpdateStatus::Failed("Release metadata was not valid UTF-8.".into()),
    };
    evaluate_release_json(body, current_version)
}

/// Evaluates a GitHub Releases API JSON payload against `current_version`.
pub fn evaluate_release_json(body: &str, current_version: &str) -> UpdateStatus {
    let Some(cur) = SemVer::parse(current_version) else {
        return UpdateStatus::Failed("Could not parse current version.".into());
    };
    let v: serde_json::Value = match serde_json::from_str(body) {
        Ok(v) => v,
        Err(_) => return UpdateStatus::Failed("Could not parse release metadata JSON.".into()),
    };
    if v.get("draft").and_then(|d| d.as_bool()).unwrap_or(false) {
        return UpdateStatus::UpToDate;
    }
    let Some(tag) = v
        .get("tag_name")
        .and_then(|t| t.as_str())
        .map(str::trim)
        .filter(|s| !s.is_empty())
    else {
        return UpdateStatus::Failed("Release metadata had no tag_name.".into());
    };
    let Some(latest) = SemVer::parse(tag) else {
        return UpdateStatus::Failed(format!("Unsupported release tag format: {tag}"));
    };
    if latest <= cur {
        return UpdateStatus::UpToDate;
    }
    let html_url = v
        .get("html_url")
        .and_then(|u| u.as_str())
        .map(str::trim)
        .filter(|u| u.starts_with("https://github.com/p-j-r/nyx/"))
        .unwrap_or(RELEASES_HTML_URL)
        .to_string();
    let published_at = v
        .get("published_at")
        .and_then(|p| p.as_str())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_string);
    UpdateStatus::Available(ReleaseInfo {
        tag: tag.to_string(),
        version: latest,
        html_url,
        published_at,
    })
}

fn sibling_setup_path(exe: &Path) -> Option<PathBuf> {
    let dir = exe.parent()?;
    let candidates: &[&str] = if cfg!(windows) {
        &["nyx-setup.exe", "nyx-uninstall.exe"]
    } else {
        &["nyx-setup", "nyx-uninstall"]
    };
    candidates
        .iter()
        .map(|name| dir.join(name))
        .find(|cand| cand.is_file())
}

/// Locates sibling `nyx-setup` (falling back to `nyx-uninstall` on existing installs) next to
/// `current_exe()` and spawns `<stub> update --yes` detached.
///
/// Returns `Err` if neither binary is present or can be spawned so the UI can fall back to the
/// download/install page.
pub fn launch_self_update() -> Result<(), String> {
    let exe =
        std::env::current_exe().map_err(|e| format!("Could not locate current executable: {e}"))?;
    let setup = sibling_setup_path(&exe).ok_or_else(|| {
        "nyx-setup was not found next to nyx; opening the download page instead.".to_string()
    })?;
    let mut cmd = Command::new(&setup);
    cmd.args(["update", "--yes"])
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null());
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const DETACHED_PROCESS: u32 = 0x0000_0008;
        const CREATE_NEW_PROCESS_GROUP: u32 = 0x0000_0200;
        cmd.creation_flags(DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP);
    }
    cmd.spawn()
        .map(|_| ())
        .map_err(|e| format!("Could not launch {}: {e}", setup.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn semver_parsing_and_ordering_handle_v_prefix_and_prereleases() {
        let v030 = SemVer::parse("v0.3.0").unwrap();
        let v031 = SemVer::parse("0.3.1").unwrap();
        let v030_a1 = SemVer::parse("v0.3.0-alpha.1").unwrap();
        let v030_a2 = SemVer::parse("v0.3.0-alpha.2").unwrap();
        let v030_a10 = SemVer::parse("v0.3.0-alpha.10").unwrap();
        let v030_b1 = SemVer::parse("0.3.0-beta.1+sha.abc").unwrap();
        let v100 = SemVer::parse("V1.0.0").unwrap();

        assert_eq!(v030.to_string(), "0.3.0");
        assert_eq!(v030_b1.to_string(), "0.3.0-beta.1");
        assert!(v030_a1 < v030_a2);
        assert!(
            v030_a2 < v030_a10,
            "numeric prerelease ids compare numerically"
        );
        assert!(v030_a10 < v030_b1);
        assert!(v030_b1 < v030, "stable release is greater than prerelease");
        assert!(v030 < v031);
        assert!(v031 < v100);

        assert!(SemVer::parse("").is_none());
        assert!(SemVer::parse("0.3").is_none());
        assert!(SemVer::parse("0.3.0.1").is_none());
        assert!(SemVer::parse("0.3.0-").is_none());
        assert!(SemVer::parse("v0.3.0-alpha..1").is_none());
        assert!(SemVer::parse("abc.1.2").is_none());
    }

    #[test]
    fn evaluate_release_json_detects_newer_same_older_and_sanitizes_url() {
        let newer = r#"{
            "tag_name": "v0.4.0",
            "html_url": "https://github.com/p-j-r/nyx/releases/tag/v0.4.0",
            "published_at": "2026-11-30T10:00:00Z",
            "draft": false
        }"#;
        match evaluate_release_json(newer, "0.3.0") {
            UpdateStatus::Available(rel) => {
                assert_eq!(rel.tag, "v0.4.0");
                assert_eq!(rel.version, SemVer::parse("0.4.0").unwrap());
                assert_eq!(
                    rel.html_url,
                    "https://github.com/p-j-r/nyx/releases/tag/v0.4.0"
                );
                assert_eq!(rel.published_at.as_deref(), Some("2026-11-30T10:00:00Z"));
            }
            other => panic!("expected Available, got {other:?}"),
        }

        assert_eq!(
            evaluate_release_json(newer, "0.4.0"),
            UpdateStatus::UpToDate
        );
        assert_eq!(
            evaluate_release_json(newer, "0.5.0"),
            UpdateStatus::UpToDate
        );

        // Untrusted html_url must fall back to RELEASES_HTML_URL
        let untrusted = r#"{"tag_name": "v0.9.0", "html_url": "https://evil.example/phish"}"#;
        match evaluate_release_json(untrusted, "0.3.0") {
            UpdateStatus::Available(rel) => assert_eq!(rel.html_url, RELEASES_HTML_URL),
            other => panic!("expected Available, got {other:?}"),
        }
    }

    #[test]
    fn auto_check_skips_in_tests_offline_headless_disabled_and_within_24h() {
        let now = 1_800_000_000u64;
        // cfg!(test) is always true inside unit tests, so public should_auto_check must skip
        assert!(!should_auto_check(true, None, now, false));

        // Pure inner rules when is_test == false
        assert!(should_auto_check_inner(
            false, false, true, None, now, false
        ));
        assert!(!should_auto_check_inner(
            true, false, true, None, now, false
        ));
        assert!(
            !should_auto_check_inner(false, true, true, None, now, false),
            "offline env skips"
        );
        assert!(
            !should_auto_check_inner(false, false, false, None, now, false),
            "setting disabled skips"
        );
        assert!(
            !should_auto_check_inner(false, false, true, None, now, true),
            "headless/script skips"
        );
        assert!(
            !should_auto_check_inner(
                false,
                false,
                true,
                Some(now - CHECK_INTERVAL_SECS + 1),
                now,
                false
            ),
            "within 24h skips"
        );
        assert!(
            should_auto_check_inner(
                false,
                false,
                true,
                Some(now - CHECK_INTERVAL_SECS),
                now,
                false
            ),
            "at or beyond 24h runs"
        );
    }
}
