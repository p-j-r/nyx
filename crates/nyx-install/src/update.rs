// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! SHA-256 verified self-updater over pinned OS `curl` (GitHub Releases, ADR 122).
//!
//! Provides:
//! * Pure-Rust FIPS 180-4 streaming [`Sha256`] hasher and [`sha256_file_hex`] (zero TLS/crypto crates).
//! * SemVer 2.0.0 parsing and precedence ordering ([`SemVer`]).
//! * SSRF-hardened URL validation ([`validate_release_url`]) and pinned OS `curl` downloader respecting `NYX_OFFLINE`.
//! * GitHub Releases lookup ([`check_latest_release`], [`parse_release_json`]), `SHA256SUMS.txt` verification
//!   ([`parse_sha256sums`], [`verify_zip_sha256`]), and RAII-guarded downloads ([`download_and_verify_update`]).

use crate::safety::{create_private_temp_file, TempFileGuard};
use crate::tx::ExitError;
use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::cmp::Ordering;
use std::fmt;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::str::FromStr;

/// Maximum accepted size for release metadata JSON and `SHA256SUMS.txt` (512 KiB).
pub const MAX_METADATA_BYTES: u64 = 512 * 1024;

/// Maximum accepted size for a downloaded release `.zip` archive (512 MiB).
pub const MAX_ARCHIVE_BYTES: u64 = 512 * 1024 * 1024;

const MAX_STDERR_BYTES: u64 = 64 * 1024;
const METADATA_TIMEOUT_SECS: u64 = 30;
const ARCHIVE_TIMEOUT_SECS: u64 = 300;

/// GitHub Releases endpoint for the latest stable release.
pub const RELEASES_LATEST_URL: &str = "https://api.github.com/repos/p-j-r/nyx/releases/latest";

/// GitHub Releases endpoint listing recent releases (including prereleases).
pub const RELEASES_LIST_URL: &str = "https://api.github.com/repos/p-j-r/nyx/releases?per_page=10";

const ALLOWED_RELEASE_HOSTS: &[&str] = &[
    "api.github.com",
    "github.com",
    "objects.githubusercontent.com",
    "release-assets.githubusercontent.com",
];

// ---------------------------------------------------------------------------
// Pure-Rust FIPS 180-4 SHA-256
// ---------------------------------------------------------------------------

const SHA256_INIT: [u32; 8] = [
    0x6a09_e667,
    0xbb67_ae85,
    0x3c6e_f372,
    0xa54f_f53a,
    0x510e_527f,
    0x9b05_688c,
    0x1f83_d9ab,
    0x5be0_cd19,
];

const SHA256_K: [u32; 64] = [
    0x428a_2f98,
    0x7137_4491,
    0xb5c0_fbcf,
    0xe9b5_dba5,
    0x3956_c25b,
    0x59f1_11f1,
    0x923f_82a4,
    0xab1c_5ed5,
    0xd807_aa98,
    0x1283_5b01,
    0x2431_85be,
    0x550c_7dc3,
    0x72be_5d74,
    0x80de_b1fe,
    0x9bdc_06a7,
    0xc19b_f174,
    0xe49b_69c1,
    0xefbe_4786,
    0x0fc1_9dc6,
    0x240c_a1cc,
    0x2de9_2c6f,
    0x4a74_84aa,
    0x5cb0_a9dc,
    0x76f9_88da,
    0x983e_5152,
    0xa831_c66d,
    0xb003_27c8,
    0xbf59_7fc7,
    0xc6e0_0bf3,
    0xd5a7_9147,
    0x06ca_6351,
    0x1429_2967,
    0x27b7_0a85,
    0x2e1b_2138,
    0x4d2c_6dfc,
    0x5338_0d13,
    0x650a_7354,
    0x766a_0abb,
    0x81c2_c92e,
    0x9272_2c85,
    0xa2bf_e8a1,
    0xa81a_664b,
    0xc24b_8b70,
    0xc76c_51a3,
    0xd192_e819,
    0xd699_0624,
    0xf40e_3585,
    0x106a_a070,
    0x19a4_c116,
    0x1e37_6c08,
    0x2748_774c,
    0x34b0_bcb5,
    0x391c_0cb3,
    0x4ed8_aa4a,
    0x5b9c_ca4f,
    0x682e_6ff3,
    0x748f_82ee,
    0x78a5_636f,
    0x84c8_7814,
    0x8cc7_0208,
    0x90be_fffa,
    0xa450_6ceb,
    0xbef9_a3f7,
    0xc671_78f2,
];

/// Streaming pure-Rust FIPS 180-4 SHA-256 hasher.
#[derive(Clone, Debug)]
pub struct Sha256 {
    state: [u32; 8],
    buf: [u8; 64],
    buf_len: usize,
    total_len: u64,
}

impl Default for Sha256 {
    fn default() -> Self {
        Self::new()
    }
}

impl Sha256 {
    pub fn new() -> Self {
        Self {
            state: SHA256_INIT,
            buf: [0u8; 64],
            buf_len: 0,
            total_len: 0,
        }
    }

    pub fn update(&mut self, mut data: &[u8]) {
        self.total_len = self.total_len.wrapping_add(data.len() as u64);
        if self.buf_len > 0 {
            let take = (64 - self.buf_len).min(data.len());
            self.buf[self.buf_len..self.buf_len + take].copy_from_slice(&data[..take]);
            self.buf_len += take;
            data = &data[take..];
            if self.buf_len == 64 {
                let block = self.buf;
                compress_block(&mut self.state, &block);
                self.buf_len = 0;
            }
        }
        while data.len() >= 64 {
            let block: &[u8; 64] = data[..64].try_into().unwrap();
            compress_block(&mut self.state, block);
            data = &data[64..];
        }
        if !data.is_empty() {
            self.buf[..data.len()].copy_from_slice(data);
            self.buf_len = data.len();
        }
    }

    pub fn finalize(mut self) -> [u8; 32] {
        let bit_len = self.total_len.wrapping_mul(8);
        self.buf[self.buf_len] = 0x80;
        self.buf_len += 1;
        if self.buf_len > 56 {
            self.buf[self.buf_len..64].fill(0);
            let block = self.buf;
            compress_block(&mut self.state, &block);
            self.buf_len = 0;
        }
        self.buf[self.buf_len..56].fill(0);
        self.buf[56..64].copy_from_slice(&bit_len.to_be_bytes());
        let block = self.buf;
        compress_block(&mut self.state, &block);

        let mut out = [0u8; 32];
        for (i, word) in self.state.iter().enumerate() {
            out[i * 4..(i + 1) * 4].copy_from_slice(&word.to_be_bytes());
        }
        out
    }

    pub fn finalize_hex(self) -> String {
        encode_hex(&self.finalize())
    }
}

fn compress_block(state: &mut [u32; 8], block: &[u8; 64]) {
    let mut w = [0u32; 64];
    for (i, slot) in w[..16].iter_mut().enumerate() {
        *slot = u32::from_be_bytes([
            block[i * 4],
            block[i * 4 + 1],
            block[i * 4 + 2],
            block[i * 4 + 3],
        ]);
    }
    for i in 16..64 {
        let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
        let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16]
            .wrapping_add(s0)
            .wrapping_add(w[i - 7])
            .wrapping_add(s1);
    }
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = *state;
    for i in 0..64 {
        let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let ch = (e & f) ^ ((!e) & g);
        let temp1 = h
            .wrapping_add(s1)
            .wrapping_add(ch)
            .wrapping_add(SHA256_K[i])
            .wrapping_add(w[i]);
        let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let maj = (a & b) ^ (a & c) ^ (b & c);
        let temp2 = s0.wrapping_add(maj);

        h = g;
        g = f;
        f = e;
        e = d.wrapping_add(temp1);
        d = c;
        c = b;
        b = a;
        a = temp1.wrapping_add(temp2);
    }
    state[0] = state[0].wrapping_add(a);
    state[1] = state[1].wrapping_add(b);
    state[2] = state[2].wrapping_add(c);
    state[3] = state[3].wrapping_add(d);
    state[4] = state[4].wrapping_add(e);
    state[5] = state[5].wrapping_add(f);
    state[6] = state[6].wrapping_add(g);
    state[7] = state[7].wrapping_add(h);
}

fn encode_hex(bytes: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(bytes.len() * 2);
    for &b in bytes {
        out.push(HEX[(b >> 4) as usize] as char);
        out.push(HEX[(b & 0x0f) as usize] as char);
    }
    out
}

/// Computes the lowercase 64-character SHA-256 hex digest of `data`.
pub fn sha256_hex(data: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(data);
    h.finalize_hex()
}

/// Streams a file from disk and returns its lowercase 64-character SHA-256 hex digest.
pub fn sha256_file_hex(path: &Path) -> Result<String> {
    let mut f =
        File::open(path).with_context(|| format!("opening '{}' for SHA-256", path.display()))?;
    let mut h = Sha256::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = f
            .read(&mut buf)
            .with_context(|| format!("reading '{}' for SHA-256", path.display()))?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.finalize_hex())
}

fn constant_time_eq(a: &[u8], b: &[u8]) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let mut diff = 0u8;
    for (&x, &y) in a.iter().zip(b.iter()) {
        diff |= x ^ y;
    }
    diff == 0
}

// ---------------------------------------------------------------------------
// SemVer 2.0.0 parsing & comparison
// ---------------------------------------------------------------------------

/// Semantic version with optional pre-release tag (SemVer 2.0.0 precedence).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SemVer {
    pub major: u64,
    pub minor: u64,
    pub patch: u64,
    pub pre: Option<String>,
}

impl SemVer {
    /// Parses a version string such as `"0.3.1"`, `"v0.3.1"`, or `"v0.4.0-rc1"`.
    pub fn parse(raw: &str) -> Result<Self> {
        let trimmed = raw.trim();
        let without_v = trimmed.strip_prefix('v').unwrap_or(trimmed);
        if without_v.is_empty() {
            bail!("empty version string");
        }
        // Strip optional SemVer build metadata (+build), which does not affect precedence.
        let without_build = match without_v.split_once('+') {
            Some((main, build)) => {
                if build.is_empty() {
                    bail!("empty build metadata in version '{raw}'");
                }
                main
            }
            None => without_v,
        };
        let (core, pre) = match without_build.split_once('-') {
            Some((c, p)) => {
                if p.is_empty() {
                    bail!("empty prerelease tag in version '{raw}'");
                }
                for seg in p.split('.') {
                    if seg.is_empty()
                        || !seg.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')
                    {
                        bail!("invalid prerelease identifier '{seg}' in version '{raw}'");
                    }
                }
                (c, Some(p.to_string()))
            }
            None => (without_build, None),
        };
        let mut parts = core.split('.');
        let parse_num = |opt: Option<&str>| -> Result<u64> {
            let s = opt.ok_or_else(|| anyhow::anyhow!("incomplete SemVer '{raw}'"))?;
            if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
                bail!("invalid numeric component '{s}' in version '{raw}'");
            }
            s.parse::<u64>()
                .with_context(|| format!("numeric overflow in version '{raw}'"))
        };
        let major = parse_num(parts.next())?;
        let minor = parse_num(parts.next())?;
        let patch = parse_num(parts.next())?;
        if parts.next().is_some() {
            bail!("too many dot-separated components in version '{raw}'");
        }
        Ok(Self {
            major,
            minor,
            patch,
            pre,
        })
    }
}

impl fmt::Display for SemVer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}.{}.{}", self.major, self.minor, self.patch)?;
        if let Some(ref pre) = self.pre {
            write!(f, "-{pre}")?;
        }
        Ok(())
    }
}

impl FromStr for SemVer {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Self> {
        Self::parse(s)
    }
}

fn compare_pre_identifiers(a: &str, b: &str) -> Ordering {
    let mut ia = a.split('.');
    let mut ib = b.split('.');
    loop {
        match (ia.next(), ib.next()) {
            (None, None) => return Ordering::Equal,
            (None, Some(_)) => return Ordering::Less,
            (Some(_), None) => return Ordering::Greater,
            (Some(sa), Some(sb)) => {
                let a_num = sa.bytes().all(|c| c.is_ascii_digit());
                let b_num = sb.bytes().all(|c| c.is_ascii_digit());
                let ord = match (a_num, b_num) {
                    (true, true) => match (sa.parse::<u64>(), sb.parse::<u64>()) {
                        (Ok(na), Ok(nb)) => na.cmp(&nb),
                        _ => sa.len().cmp(&sb.len()).then_with(|| sa.cmp(sb)),
                    },
                    // SemVer 2.0.0 §11.4.3: numeric identifiers always have lower precedence than non-numeric.
                    (true, false) => Ordering::Less,
                    (false, true) => Ordering::Greater,
                    (false, false) => sa.cmp(sb),
                };
                if ord != Ordering::Equal {
                    return ord;
                }
            }
        }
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
                (Some(a), Some(b)) => compare_pre_identifiers(a, b),
            })
    }
}

impl PartialOrd for SemVer {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

// ---------------------------------------------------------------------------
// SSRF-hardened URL validation & pinned OS curl client
// ---------------------------------------------------------------------------

/// Returns `true` when `NYX_OFFLINE` is set to `1`, `true`, or `yes` (case-insensitive).
pub fn is_offline() -> bool {
    std::env::var("NYX_OFFLINE")
        .map(|v| matches!(v.trim().to_ascii_lowercase().as_str(), "1" | "true" | "yes"))
        .unwrap_or(false)
}

fn ensure_online() -> Result<()> {
    if is_offline() {
        bail!("self-update is disabled in offline mode (NYX_OFFLINE is set)");
    }
    Ok(())
}

/// Validates that `url` is a clean `https://` URL targeting an allowlisted GitHub Releases host
/// with no userinfo, custom port, control/whitespace characters, backslashes, or path traversal.
pub fn validate_release_url(url: &str) -> Result<String> {
    if url.is_empty()
        || url.contains('\\')
        || url
            .chars()
            .any(|c| c.is_ascii_control() || c.is_whitespace())
    {
        bail!("invalid release URL '{url}': empty or contains backslash, whitespace, or control characters");
    }
    let Some(rest) = url.strip_prefix("https://") else {
        bail!("only https:// release URLs are allowed, got '{url}'");
    };
    let auth_end = rest.find(['/', '?', '#']).unwrap_or(rest.len());
    let authority = &rest[..auth_end];
    let suffix = &rest[auth_end..];
    if authority.is_empty()
        || authority.contains('@')
        || authority.contains('\\')
        || authority.contains(':')
        || authority.ends_with('.')
        || suffix.starts_with('#')
    {
        bail!("invalid or unsafe authority in release URL '{url}'");
    }
    let host = authority.to_ascii_lowercase();
    if !ALLOWED_RELEASE_HOSTS.contains(&host.as_str()) {
        bail!("release URL host '{host}' is not on the GitHub Releases allowlist");
    }
    let path = suffix.split(['?', '#']).next().unwrap_or("");
    let lower_path = path.to_ascii_lowercase();
    if path.contains('\\')
        || path.split('/').any(|seg| seg == ".." || seg == ".")
        || lower_path.contains("%2e")
        || lower_path.contains("%2f")
        || lower_path.contains("%5c")
    {
        bail!("unsafe path traversal sequence in release URL '{url}'");
    }
    Ok(url.to_string())
}

#[cfg(windows)]
fn resolve_curl_binary() -> Result<PathBuf> {
    let sys_root = std::env::var_os("SystemRoot")
        .or_else(|| std::env::var_os("WINDIR"))
        .map(PathBuf::from)
        .filter(|p| p.is_absolute() && p.is_dir())
        .unwrap_or_else(|| PathBuf::from(r"C:\Windows"));
    let pinned = sys_root.join("System32").join("curl.exe");
    if pinned.is_file() {
        return Ok(pinned);
    }
    bail!(
        "could not find pinned Windows curl binary at '{}'",
        pinned.display()
    );
}

#[cfg(unix)]
fn is_safe_unix_curl(path: &Path) -> bool {
    use std::os::unix::fs::MetadataExt;
    // SAFETY: `geteuid()` is a standard POSIX query with no preconditions.
    let euid = unsafe { libc::geteuid() };
    let Some(parent) = path.parent() else {
        return false;
    };
    let Ok(pmeta) = std::fs::metadata(parent) else {
        return false;
    };
    if !pmeta.is_dir() || (pmeta.mode() & 0o002) != 0 || (pmeta.uid() != 0 && pmeta.uid() != euid) {
        return false;
    }
    let Ok(lmeta) = std::fs::symlink_metadata(path) else {
        return false;
    };
    if lmeta.uid() != 0 && lmeta.uid() != euid {
        return false;
    }
    let Ok(meta) = std::fs::metadata(path) else {
        return false;
    };
    meta.is_file() && (meta.mode() & 0o002) == 0 && (meta.uid() == 0 || meta.uid() == euid)
}

#[cfg(unix)]
fn resolve_curl_binary() -> Result<PathBuf> {
    for fixed in [
        "/usr/bin/curl",
        "/usr/local/bin/curl",
        "/opt/homebrew/bin/curl",
    ] {
        let cand = PathBuf::from(fixed);
        if is_safe_unix_curl(&cand) {
            return Ok(cand);
        }
    }
    bail!("could not find a verified non-world-writable OS curl binary (/usr/bin/curl, /usr/local/bin/curl, or /opt/homebrew/bin/curl)")
}

#[cfg(not(any(windows, unix)))]
fn resolve_curl_binary() -> Result<PathBuf> {
    bail!("self-update curl client is unsupported on this operating system")
}

fn build_curl_args(url: &str, max_time_secs: u64, max_filesize: u64) -> Vec<String> {
    vec![
        "--disable".to_string(),
        "--proto".to_string(),
        "=https".to_string(),
        "--proto-redir".to_string(),
        "=https".to_string(),
        "--tlsv1.2".to_string(),
        "--location".to_string(),
        "--max-redirs".to_string(),
        "5".to_string(),
        "--silent".to_string(),
        "--show-error".to_string(),
        "--fail".to_string(),
        "--connect-timeout".to_string(),
        "10".to_string(),
        "--max-time".to_string(),
        max_time_secs.to_string(),
        "--max-filesize".to_string(),
        max_filesize.to_string(),
        "-H".to_string(),
        "Accept: application/vnd.github+json".to_string(),
        "-H".to_string(),
        format!("User-Agent: nyx-updater/{}", env!("CARGO_PKG_VERSION")),
        "--".to_string(),
        url.to_string(),
    ]
}

fn curl_fetch_to_writer<W: Write>(
    url: &str,
    max_time_secs: u64,
    max_bytes: u64,
    writer: &mut W,
) -> Result<u64> {
    ensure_online()?;
    let clean_url = validate_release_url(url)?;
    let bin = resolve_curl_binary()?;
    let args = build_curl_args(&clean_url, max_time_secs, max_bytes);

    let mut child = Command::new(&bin)
        .args(&args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .env_remove("SSLKEYLOGFILE")
        .spawn()
        .with_context(|| format!("spawning {} for '{clean_url}'", bin.display()))?;

    let stdout_pipe = child.stdout.take();
    let stderr_pipe = child.stderr.take();
    let stderr_handle = std::thread::spawn(move || -> Vec<u8> {
        let mut buf = Vec::new();
        if let Some(s) = stderr_pipe {
            let _ = s
                .take(MAX_STDERR_BYTES.saturating_add(1))
                .read_to_end(&mut buf);
        }
        buf
    });

    let mut total = 0u64;
    let mut copy_err: Option<anyhow::Error> = None;
    if let Some(mut s) = stdout_pipe {
        let mut chunk = [0u8; 64 * 1024];
        loop {
            match s.read(&mut chunk) {
                Ok(0) => break,
                Ok(n) => {
                    total = total.saturating_add(n as u64);
                    if total > max_bytes {
                        copy_err = Some(anyhow::anyhow!(
                            "download from '{clean_url}' exceeded maximum allowed size of {max_bytes} bytes"
                        ));
                        break;
                    }
                    if let Err(e) = writer.write_all(&chunk[..n]) {
                        copy_err = Some(e.into());
                        break;
                    }
                }
                Err(e) => {
                    copy_err = Some(
                        anyhow::Error::from(e)
                            .context(format!("reading curl output for '{clean_url}'")),
                    );
                    break;
                }
            }
        }
    }

    if let Some(err) = copy_err {
        let _ = child.kill();
        let _ = child.wait();
        let _ = stderr_handle.join();
        return Err(err);
    }

    let stderr_buf = stderr_handle.join().unwrap_or_default();
    let status = child
        .wait()
        .with_context(|| format!("waiting for {} downloading '{clean_url}'", bin.display()))?;
    if !status.success() {
        let stderr_msg = String::from_utf8_lossy(&stderr_buf);
        let detail = stderr_msg.trim();
        if detail.is_empty() {
            bail!("curl failed ({status}) while downloading '{clean_url}'");
        }
        bail!("curl failed ({status}) while downloading '{clean_url}': {detail}");
    }
    writer.flush()?;
    Ok(total)
}

fn curl_fetch_text(url: &str, max_time_secs: u64, max_bytes: u64) -> Result<String> {
    let mut buf = Vec::new();
    curl_fetch_to_writer(url, max_time_secs, max_bytes, &mut buf)?;
    String::from_utf8(buf).with_context(|| format!("response from '{url}' is not valid UTF-8"))
}

// ---------------------------------------------------------------------------
// Release lookup & SHA-256 verification
// ---------------------------------------------------------------------------

/// Returns the release asset target triple for the current compile-time OS and CPU architecture.
pub fn target_triple() -> Result<&'static str> {
    #[cfg(all(target_os = "windows", target_arch = "x86_64"))]
    {
        Ok("x86_64-pc-windows-msvc")
    }
    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    {
        Ok("x86_64-unknown-linux-gnu")
    }
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    {
        Ok("aarch64-apple-darwin")
    }
    #[cfg(all(target_os = "macos", target_arch = "x86_64"))]
    {
        Ok("x86_64-apple-darwin")
    }
    #[cfg(not(any(
        all(target_os = "windows", target_arch = "x86_64"),
        all(target_os = "linux", target_arch = "x86_64"),
        all(target_os = "macos", target_arch = "aarch64"),
        all(target_os = "macos", target_arch = "x86_64"),
    )))]
    {
        bail!(
            "self-update is unsupported on {}/{}",
            std::env::consts::OS,
            std::env::consts::ARCH
        )
    }
}

/// Summary returned by [`check_latest_release`] and [`parse_release_json`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct UpdateCheck {
    pub current: String,
    pub latest: String,
    pub update_available: bool,
    pub prerelease: bool,
    pub release_url: String,
    pub asset_name: String,
    pub asset_url: String,
    pub checksums_url: Option<String>,
}

/// Parses a GitHub Releases API JSON payload (single release object from `/releases/latest` or
/// array from `/releases?per_page=10`) and selects the highest matching release for `target`.
pub fn parse_release_json(
    json_text: &str,
    current_version: &str,
    target: &str,
    include_prerelease: bool,
) -> Result<UpdateCheck> {
    let current_sv = SemVer::parse(current_version)
        .with_context(|| format!("invalid current version '{current_version}'"))?;
    let val: Value =
        serde_json::from_str(json_text).context("parsing GitHub release metadata JSON")?;

    let releases: Vec<&Value> = match &val {
        Value::Object(_) => vec![&val],
        Value::Array(arr) => arr.iter().collect(),
        _ => bail!("unexpected GitHub Releases JSON root (expected object or array)"),
    };

    let mut best: Option<(SemVer, &Value, bool, &str)> = None;
    for rel in releases {
        let Some(obj) = rel.as_object() else {
            continue;
        };
        if obj.get("draft").and_then(Value::as_bool).unwrap_or(false) {
            continue;
        }
        let is_pre = obj
            .get("prerelease")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        if is_pre && !include_prerelease {
            continue;
        }
        let Some(tag) = obj.get("tag_name").and_then(Value::as_str) else {
            continue;
        };
        let Ok(sv) = SemVer::parse(tag) else {
            continue;
        };
        if sv.pre.is_some() && !include_prerelease {
            continue;
        }
        let take = match &best {
            None => true,
            Some((prev, _, _, _)) => sv > *prev,
        };
        if take {
            let effective_pre = is_pre || sv.pre.is_some();
            best = Some((sv, rel, effective_pre, tag));
        }
    }

    let Some((latest_sv, rel, prerelease, tag)) = best else {
        bail!("no eligible GitHub release found");
    };

    let latest_str = latest_sv.to_string();
    let expected_asset = format!("nyx-{latest_str}-{target}.zip");
    let alt_asset = format!("nyx-{tag}-{target}.zip");

    let assets = rel
        .get("assets")
        .and_then(Value::as_array)
        .ok_or_else(|| anyhow::anyhow!("release '{tag}' JSON is missing 'assets' array"))?;

    let mut chosen_asset: Option<(String, String)> = None;
    let mut checksums_url: Option<String> = None;

    for asset in assets {
        let Some(name) = asset.get("name").and_then(Value::as_str) else {
            continue;
        };
        let Some(dl) = asset.get("browser_download_url").and_then(Value::as_str) else {
            continue;
        };
        if name == "SHA256SUMS.txt" {
            checksums_url = Some(validate_release_url(dl)?);
        } else if name == expected_asset || (chosen_asset.is_none() && name == alt_asset) {
            let valid_dl = validate_release_url(dl)?;
            chosen_asset = Some((name.to_string(), valid_dl));
        }
    }

    let Some((asset_name, asset_url)) = chosen_asset else {
        bail!("release '{tag}' does not include asset '{expected_asset}' for target '{target}'");
    };

    let raw_html_url = rel
        .get("html_url")
        .and_then(Value::as_str)
        .filter(|s| !s.is_empty())
        .map(str::to_string)
        .unwrap_or_else(|| format!("https://github.com/p-j-r/nyx/releases/tag/{tag}"));
    let release_url = validate_release_url(&raw_html_url)?;

    Ok(UpdateCheck {
        current: current_sv.to_string(),
        latest: latest_str,
        update_available: latest_sv > current_sv,
        prerelease,
        release_url,
        asset_name,
        asset_url,
        checksums_url,
    })
}

/// Queries GitHub Releases for `p-j-r/nyx` and compares the latest release against `current_version`.
pub fn check_latest_release(
    current_version: &str,
    include_prerelease: bool,
) -> Result<UpdateCheck> {
    let target = target_triple()?;
    let url = if include_prerelease {
        RELEASES_LIST_URL
    } else {
        RELEASES_LATEST_URL
    };
    let body = curl_fetch_text(url, METADATA_TIMEOUT_SECS, MAX_METADATA_BYTES)?;
    parse_release_json(&body, current_version, target, include_prerelease)
}

/// Extracts the lowercase 64-hex SHA-256 digest for `filename` from a `SHA256SUMS.txt` document.
///
/// Accepts GNU coreutils formats (`<hash>  <file>`, `<hash> *<file>`, `<hash>  ./<file>`,
/// `<hash> *./<file>`), ignoring blank lines and `#` comments.
pub fn parse_sha256sums(text: &str, filename: &str) -> Option<String> {
    if filename.is_empty() {
        return None;
    }
    for raw_line in text.lines() {
        let line = raw_line.trim_end_matches('\r');
        let trimmed = line.trim_start();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let bytes = line.as_bytes();
        if bytes.len() < 66 {
            continue;
        }
        let hash = &line[..64];
        if !hash.bytes().all(|b| b.is_ascii_hexdigit()) {
            continue;
        }
        if !matches!(bytes[64], b' ' | b'\t') {
            continue;
        }
        let rest = line[64..].trim_start_matches([' ', '\t']);
        let rest = rest.strip_prefix('*').unwrap_or(rest);
        let rest = rest.strip_prefix("./").unwrap_or(rest);
        if rest == filename {
            return Some(hash.to_ascii_lowercase());
        }
    }
    None
}

/// Verifies that the file at `zip_path` matches its SHA-256 entry in `checksums_text`.
/// Returns an [`ExitError`] with code `5` (integrity error) on missing entry or digest mismatch.
pub fn verify_zip_sha256(
    zip_path: &Path,
    checksums_text: &str,
    asset_name: &str,
) -> Result<String> {
    let expected = parse_sha256sums(checksums_text, asset_name).ok_or_else(|| {
        ExitError::new(
            5,
            format!("SHA256SUMS.txt does not contain a valid SHA-256 entry for '{asset_name}'"),
        )
    })?;
    let actual = sha256_file_hex(zip_path)?;
    if !constant_time_eq(actual.as_bytes(), expected.as_bytes()) {
        bail!(ExitError::new(
            5,
            format!(
                "SHA-256 integrity check failed for '{asset_name}': expected {expected}, got {actual}"
            )
        ));
    }
    Ok(actual)
}

/// RAII handle to a downloaded, SHA-256-verified release `.zip` archive in a private temp file.
/// The underlying temp file is deleted automatically on [`Drop`].
#[derive(Debug)]
pub struct TempVerifiedZip {
    guard: TempFileGuard,
    pub sha256: String,
    pub version: String,
    pub asset_name: String,
}

impl TempVerifiedZip {
    /// Path to the verified `.zip` archive on disk.
    pub fn path(&self) -> &Path {
        self.guard.path()
    }
}

/// Downloads `SHA256SUMS.txt` and the target `.zip` archive into private temp files,
/// verifies the archive's SHA-256 digest before returning, and deletes temporary files on drop or error.
pub fn download_and_verify_update(info: &UpdateCheck) -> Result<TempVerifiedZip> {
    let sums_url = info.checksums_url.as_deref().ok_or_else(|| {
        ExitError::new(
            5,
            format!(
                "release {} is missing SHA256SUMS.txt; refusing unverified update",
                info.latest
            ),
        )
    })?;

    let temp_dir = std::env::temp_dir();

    // 1. Download SHA256SUMS.txt into a private temp file and fail fast if our asset is absent.
    let (sums_file, sums_guard) = create_private_temp_file(&temp_dir, ".nyx-sums-", ".txt")?;
    {
        let mut writer = BufWriter::new(sums_file);
        curl_fetch_to_writer(
            sums_url,
            METADATA_TIMEOUT_SECS,
            MAX_METADATA_BYTES,
            &mut writer,
        )?;
        writer.flush()?;
    }
    let sums_text = std::fs::read_to_string(sums_guard.path())
        .with_context(|| format!("reading downloaded '{}'", sums_guard.path().display()))?;
    drop(sums_guard);

    if parse_sha256sums(&sums_text, &info.asset_name).is_none() {
        bail!(ExitError::new(
            5,
            format!(
                "SHA256SUMS.txt does not contain a valid SHA-256 entry for '{}'",
                info.asset_name
            )
        ));
    }

    // 2. Download the release .zip into a private temp file.
    let (zip_file, zip_guard) = create_private_temp_file(&temp_dir, ".nyx-update-", ".zip")?;
    {
        let mut writer = BufWriter::new(zip_file);
        curl_fetch_to_writer(
            &info.asset_url,
            ARCHIVE_TIMEOUT_SECS,
            MAX_ARCHIVE_BYTES,
            &mut writer,
        )?;
        writer.flush()?;
        let inner = writer.into_inner().map_err(|e| e.into_error())?;
        let _ = inner.sync_all();
    }

    // 3. Verify SHA-256 on disk before returning; `zip_guard` deletes the file automatically on error.
    let actual = verify_zip_sha256(zip_guard.path(), &sums_text, &info.asset_name)?;
    Ok(TempVerifiedZip {
        guard: zip_guard,
        sha256: actual,
        version: info.latest.clone(),
        asset_name: info.asset_name.clone(),
    })
}
