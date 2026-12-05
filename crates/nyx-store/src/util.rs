// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Small shared helpers: UTC time without a time crate, short time-ordered ids, atomic file writes, hashes and slugs.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;

/// Seconds since 1970-01-01 UTC.
pub fn now_secs() -> i64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0)
}

/// Days since 1970-01-01 to (year, month, day), proleptic Gregorian (Hinnant's algorithm).
fn civil(z: i64) -> (i64, u32, u32) {
    let z = z + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    (if m <= 2 { y + 1 } else { y }, m, d)
}

fn days_from_civil(y: i64, m: u32, d: u32) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y.rem_euclid(400);
    let mp = if m > 2 { m - 3 } else { m + 9 } as i64;
    let doy = (153 * mp + 2) / 5 + d as i64 - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + doe - 719_468
}

/// `2026-11-01T00:08:15Z`
pub fn iso(secs: i64) -> String {
    let (y, m, d) = civil(secs.div_euclid(86_400));
    let r = secs.rem_euclid(86_400);
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        r / 3600,
        r % 3600 / 60,
        r % 60
    )
}

/// Seconds of an `iso` string (`None` when it is not one).
pub fn parse_iso(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    if b.len() != 20
        || b[4] != b'-'
        || b[7] != b'-'
        || b[10] != b'T'
        || b[13] != b':'
        || b[16] != b':'
        || b[19] != b'Z'
    {
        return None;
    }
    let n = |a: usize, z: usize| s.get(a..z)?.parse::<i64>().ok();
    let (y, mo, d, h, mi, se) = (
        n(0, 4)?,
        n(5, 7)?,
        n(8, 10)?,
        n(11, 13)?,
        n(14, 16)?,
        n(17, 19)?,
    );
    if !(1..=12).contains(&mo) || !(1..=31).contains(&d) || h > 23 || mi > 59 || se > 60 {
        return None;
    }
    Some(days_from_civil(y, mo as u32, d as u32) * 86_400 + h * 3600 + mi * 60 + se)
}

/// "2 h ago", "yesterday", "3 weeks ago" for a time `then` seen from `now`.
pub fn ago(then: i64, now: i64) -> String {
    let s = (now - then).max(0);
    let plural = |n: i64, unit: &str| {
        if n == 1 {
            format!("{n} {unit} ago")
        } else {
            format!("{n} {unit}s ago")
        }
    };
    match s {
        0..=59 => "just now".into(),
        60..=3599 => format!("{} min ago", s / 60),
        3600..=86_399 => format!("{} h ago", s / 3600),
        86_400..=172_799 => "yesterday".into(),
        172_800..=1_209_599 => format!("{} days ago", s / 86_400),
        1_210_000..=2_591_999 => plural(s / 604_800, "week"),
        2_592_000..=31_535_999 => {
            if s < 5_184_000 {
                "last month".into()
            } else {
                plural(s / 2_592_000, "month")
            }
        }
        _ => plural(s / 31_536_000, "year"),
    }
}

const B32: &[u8; 32] = b"0123456789abcdefghjkmnpqrstvwxyz";

fn b32(mut v: u64, n: usize) -> String {
    let mut out = vec![b'0'; n];
    for i in (0..n).rev() {
        out[i] = B32[(v & 31) as usize];
        v >>= 5;
    }
    String::from_utf8(out).unwrap()
}

static COUNTER: AtomicU64 = AtomicU64::new(0);
static PROC_SECRET: OnceLock<[u8; 16]> = OnceLock::new();

fn process_secret() -> &'static [u8; 16] {
    PROC_SECRET.get_or_init(|| {
        let mut bytes = [0u8; 16];
        if getrandom::fill(&mut bytes).is_err() {
            use std::collections::hash_map::RandomState;
            use std::hash::{BuildHasher, Hasher};
            let nanos = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos())
                .unwrap_or(0);
            let mut h = RandomState::new().build_hasher();
            h.write_u32(std::process::id());
            h.write_u128(nanos);
            let r1 = h.finish().to_le_bytes();
            let r2 = RandomState::new().build_hasher().finish().to_le_bytes();
            let digest = blake3::hash(&[&r1[..], &r2[..], &nanos.to_le_bytes()].concat());
            bytes.copy_from_slice(&digest.as_bytes()[..16]);
        }
        bytes
    })
}

/// A short id: 7 base32 characters of the time in seconds (so sorting ids sorts by creation),
/// 2 base32 characters of a monotonic per-process counter, and 6 base32 characters of CSPRNG-seeded entropy.
pub fn short_id() -> String {
    let t = now_secs().max(0) as u64;
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.subsec_nanos() as u64)
        .unwrap_or(0);
    let c = COUNTER.fetch_add(1, Ordering::Relaxed);
    let mut hasher = blake3::Hasher::new();
    hasher.update(process_secret());
    hasher.update(&nanos.to_le_bytes());
    hasher.update(&c.to_le_bytes());
    hasher.update(&(std::process::id() as u64).to_le_bytes());
    let h = hasher.finalize();
    let hb = h.as_bytes();
    let rand30 = u64::from_le_bytes([hb[0], hb[1], hb[2], hb[3], hb[4], hb[5], hb[6], hb[7]])
        & ((1u64 << 30) - 1);
    format!("{}{}{}", b32(t, 7), b32(c & 1023, 2), b32(rand30, 6))
}

/// Three entropy characters for a run id (`r0007_7hb`).
pub fn run_suffix() -> String {
    let id = short_id();
    id[id.len() - 3..].to_string()
}

/// Returns a 128-bit (32 lowercase hexadecimal character) OS-CSPRNG token.
pub fn random_token() -> String {
    let mut bytes = [0u8; 16];
    if getrandom::fill(&mut bytes).is_err() {
        use std::collections::hash_map::RandomState;
        use std::hash::{BuildHasher, Hasher};
        let c = COUNTER.fetch_add(1, Ordering::Relaxed);
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let mut h = RandomState::new().build_hasher();
        h.write_u64(c);
        h.write_u32(std::process::id());
        h.write_u128(nanos);
        let r1 = h.finish().to_le_bytes();
        let r2 = RandomState::new().build_hasher().finish().to_le_bytes();
        let digest =
            blake3::hash(&[&r1[..], &r2[..], &c.to_le_bytes(), &nanos.to_le_bytes()].concat());
        bytes.copy_from_slice(&digest.as_bytes()[..16]);
    }
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(32);
    for b in bytes {
        out.push(char::from(HEX[(b >> 4) as usize]));
        out.push(char::from(HEX[(b & 0x0f) as usize]));
    }
    out
}

/// Lower-case ascii slug for a folder name: letters and digits, single dashes, at most 40 characters.
pub fn slug(s: &str) -> String {
    let mut out = String::new();
    for ch in s.chars() {
        if ch.is_ascii_alphanumeric() {
            out.push(ch.to_ascii_lowercase());
        } else if !out.ends_with('-') && !out.is_empty() {
            out.push('-');
        }
    }
    let out: String = out.trim_end_matches('-').chars().take(40).collect();
    let out = out.trim_end_matches('-').to_string();
    if out.is_empty() {
        "workflow".into()
    } else {
        out
    }
}

/// `b3:` and 32 hex digits of the BLAKE3 hash of a stream, read in fixed 64 KiB chunks.
pub fn hash_reader<R: std::io::Read>(mut reader: R) -> std::io::Result<(u64, String)> {
    let mut hasher = blake3::Hasher::new();
    let mut buf = vec![0u8; 64 * 1024];
    let mut total = 0u64;
    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
        total += n as u64;
    }
    Ok((total, format!("b3:{}", &hasher.finalize().to_hex()[..32])))
}

/// `b3:` and 32 hex digits of the BLAKE3 hash of `bytes`.
pub fn hash_bytes(bytes: &[u8]) -> String {
    format!("b3:{}", &blake3::hash(bytes).to_hex()[..32])
}

/// Streaming BLAKE3 hasher emitting the standard `b3:<32 hex>` prefix digest without intermediate buffers.
#[derive(Clone, Default)]
pub struct Blake3Hasher(blake3::Hasher);

impl Blake3Hasher {
    pub fn new() -> Self {
        Self(blake3::Hasher::new())
    }

    #[inline]
    pub fn update(&mut self, bytes: &[u8]) {
        self.0.update(bytes);
    }

    pub fn finalize_prefixed(self) -> String {
        format!("b3:{}", &self.0.finalize().to_hex()[..32])
    }
}

pub fn hash_file(path: &Path) -> std::io::Result<String> {
    let f = std::fs::File::open(path)?;
    Ok(hash_reader(std::io::BufReader::new(f))?.1)
}

#[cfg(unix)]
fn is_shared_group_context(path: &Path) -> bool {
    if std::env::var("NYX_SHARED_GROUP").ok().as_deref() == Some("1") {
        return true;
    }
    use std::os::unix::fs::PermissionsExt;
    let mut cur = if path.as_os_str().is_empty() {
        Path::new(".")
    } else {
        path
    };
    loop {
        match std::fs::metadata(cur) {
            Ok(meta) if meta.is_dir() => return (meta.permissions().mode() & 0o2000) != 0,
            Ok(_) | Err(_) => match cur.parent() {
                Some(p) if !p.as_os_str().is_empty() => cur = p,
                Some(_) => {
                    return std::fs::metadata(".")
                        .map(|m| m.is_dir() && (m.permissions().mode() & 0o2000) != 0)
                        .unwrap_or(false);
                }
                None => return false,
            },
        }
    }
}

#[cfg(unix)]
fn dir_mode_for(path: &Path) -> u32 {
    if is_shared_group_context(path) {
        0o2770
    } else {
        0o700
    }
}

#[cfg(unix)]
fn file_mode_for(path: &Path) -> u32 {
    if is_shared_group_context(path) {
        0o660
    } else {
        0o600
    }
}

/// Creates `dir` and any missing parents with adaptive permissions (`0o700` personal, `0o2770` when shared-group `S_ISGID` or `NYX_SHARED_GROUP=1`).
pub fn create_private_dir_all(dir: &Path) -> std::io::Result<()> {
    #[cfg(not(unix))]
    {
        std::fs::create_dir_all(dir)
    }
    #[cfg(unix)]
    {
        if dir.as_os_str().is_empty() || dir.is_dir() {
            return Ok(());
        }
        if let Some(parent) = dir.parent() {
            if !parent.as_os_str().is_empty() {
                create_private_dir_all(parent)?;
            }
        }
        let mode = dir_mode_for(dir);
        use std::os::unix::fs::{DirBuilderExt, PermissionsExt};
        match std::fs::DirBuilder::new().mode(mode).create(dir) {
            Ok(()) => {
                std::fs::set_permissions(dir, std::fs::Permissions::from_mode(mode))?;
                Ok(())
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && dir.is_dir() => Ok(()),
            Err(e) => Err(e),
        }
    }
}

/// Atomically creates a single directory `dir` (`create_dir`, never `create_dir_all`) with adaptive permissions (`0o700` or `0o2770`).
pub fn create_private_dir_exclusive(dir: &Path) -> std::io::Result<()> {
    #[cfg(not(unix))]
    {
        std::fs::DirBuilder::new().recursive(false).create(dir)
    }
    #[cfg(unix)]
    {
        let mode = dir_mode_for(dir);
        use std::os::unix::fs::{DirBuilderExt, PermissionsExt};
        std::fs::DirBuilder::new()
            .recursive(false)
            .mode(mode)
            .create(dir)?;
        if let Err(e) = std::fs::set_permissions(dir, std::fs::Permissions::from_mode(mode)) {
            let _ = std::fs::remove_dir(dir);
            return Err(e);
        }
        Ok(())
    }
}

/// Applies adaptive private file permissions (`0o600` personal, `0o660` when shared-group `S_ISGID` or `NYX_SHARED_GROUP=1`) on Unix.
pub fn set_private_file_mode(path: &Path) -> std::io::Result<()> {
    #[cfg(not(unix))]
    {
        let _ = path;
        Ok(())
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = file_mode_for(path);
        std::fs::set_permissions(path, std::fs::Permissions::from_mode(mode))
    }
}

/// Opens `path` exclusively (`create_new(true)`) with adaptive private permissions (`0o600` or `0o660` on Unix).
pub fn open_exclusive_private_file(path: &Path) -> std::io::Result<std::fs::File> {
    let mut opts = std::fs::OpenOptions::new();
    opts.write(true).create_new(true);
    #[cfg(unix)]
    let mode = {
        use std::os::unix::fs::OpenOptionsExt;
        let m = file_mode_for(path);
        opts.mode(m);
        m
    };
    let file = opts.open(path)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        if let Err(e) = file.set_permissions(std::fs::Permissions::from_mode(mode)) {
            drop(file);
            let _ = std::fs::remove_file(path);
            return Err(e);
        }
    }
    Ok(file)
}

/// Opens `path` for append, creating it with adaptive private permissions (`0o600` or `0o660` on Unix) if absent.
pub(crate) fn open_private_append(path: &Path) -> std::io::Result<std::fs::File> {
    for _ in 0..4 {
        let mut create_opts = std::fs::OpenOptions::new();
        create_opts.write(true).create_new(true).append(true);
        #[cfg(unix)]
        let mode = {
            use std::os::unix::fs::OpenOptionsExt;
            let m = file_mode_for(path);
            create_opts.mode(m);
            m
        };
        match create_opts.open(path) {
            Ok(file) => {
                #[cfg(unix)]
                {
                    use std::os::unix::fs::PermissionsExt;
                    if let Err(e) = file.set_permissions(std::fs::Permissions::from_mode(mode)) {
                        drop(file);
                        let _ = std::fs::remove_file(path);
                        return Err(e);
                    }
                }
                return Ok(file);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                match std::fs::OpenOptions::new().append(true).open(path) {
                    Ok(f) => return Ok(f),
                    Err(e2) if e2.kind() == std::io::ErrorKind::NotFound => continue,
                    Err(e2) => return Err(e2),
                }
            }
            Err(e) => return Err(e),
        }
    }
    std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
}

/// Removes a temporary staging file on drop unless disarmed after a successful atomic rename.
#[derive(Debug)]
pub struct StagingFileGuard(Option<PathBuf>);

impl StagingFileGuard {
    pub fn new(path: PathBuf) -> Self {
        Self(Some(path))
    }

    pub fn path(&self) -> &Path {
        self.0.as_deref().unwrap_or_else(|| Path::new(""))
    }

    pub fn disarm(&mut self) {
        self.0 = None;
    }
}

impl Drop for StagingFileGuard {
    fn drop(&mut self) {
        if let Some(p) = self.0.take() {
            let _ = std::fs::remove_file(p);
        }
    }
}

/// Ensures `target_path`'s parent exists with adaptive private dir permissions and opens an exclusive
/// randomized sibling staging file (`<name>.tmp.<pid>.<rand>`) wrapped in a drop-cleanup guard.
pub fn open_exclusive_staging(
    target_path: &Path,
) -> std::io::Result<(StagingFileGuard, std::fs::File)> {
    if let Some(dir) = target_path.parent() {
        if !dir.as_os_str().is_empty() {
            create_private_dir_all(dir)?;
        }
    }
    let file_name = target_path.file_name().ok_or_else(|| {
        std::io::Error::new(std::io::ErrorKind::InvalidInput, "missing target file name")
    })?;
    let pid = std::process::id();
    for _ in 0..64 {
        let suffix = format!(".tmp.{pid}.{}", random_token());
        let mut candidate_name = file_name.to_os_string();
        candidate_name.push(&suffix);
        let candidate = if candidate_name.len() <= 240 {
            target_path.with_file_name(candidate_name)
        } else {
            target_path.with_file_name(format!(".nyx{suffix}"))
        };
        match open_exclusive_private_file(&candidate) {
            Ok(file) => return Ok((StagingFileGuard::new(candidate), file)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(std::io::Error::new(
        std::io::ErrorKind::AlreadyExists,
        "could not allocate unique staging file",
    ))
}

/// Atomically renames `tmp` over `target`, briefly retrying transient Windows sharing/permission locks.
pub fn rename_replace(tmp: &Path, target: &Path) -> std::io::Result<()> {
    for attempt in 0..=50 {
        match std::fs::rename(tmp, target) {
            Ok(()) => return Ok(()),
            Err(e)
                if attempt < 50
                    && (e.kind() == std::io::ErrorKind::PermissionDenied
                        || matches!(e.raw_os_error(), Some(5 | 32))) =>
            {
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            Err(e) => return Err(e),
        }
    }
    Err(std::io::Error::other("rename failed"))
}

/// Writes `data` to a randomized exclusive sibling temp file next to `path` and renames it over `path`, so a crash never leaves half a file.
pub fn write_atomic(path: &Path, data: &[u8]) -> std::io::Result<()> {
    use std::io::Write;
    let (mut guard, file) = open_exclusive_staging(path)?;
    {
        let mut f = file;
        f.write_all(data)?;
        f.flush()?;
    }
    rename_replace(guard.path(), path)?;
    guard.disarm();
    Ok(())
}

pub fn io_err(path: &Path, e: impl std::fmt::Display) -> String {
    format!("{}: {e}", path.display())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    #[cfg(unix)]
    pub(crate) fn perm_env_lock() -> std::sync::MutexGuard<'static, ()> {
        static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
        LOCK.lock().unwrap_or_else(|e| e.into_inner())
    }

    #[cfg(unix)]
    pub(crate) struct EnvVarGuard {
        key: &'static str,
        prev: Option<std::ffi::OsString>,
    }

    #[cfg(unix)]
    impl EnvVarGuard {
        pub(crate) fn set(key: &'static str, val: Option<&str>) -> Self {
            let prev = std::env::var_os(key);
            match val {
                Some(v) => std::env::set_var(key, v),
                None => std::env::remove_var(key),
            }
            Self { key, prev }
        }
    }

    #[cfg(unix)]
    impl Drop for EnvVarGuard {
        fn drop(&mut self) {
            match &self.prev {
                Some(v) => std::env::set_var(self.key, v),
                None => std::env::remove_var(self.key),
            }
        }
    }

    #[test]
    fn iso_round_trips_and_knows_leap_years() {
        for t in [0, 951_782_400, 1_782_864_495, 4_102_444_800] {
            assert_eq!(parse_iso(&iso(t)), Some(t), "{t}");
        }
        assert_eq!(iso(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(parse_iso("2026-13-01T00:00:00Z"), None);
        assert_eq!(parse_iso("garbage"), None);
    }

    #[test]
    fn ids_sort_by_time_and_differ() {
        let a = short_id();
        let b = short_id();
        assert_ne!(a, b);
        assert_eq!(a.len(), 15);
        assert!(b32(1000, 7) < b32(1001, 7));
        let mut seen = std::collections::HashSet::with_capacity(2000);
        for _ in 0..2000 {
            assert!(seen.insert(short_id()));
        }
    }

    #[test]
    fn slugs_are_folder_safe() {
        assert_eq!(slug("SOI TE modes: sweep!"), "soi-te-modes-sweep");
        assert_eq!(slug("..//"), "workflow");
        assert_eq!(ago(0, 90_000), "yesterday");
    }

    #[test]
    fn write_atomic_overwrites_cleanly_without_leftover_temps() {
        let dir = std::env::temp_dir().join(format!("nyx-store-atomic-{}", short_id()));
        let path = dir.join("manifest.json");
        write_atomic(&path, b"first").unwrap();
        write_atomic(&path, b"second").unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"second");
        let entries: Vec<_> = std::fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        assert_eq!(entries, ["manifest.json"]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn random_token_entropy_and_uniqueness() {
        assert_eq!(short_id().len(), 15);
        assert_eq!(run_suffix().len(), 3);

        let mut seen = std::collections::HashSet::with_capacity(1000);
        let mut nibble_mask = 0u16;
        let mut ones = 0usize;
        let mut total_bits = 0usize;

        for i in 0..1000 {
            let tok = random_token();
            assert_eq!(tok.len(), 32, "token must be 128-bit hex: {tok}");
            assert!(
                tok.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')),
                "token must be lowercase hex: {tok}"
            );
            assert!(seen.insert(tok.clone()), "collision on token {i}: {tok}");
            if i < 256 {
                for ch in tok.bytes() {
                    let nib = match ch {
                        b'0'..=b'9' => ch - b'0',
                        b'a'..=b'f' => ch - b'a' + 10,
                        _ => unreachable!(),
                    };
                    nibble_mask |= 1u16 << nib;
                    ones += nib.count_ones() as usize;
                    total_bits += 4;
                }
            }
        }
        assert_eq!(
            nibble_mask,
            u16::MAX,
            "all 16 hex digits must appear across sample"
        );
        assert!(
            ones * 100 >= total_bits * 35 && ones * 100 <= total_bits * 65,
            "unexpected bit popcount ratio: {ones}/{total_bits}"
        );
    }

    #[test]
    fn write_atomic_rejects_preplanted_temp_symlinks_and_stale_names_cleanly() {
        let dir = std::env::temp_dir().join(format!("nyx-store-preplant-{}", random_token()));
        create_private_dir_all(&dir).unwrap();

        let victim = dir.join("victim.txt");
        std::fs::write(&victim, b"untouched").unwrap();

        let stale_old = dir.join(format!("manifest.tmp{}-0", std::process::id()));
        let stale_static = dir.join("manifest.json.tmp");
        std::fs::write(&stale_old, b"stale-old").unwrap();
        std::fs::write(&stale_static, b"stale-static").unwrap();

        #[cfg(unix)]
        {
            let link_stale = dir.join("manifest.json.tmp.link");
            std::os::unix::fs::symlink(&victim, &link_stale).unwrap();
            let err = open_exclusive_private_file(&link_stale).unwrap_err();
            assert_eq!(err.kind(), std::io::ErrorKind::AlreadyExists);
            let dangling = dir.join("dangling.tmp");
            std::os::unix::fs::symlink(dir.join("does-not-exist"), &dangling).unwrap();
            let err_dangling = open_exclusive_private_file(&dangling).unwrap_err();
            assert_eq!(err_dangling.kind(), std::io::ErrorKind::AlreadyExists);
        }

        let err_existing = open_exclusive_private_file(&victim).unwrap_err();
        assert_eq!(err_existing.kind(), std::io::ErrorKind::AlreadyExists);

        let target = dir.join("manifest.json");
        write_atomic(&target, b"clean-write").unwrap();
        assert_eq!(std::fs::read(&target).unwrap(), b"clean-write");
        assert_eq!(std::fs::read(&victim).unwrap(), b"untouched");
        assert_eq!(std::fs::read(&stale_old).unwrap(), b"stale-old");
        assert_eq!(std::fs::read(&stale_static).unwrap(), b"stale-static");

        // Drop guard removes un-disarmed staging file automatically
        let staged_path = {
            let (guard, file) = open_exclusive_staging(&target).unwrap();
            let p = guard.path().to_path_buf();
            assert!(p
                .file_name()
                .unwrap()
                .to_string_lossy()
                .contains(&format!(".tmp.{}.", std::process::id())));
            assert!(p.exists());
            drop(file);
            drop(guard);
            p
        };
        assert!(
            !staged_path.exists(),
            "StagingFileGuard must remove dropped staging file"
        );

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(unix)]
    #[test]
    fn unix_permissions_default_to_0700_0600_and_adapt_to_setgid_and_env() {
        use std::os::unix::fs::PermissionsExt;
        let _lock = perm_env_lock();
        let _env_guard = EnvVarGuard::set("NYX_SHARED_GROUP", None);

        let base = std::env::temp_dir().join(format!("nyx-store-perms-{}", random_token()));
        create_private_dir_all(&base).unwrap();
        assert_eq!(
            std::fs::metadata(&base).unwrap().permissions().mode() & 0o7777,
            0o700
        );

        // 1. Personal mode defaults: 0o700 dirs / 0o600 files
        let personal_nested = base.join("personal/sub");
        create_private_dir_all(&personal_nested).unwrap();
        assert_eq!(
            std::fs::metadata(base.join("personal"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o700
        );
        assert_eq!(
            std::fs::metadata(&personal_nested)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o700
        );

        let personal_file = personal_nested.join("manifest.json");
        write_atomic(&personal_file, b"{}").unwrap();
        assert_eq!(
            std::fs::metadata(&personal_file)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );

        let personal_excl = personal_nested.join("workflow.lock");
        open_exclusive_private_file(&personal_excl).unwrap();
        assert_eq!(
            std::fs::metadata(&personal_excl)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o600
        );

        // 2. S_ISGID parent directory adapts to 0o2770 dirs / 0o660 files (o=0)
        let setgid_root = base.join("shared_setgid");
        std::fs::create_dir(&setgid_root).unwrap();
        std::fs::set_permissions(&setgid_root, std::fs::Permissions::from_mode(0o2770)).unwrap();
        assert_ne!(
            std::fs::metadata(&setgid_root)
                .unwrap()
                .permissions()
                .mode()
                & 0o2000,
            0
        );

        let shared_nested = setgid_root.join("wf/specs");
        create_private_dir_all(&shared_nested).unwrap();
        assert_eq!(
            std::fs::metadata(setgid_root.join("wf"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o2770
        );
        assert_eq!(
            std::fs::metadata(&shared_nested)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o2770
        );

        let shared_file = shared_nested.join("spec.nyx.json");
        write_atomic(&shared_file, b"{}").unwrap();
        assert_eq!(
            std::fs::metadata(&shared_file)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );

        let shared_excl = setgid_root.join("workflow.lock");
        open_exclusive_private_file(&shared_excl).unwrap();
        assert_eq!(
            std::fs::metadata(&shared_excl)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );

        let chmod_target = shared_nested.join("repaired.json");
        std::fs::write(&chmod_target, b"{}").unwrap();
        std::fs::set_permissions(&chmod_target, std::fs::Permissions::from_mode(0o644)).unwrap();
        set_private_file_mode(&chmod_target).unwrap();
        assert_eq!(
            std::fs::metadata(&chmod_target)
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o660
        );

        // 3. NYX_SHARED_GROUP=1 adapts even under non-setgid parent
        let _env_on = EnvVarGuard::set("NYX_SHARED_GROUP", Some("1"));
        let env_nested = base.join("env_shared/sub");
        create_private_dir_all(&env_nested).unwrap();
        assert_eq!(
            std::fs::metadata(base.join("env_shared"))
                .unwrap()
                .permissions()
                .mode()
                & 0o7777,
            0o2770
        );
        assert_eq!(
            std::fs::metadata(&env_nested).unwrap().permissions().mode() & 0o7777,
            0o2770
        );

        let env_file = env_nested.join("workspace.json");
        write_atomic(&env_file, b"{}").unwrap();
        assert_eq!(
            std::fs::metadata(&env_file).unwrap().permissions().mode() & 0o7777,
            0o660
        );

        let _ = std::fs::remove_dir_all(&base);
    }
}
