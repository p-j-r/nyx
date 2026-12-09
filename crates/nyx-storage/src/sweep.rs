// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Incremental in-place parameter-sweep HDF5 checkpointing and atomic Windows NTFS file replacement.

use crate::reader::{account_budget_bytes, attr_i64, attr_str, check_shape_budget};
use crate::ReadBudgetConfig;
use anyhow::{anyhow, bail, Context, Result};
use hdf5_pure::{make_f64_type, make_u8_type, AttrValue, Dataset, File, FileBuilder, MaxExtent};
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

/// Maximum tracked eigenmodes accepted in a sweep checkpoint (`SEC-23`).
#[cfg(not(miri))]
pub const MAX_SWEEP_MODES: usize = 4096;
/// Reduced mode limit under Miri so sweep checkpoint boundary tests run quickly.
#[cfg(miri)]
pub const MAX_SWEEP_MODES: usize = 32;
/// Maximum parameter columns accepted in a sweep checkpoint (`SEC-23`).
#[cfg(not(miri))]
pub const MAX_SWEEP_PARAMS: usize = 256;
/// Reduced parameter column limit under Miri.
#[cfg(miri)]
pub const MAX_SWEEP_PARAMS: usize = 16;
/// Maximum byte length of `@param_names_json` in a sweep checkpoint (`SEC-23`, 4 MiB).
#[cfg(not(miri))]
pub const MAX_SWEEP_PARAM_NAMES_JSON_BYTES: usize = 4 * 1024 * 1024;
/// Reduced JSON size limit under Miri (`1 KiB` instead of `4 MiB`).
#[cfg(miri)]
pub const MAX_SWEEP_PARAM_NAMES_JSON_BYTES: usize = 1024;

static STAGING_SEQ: AtomicU64 = AtomicU64::new(0);

fn next_staging_nonce() -> (u64, u128) {
    use std::collections::hash_map::RandomState;
    use std::hash::{BuildHasher, Hasher};
    let seq = STAGING_SEQ.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
    let mut h1 = RandomState::new().build_hasher();
    h1.write_u32(pid);
    h1.write_u64(seq);
    h1.write_u128(nanos);
    let hi = u128::from(h1.finish());
    let mut h2 = RandomState::new().build_hasher();
    h2.write_u128(hi);
    h2.write_u64(seq.wrapping_add(1));
    let lo = u128::from(h2.finish());
    (seq, (hi << 64) | lo)
}

#[cfg(unix)]
fn is_shared_group_context(path: &Path) -> bool {
    if std::env::var("NYX_SHARED_GROUP").ok().as_deref() == Some("1") {
        return true;
    }
    use std::os::unix::fs::PermissionsExt;
    let mut cur = if path.as_os_str().is_empty() { Path::new(".") } else { path };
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

pub(crate) fn create_private_dir_all(dir: &Path) -> std::io::Result<()> {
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

fn open_exclusive_private_file(path: &Path) -> std::io::Result<std::fs::File> {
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

/// Removes a temporary staging file on drop unless disarmed after a successful atomic rename.
pub(crate) struct StagingFileGuard(Option<PathBuf>);

impl StagingFileGuard {
    fn new(path: PathBuf) -> Self {
        Self(Some(path))
    }

    pub(crate) fn path(&self) -> &Path {
        self.0.as_deref().unwrap_or_else(|| Path::new(""))
    }

    pub(crate) fn disarm(&mut self) {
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

/// Computes a randomized sibling `.tmp.<pid>.<seq>.<nonce>` staging path in the same directory as `target_path`.
pub(crate) fn staging_path_for(target_path: &Path) -> Result<PathBuf> {
    let fname = target_path
        .file_name()
        .and_then(|n| n.to_str())
        .ok_or_else(|| anyhow!("target path {:?} has no valid UTF-8 filename", target_path))?;
    let (seq, nonce) = next_staging_nonce();
    let pid = std::process::id();
    let candidate = format!("{fname}.tmp.{pid}.{seq}.{nonce:032x}");
    if candidate.len() <= 240 {
        Ok(target_path.with_file_name(candidate))
    } else {
        Ok(target_path.with_file_name(format!(".nyx.tmp.{pid}.{seq}.{nonce:032x}")))
    }
}

pub(crate) fn open_exclusive_staging(target_path: &Path) -> Result<(StagingFileGuard, std::fs::File)> {
    if let Some(parent) = target_path.parent() {
        if !parent.as_os_str().is_empty() {
            create_private_dir_all(parent).with_context(|| format!("failed to create directory {:?}", parent))?;
        }
    }
    for _ in 0..64 {
        let tmp_path = staging_path_for(target_path)?;
        match open_exclusive_private_file(&tmp_path) {
            Ok(file) => return Ok((StagingFileGuard::new(tmp_path), file)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => {
                return Err(e).with_context(|| format!("failed to create staging file {:?}", tmp_path));
            }
        }
    }
    bail!("failed to allocate unique staging file for {:?}", target_path)
}

/// Atomically renames `staging_path` onto `target_path` (`MoveFileExW` semantics on Windows NTFS).
pub fn atomic_rename(staging_path: &Path, target_path: &Path) -> Result<()> {
    if let Some(parent) = target_path.parent() {
        if !parent.as_os_str().is_empty() {
            create_private_dir_all(parent).with_context(|| format!("failed to create directory {:?}", parent))?;
        }
    }
    for attempt in 0..=20 {
        match std::fs::rename(staging_path, target_path) {
            Ok(()) => return Ok(()),
            Err(e)
                if attempt < 20
                    && (e.kind() == std::io::ErrorKind::PermissionDenied
                        || matches!(e.raw_os_error(), Some(5 | 32))) =>
            {
                std::thread::sleep(std::time::Duration::from_millis(10));
            }
            Err(e) => {
                return Err(e).with_context(|| format!("atomic rename {:?} -> {:?} failed", staging_path, target_path));
            }
        }
    }
    bail!("atomic rename {:?} -> {:?} failed", staging_path, target_path)
}

/// Writes `bytes` to an exclusive randomized sibling staging file (`0o600` on Unix), flushes OS buffers,
/// closes the handle, and atomically renames into `target_path` so concurrent readers never see a torn file.
pub fn atomic_write_bytes(target_path: &Path, bytes: &[u8]) -> Result<()> {
    let (mut guard, file) = open_exclusive_staging(target_path)?;
    {
        let mut f = file;
        f.write_all(bytes).with_context(|| format!("failed to write staging file {:?}", guard.path()))?;
        f.sync_all().with_context(|| format!("failed to sync staging file {:?}", guard.path()))?;
    }
    atomic_rename(guard.path(), target_path)?;
    guard.disarm();
    Ok(())
}

/// Serializes `fb` into an exclusive randomized sibling staging file, syncs, and atomically renames onto `target_path`.
pub(crate) fn write_file_builder_atomic(fb: FileBuilder, target_path: &Path) -> Result<()> {
    let (mut guard, file) = open_exclusive_staging(target_path)?;
    {
        let mut f = file;
        fb.finish_to(&mut f).with_context(|| format!("failed to write staged HDF5 file {:?}", guard.path()))?;
        f.sync_all().with_context(|| format!("failed to sync staged HDF5 file {:?}", guard.path()))?;
    }
    atomic_rename(guard.path(), target_path)?;
    guard.disarm();
    Ok(())
}

/// One parameter-sweep evaluation point (`params` + complex mode eigenvalues).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SweepPoint {
    pub params: Vec<f64>,
    pub eig_re: Vec<f64>,
    pub eig_im: Vec<f64>,
}

/// Metadata for a parametric sweep sample skipped due to invalid geometry, meshing failure, or bad elements.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SkippedSweepPoint {
    pub index: usize,
    pub label: String,
    pub params: Vec<f64>,
    pub reason: String,
}

/// Incremental HDF5 parameter-sweep checkpoint store backed by unlimited rank-1 chunked datasets.
#[derive(Clone, Debug)]
pub struct SweepCheckpoint {
    path: PathBuf,
    param_names: Vec<String>,
    n_modes: usize,
    use_lzf: bool,
}

impl SweepCheckpoint {
    /// Default chunk size (in sweep points) along axis 0 for each 1D column dataset.
    pub const DEFAULT_CHUNK_POINTS: u64 = 16;

    /// Initializes a new `.h5` sweep checkpoint file atomically with unlimited chunked 1D columns:
    /// one dataset per entry in `param_names` plus `eig_re_<m>` and `eig_im_<m>` for `m in 0..n_modes`.
    pub fn create(path: &Path, param_names: &[&str], n_modes: usize) -> Result<Self> {
        Self::create_with_options(path, param_names, n_modes, false)
    }

    /// Initializes a new `.h5` sweep checkpoint file with optional `Shuffle + LZF` chunk compression.
    pub fn create_with_options(path: &Path, param_names: &[&str], n_modes: usize, use_lzf: bool) -> Result<Self> {
        if param_names.is_empty() {
            bail!("SweepCheckpoint requires at least one parameter column name");
        }
        if param_names.len() > MAX_SWEEP_PARAMS {
            bail!("SweepCheckpoint param count {} exceeds MAX_SWEEP_PARAMS ({})", param_names.len(), MAX_SWEEP_PARAMS);
        }
        if n_modes > MAX_SWEEP_MODES {
            bail!("SweepCheckpoint mode count {} exceeds MAX_SWEEP_MODES ({})", n_modes, MAX_SWEEP_MODES);
        }
        let owned_names: Vec<String> = param_names.iter().map(|&s| s.to_string()).collect();
        let params_json = serde_json::to_string(&owned_names)?;
        if params_json.len() > MAX_SWEEP_PARAM_NAMES_JSON_BYTES {
            bail!(
                "SweepCheckpoint param_names_json ({} B) exceeds MAX_SWEEP_PARAM_NAMES_JSON_BYTES ({})",
                params_json.len(),
                MAX_SWEEP_PARAM_NAMES_JSON_BYTES
            );
        }

        let mut fb = FileBuilder::new();
        fb.set_attr("format", AttrValue::VarLenString("nyx-sweep".into()));
        fb.set_attr("version", AttrValue::I64(1));
        fb.set_attr("param_names_json", AttrValue::VarLenString(params_json));
        fb.set_attr("n_modes", AttrValue::I64(n_modes as i64));
        fb.set_attr("n_points", AttrValue::I64(0));
        fb.set_attr("use_lzf", AttrValue::I64(i64::from(use_lzf)));

        let configure_col = |fb: &mut FileBuilder, col_name: &str| {
            let ds = fb
                .create_dataset(col_name)
                .with_dtype(make_f64_type())
                .with_shape(&[0])
                .with_maxshape(&[MaxExtent::Unlimited])
                .with_chunks(&[Self::DEFAULT_CHUNK_POINTS]);
            if use_lzf {
                ds.with_shuffle().with_lzf();
            }
        };

        for pname in &owned_names {
            configure_col(&mut fb, pname);
        }
        for m in 0..n_modes {
            configure_col(&mut fb, &format!("eig_re_{m}"));
            configure_col(&mut fb, &format!("eig_im_{m}"));
        }
        fb.create_dataset("skipped_jsonl")
            .with_dtype(make_u8_type())
            .with_shape(&[0])
            .with_maxshape(&[MaxExtent::Unlimited])
            .with_chunks(&[Self::DEFAULT_CHUNK_POINTS.max(4096)]);

        write_file_builder_atomic(fb, path)?;

        Ok(Self { path: path.to_path_buf(), param_names: owned_names, n_modes, use_lzf })
    }

    /// Opens an existing `.h5` sweep checkpoint file and reads its column schema under [`SEC-23`] bounds.
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open_streaming(path)?;
        let attrs = file.root().attrs()?;
        let format = attr_str(&attrs, "format")?;
        if format != "nyx-sweep" {
            bail!("unexpected sweep checkpoint format {:?}", format);
        }
        let params_json = attr_str(&attrs, "param_names_json")?;
        if params_json.len() > MAX_SWEEP_PARAM_NAMES_JSON_BYTES {
            bail!(
                "sweep checkpoint param_names_json ({} B) exceeds limit {} B",
                params_json.len(),
                MAX_SWEEP_PARAM_NAMES_JSON_BYTES
            );
        }
        let param_names: Vec<String> = serde_json::from_str(&params_json)?;
        if param_names.is_empty() || param_names.len() > MAX_SWEEP_PARAMS {
            bail!("sweep checkpoint param count {} out of bounds (1..={})", param_names.len(), MAX_SWEEP_PARAMS);
        }
        let raw_modes = attr_i64(&attrs, "n_modes")?;
        if raw_modes < 0 {
            bail!("negative n_modes {} in sweep checkpoint", raw_modes);
        }
        let n_modes = usize::try_from(raw_modes).map_err(|_| anyhow!("n_modes {} overflows usize", raw_modes))?;
        if n_modes > MAX_SWEEP_MODES {
            bail!("sweep checkpoint mode count {} exceeds limit {}", n_modes, MAX_SWEEP_MODES);
        }
        let use_lzf = attr_i64(&attrs, "use_lzf").unwrap_or(0) != 0;
        Ok(Self { path: path.to_path_buf(), param_names, n_modes, use_lzf })
    }

    /// Path to the backing `.h5` file.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Parameter column names in order.
    pub fn param_names(&self) -> &[String] {
        &self.param_names
    }

    /// Number of tracked eigenmodes per sweep point.
    pub fn n_modes(&self) -> usize {
        self.n_modes
    }

    /// Whether `Shuffle + LZF` chunk compression was configured on this checkpoint.
    pub fn use_lzf(&self) -> bool {
        self.use_lzf
    }

    /// Appends a single solved sweep point in place via `File::open_rw`.
    pub fn append_point(&self, point: &SweepPoint) -> Result<()> {
        self.append_points(std::slice::from_ref(point))
    }

    /// Appends one or more solved sweep points in place via `File::open_rw`.
    /// Uses immediate `Dataset::append` for unfiltered columns when no staged metadata update is needed,
    /// or transactional `append_staged` + `commit()` (updating `@n_points`) for all configurations.
    pub fn append_points(&self, points: &[SweepPoint]) -> Result<()> {
        if points.is_empty() {
            return Ok(());
        }
        for (idx, pt) in points.iter().enumerate() {
            if pt.params.len() != self.param_names.len() {
                bail!("sweep point {} has {} params, expected {}", idx, pt.params.len(), self.param_names.len());
            }
            if pt.eig_re.len() != self.n_modes || pt.eig_im.len() != self.n_modes {
                bail!(
                    "sweep point {} has ({}, {}) eigenvalues, expected {}",
                    idx,
                    pt.eig_re.len(),
                    pt.eig_im.len(),
                    self.n_modes
                );
            }
        }

        let session = File::open_rw(&self.path)?;
        let cur_len = session.dataset(&self.param_names[0])?.shape()?.first().copied().unwrap_or(0);
        let new_len = cur_len.checked_add(points.len() as u64).ok_or_else(|| anyhow!("sweep point count overflow"))?;

        for (p_idx, pname) in self.param_names.iter().enumerate() {
            let vals: Vec<f64> = points.iter().map(|pt| pt.params[p_idx]).collect();
            let mut ds = session.dataset(pname)?;
            ds.append_staged(|b| {
                b.append_f64(&vals);
            })?;
        }
        for m in 0..self.n_modes {
            let re_vals: Vec<f64> = points.iter().map(|pt| pt.eig_re[m]).collect();
            let im_vals: Vec<f64> = points.iter().map(|pt| pt.eig_im[m]).collect();
            session.dataset(&format!("eig_re_{m}"))?.append_staged(|b| {
                b.append_f64(&re_vals);
            })?;
            session.dataset(&format!("eig_im_{m}"))?.append_staged(|b| {
                b.append_f64(&im_vals);
            })?;
        }
        session.root().set_attr("n_points", AttrValue::I64(new_len as i64))?;
        session.commit()?;
        drop(session);
        Ok(())
    }

    /// Reads all stored sweep points back in streaming mode with [`ReadBudgetConfig`] enforcement.
    pub fn read_points(&self) -> Result<Vec<SweepPoint>> {
        self.read_points_with_budget(ReadBudgetConfig::default())
    }

    /// Reads all stored sweep points back under an explicit [`ReadBudgetConfig`].
    pub fn read_points_with_budget(&self, budget: ReadBudgetConfig) -> Result<Vec<SweepPoint>> {
        if self.param_names.len() > MAX_SWEEP_PARAMS {
            bail!(
                "sweep checkpoint param count {} exceeds MAX_SWEEP_PARAMS ({})",
                self.param_names.len(),
                MAX_SWEEP_PARAMS
            );
        }
        if self.n_modes > MAX_SWEEP_MODES {
            bail!("sweep checkpoint mode count {} exceeds MAX_SWEEP_MODES ({})", self.n_modes, MAX_SWEEP_MODES);
        }
        let file = File::open_streaming(&self.path)?;
        let mut total_bytes = 0u64;
        let mut read_col = |name: &str| -> Result<Vec<f64>> {
            let ds: Dataset = file.dataset(name)?;
            let elem_bytes = ds.element_size()?.max(1);
            if let Some(chunk_dims) = ds.chunk_shape()? {
                let chunk_elems = chunk_dims
                    .iter()
                    .try_fold(1u64, |acc, &d| acc.checked_mul(d))
                    .ok_or_else(|| anyhow!("chunk shape overflow on sweep column '{}'", name))?;
                let chunk_bytes = chunk_elems
                    .checked_mul(elem_bytes)
                    .ok_or_else(|| anyhow!("chunk byte size overflow on sweep column '{}'", name))?;
                if chunk_bytes > budget.max_dataset_bytes {
                    bail!(
                        "sweep column '{}' chunk size ({} B) exceeds read budget {} B",
                        name,
                        chunk_bytes,
                        budget.max_dataset_bytes
                    );
                }
            }
            let shape = ds.shape()?;
            let elems = check_shape_budget(&shape, elem_bytes.max(8), budget.max_dataset_bytes)
                .with_context(|| format!("sweep column '{}'", name))?;
            let bytes = elems.checked_mul(8).ok_or_else(|| anyhow!("byte size overflow"))?;
            account_budget_bytes(&mut total_bytes, bytes, budget.max_total_result_bytes, name)?;
            Ok(ds.read_f64()?)
        };

        let mut param_cols = Vec::with_capacity(self.param_names.len());
        for pname in &self.param_names {
            param_cols.push(read_col(pname)?);
        }
        let n_pts = param_cols.first().map_or(0, Vec::len);
        for (i, col) in param_cols.iter().enumerate() {
            if col.len() != n_pts {
                bail!("sweep column '{}' length {} != {}", self.param_names[i], col.len(), n_pts);
            }
        }

        let mut re_cols = Vec::with_capacity(self.n_modes);
        let mut im_cols = Vec::with_capacity(self.n_modes);
        for m in 0..self.n_modes {
            let rc = read_col(&format!("eig_re_{m}"))?;
            let ic = read_col(&format!("eig_im_{m}"))?;
            if rc.len() != n_pts || ic.len() != n_pts {
                bail!("eigenvalue column {} length mismatch ({}, {}) vs {}", m, rc.len(), ic.len(), n_pts);
            }
            re_cols.push(rc);
            im_cols.push(ic);
        }

        let mut out = Vec::with_capacity(n_pts);
        for row in 0..n_pts {
            let params = param_cols.iter().map(|c| c[row]).collect();
            let eig_re = re_cols.iter().map(|c| c[row]).collect();
            let eig_im = im_cols.iter().map(|c| c[row]).collect();
            out.push(SweepPoint { params, eig_re, eig_im });
        }
        Ok(out)
    }

    /// Returns the committed number of solved points (`@n_points`).
    pub fn n_points(&self) -> Result<u64> {
        let file = File::open_streaming(&self.path)?;
        let attrs = file.root().attrs()?;
        Ok(attr_i64(&attrs, "n_points").unwrap_or(0).max(0) as u64)
    }

    /// Returns the committed number of skipped points (`@n_skipped`, or `0` on legacy files).
    pub fn n_skipped(&self) -> Result<u64> {
        let file = File::open_streaming(&self.path)?;
        let attrs = file.root().attrs()?;
        Ok(attr_i64(&attrs, "n_skipped").unwrap_or(0).max(0) as u64)
    }

    /// Appends one skipped sweep point (`skipped_invalid_geometry`) to root metadata cleanly in place.
    pub fn record_skipped(&self, skipped: &SkippedSweepPoint) -> Result<()> {
        self.record_skipped_batch(std::slice::from_ref(skipped))
    }

    /// Appends one or more skipped sweep points atomically via `File::open_rw` + `append_staged` + `commit()`.
    pub fn record_skipped_batch(&self, items: &[SkippedSweepPoint]) -> Result<()> {
        if items.is_empty() {
            return Ok(());
        }
        for (i, item) in items.iter().enumerate() {
            if item.params.len() != self.param_names.len() {
                bail!("skipped point {} has {} params, expected {}", i, item.params.len(), self.param_names.len());
            }
        }

        let session = File::open_rw(&self.path)?;
        if let Ok(mut ds) = session.dataset("skipped_jsonl") {
            let mut ndjson = Vec::with_capacity(items.len() * 64);
            for item in items {
                serde_json::to_writer(&mut ndjson, item)?;
                ndjson.push(b'\n');
            }
            let cur_skipped = attr_i64(&session.root().attrs()?, "n_skipped").unwrap_or(0).max(0) as u64;
            let new_skipped =
                cur_skipped.checked_add(items.len() as u64).ok_or_else(|| anyhow!("skipped count overflow"))?;
            ds.append_staged(|b| {
                b.append_raw(&ndjson);
            })?;
            session.root().set_attr("n_skipped", AttrValue::I64(new_skipped as i64))?;
            session.commit()?;
            drop(session);
            return Ok(());
        }
        drop(session);

        // Fallback for legacy sweep checkpoints created without `skipped_jsonl`.
        let mut existing = self.read_skipped()?;
        existing.extend(items.iter().cloned());
        let encoded = serde_json::to_string(&existing)?;
        let n_skipped = existing.len() as i64;
        let session = File::open_rw(&self.path)?;
        session.root().set_attr("n_skipped", AttrValue::I64(n_skipped))?;
        session.root().set_attr("skipped_json", AttrValue::VarLenString(encoded))?;
        session.commit()?;
        drop(session);
        Ok(())
    }

    /// Reads all recorded skipped sweep points (empty vector on checkpoints with no skipped entries).
    pub fn read_skipped(&self) -> Result<Vec<SkippedSweepPoint>> {
        let file = File::open_streaming(&self.path)?;
        if let Ok(ds) = file.dataset("skipped_jsonl") {
            let bytes = ds.read_u8()?;
            if bytes.is_empty() {
                return Ok(Vec::new());
            }
            let text = std::str::from_utf8(&bytes).context("invalid UTF-8 in skipped_jsonl")?;
            let mut out = Vec::new();
            for line in text.lines() {
                let trimmed = line.trim();
                if !trimmed.is_empty() {
                    out.push(serde_json::from_str::<SkippedSweepPoint>(trimmed)?);
                }
            }
            return Ok(out);
        }
        let attrs = file.root().attrs()?;
        let Ok(raw) = attr_str(&attrs, "skipped_json") else {
            return Ok(Vec::new());
        };
        let list: Vec<SkippedSweepPoint> = serde_json::from_str(&raw)?;
        Ok(list)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sweep_checkpoint_streams_points_and_skipped_invalid_geometry_cleanly() {
        for (tag, use_lzf) in [("lzf", true), ("raw", false)] {
            let dir = std::env::temp_dir().join(format!("nyx-storage-sweep-{tag}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            let path = dir.join("qmc_ckpt.h5");

            let ckpt = SweepCheckpoint::create_with_options(&path, &["gap_um", "eps_r"], 1, use_lzf).unwrap();
            assert_eq!(ckpt.n_points().unwrap(), 0);
            assert_eq!(ckpt.n_skipped().unwrap(), 0);

            ckpt.append_point(&SweepPoint { params: vec![5.0, 11.45], eig_re: vec![1.2], eig_im: vec![0.01] }).unwrap();
            ckpt.record_skipped(&SkippedSweepPoint {
                index: 1,
                label: "qmc-0001".into(),
                params: vec![0.0, 11.45],
                reason: "gap_um <= 0 invalid geometry".into(),
            })
            .unwrap();
            ckpt.record_skipped_batch(&[
                SkippedSweepPoint {
                    index: 2,
                    label: "qmc-0002".into(),
                    params: vec![-1.0, 11.45],
                    reason: "negative gap".into(),
                },
                SkippedSweepPoint {
                    index: 3,
                    label: "qmc-0003".into(),
                    params: vec![1.0, 0.0],
                    reason: "eps_r <= 0".into(),
                },
            ])
            .unwrap();
            ckpt.append_points(&[
                SweepPoint { params: vec![7.5, 11.70], eig_re: vec![2.3], eig_im: vec![0.02] },
                SweepPoint { params: vec![9.0, 11.90], eig_re: vec![3.4], eig_im: vec![0.03] },
            ])
            .unwrap();

            let reopened = SweepCheckpoint::open(&path).unwrap();
            assert_eq!(reopened.n_points().unwrap(), 3);
            assert_eq!(reopened.n_skipped().unwrap(), 3);
            let pts = reopened.read_points().unwrap();
            assert_eq!(pts.len(), 3);
            assert_eq!(pts[0].params, vec![5.0, 11.45]);
            assert_eq!(pts[1].params, vec![7.5, 11.70]);
            assert_eq!(pts[2].params, vec![9.0, 11.90]);
            let skipped = reopened.read_skipped().unwrap();
            assert_eq!(skipped.len(), 3);
            assert_eq!(skipped[0].label, "qmc-0001");
            assert_eq!(skipped[1].label, "qmc-0002");
            assert_eq!(skipped[2].label, "qmc-0003");
            assert!(skipped[0].reason.contains("invalid geometry"));

            let _ = std::fs::remove_dir_all(&dir);
        }
    }

    #[test]
    fn staging_path_is_randomized_and_atomic_write_ignores_preplanted_static_tmp() {
        let dir = std::env::temp_dir().join(format!("nyx-storage-staging-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        create_private_dir_all(&dir).unwrap();

        let target = dir.join("result.xdmf");
        let p1 = staging_path_for(&target).unwrap();
        let p2 = staging_path_for(&target).unwrap();
        assert_ne!(p1, p2);
        let name1 = p1.file_name().unwrap().to_string_lossy();
        assert!(
            name1.contains(&format!("result.xdmf.tmp.{}.", std::process::id())),
            "unexpected staging name: {name1}"
        );
        assert!(!name1.ends_with(".tmp"));

        // Pre-plant legacy static `<fname>.tmp` and verify atomic_write_bytes never touches it
        let static_tmp = dir.join("result.xdmf.tmp");
        std::fs::write(&static_tmp, b"preplanted").unwrap();
        atomic_write_bytes(&target, b"<Xdmf/>").unwrap();
        assert_eq!(std::fs::read(&target).unwrap(), b"<Xdmf/>");
        assert_eq!(std::fs::read(&static_tmp).unwrap(), b"preplanted");

        // StagingFileGuard cleans up on drop when not disarmed
        let dropped_stage = {
            let (guard, f) = open_exclusive_staging(&target).unwrap();
            let p = guard.path().to_path_buf();
            assert!(p.exists());
            drop(f);
            drop(guard);
            p
        };
        assert!(!dropped_stage.exists());

        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            assert_eq!(std::fs::metadata(&dir).unwrap().permissions().mode() & 0o7777, 0o700);
            let victim = dir.join("victim.txt");
            std::fs::write(&victim, b"untouched").unwrap();
            let link_tmp = dir.join("ckpt.h5.tmp");
            std::os::unix::fs::symlink(&victim, &link_tmp).unwrap();
            let h5 = dir.join("ckpt.h5");
            SweepCheckpoint::create(&h5, &["w"], 1).unwrap();
            assert_eq!(std::fs::read(&victim).unwrap(), b"untouched");
            assert_eq!(std::fs::metadata(&target).unwrap().permissions().mode() & 0o7777, 0o600);
            assert_eq!(std::fs::metadata(&h5).unwrap().permissions().mode() & 0o7777, 0o600);

            let shared = dir.join("shared_setgid");
            std::fs::create_dir(&shared).unwrap();
            std::fs::set_permissions(&shared, std::fs::Permissions::from_mode(0o2770)).unwrap();
            let shared_xdmf = shared.join("sub/out.xdmf");
            atomic_write_bytes(&shared_xdmf, b"<Xdmf/>").unwrap();
            assert_eq!(std::fs::metadata(shared.join("sub")).unwrap().permissions().mode() & 0o7777, 0o2770);
            assert_eq!(std::fs::metadata(&shared_xdmf).unwrap().permissions().mode() & 0o7777, 0o660);
        }

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn sweep_checkpoint_open_enforces_mode_param_and_json_limits() {
        let dir = std::env::temp_dir().join(format!("nyx-storage-sweep-bounds-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        // Excessive n_modes (> 4096)
        let bad_modes = dir.join("bad_modes.h5");
        let mut fb = FileBuilder::new();
        fb.set_attr("format", AttrValue::VarLenString("nyx-sweep".into()));
        fb.set_attr("param_names_json", AttrValue::VarLenString("[\"w\"]".into()));
        fb.set_attr("n_modes", AttrValue::I64((MAX_SWEEP_MODES + 1) as i64));
        write_file_builder_atomic(fb, &bad_modes).unwrap();
        let err_m = SweepCheckpoint::open(&bad_modes).unwrap_err().to_string();
        assert!(err_m.contains("mode count"), "{err_m}");

        // Excessive param_names (> 256)
        let bad_params = dir.join("bad_params.h5");
        let many: Vec<String> = (0..=MAX_SWEEP_PARAMS).map(|i| format!("p{i}")).collect();
        let mut fb = FileBuilder::new();
        fb.set_attr("format", AttrValue::VarLenString("nyx-sweep".into()));
        fb.set_attr("param_names_json", AttrValue::VarLenString(serde_json::to_string(&many).unwrap()));
        fb.set_attr("n_modes", AttrValue::I64(1));
        write_file_builder_atomic(fb, &bad_params).unwrap();
        let err_p = SweepCheckpoint::open(&bad_params).unwrap_err().to_string();
        assert!(err_p.contains("param count"), "{err_p}");

        // Oversized param_names_json (> 4 MiB)
        let bad_json = dir.join("bad_json.h5");
        let huge = format!("[\"{}\"]", "a".repeat(MAX_SWEEP_PARAM_NAMES_JSON_BYTES + 16));
        let mut fb = FileBuilder::new();
        fb.set_attr("format", AttrValue::VarLenString("nyx-sweep".into()));
        fb.set_attr("param_names_json", AttrValue::VarLenString(huge));
        fb.set_attr("n_modes", AttrValue::I64(1));
        write_file_builder_atomic(fb, &bad_json).unwrap();
        let err_j = SweepCheckpoint::open(&bad_json).unwrap_err().to_string();
        assert!(err_j.contains("param_names_json"), "{err_j}");

        // create_with_options rejects out-of-bounds params / modes as well
        let too_many_refs: Vec<&str> = many.iter().map(|s| s.as_str()).collect();
        assert!(SweepCheckpoint::create(&dir.join("never.h5"), &too_many_refs, 0).is_err());
        assert!(SweepCheckpoint::create(&dir.join("never2.h5"), &["w"], MAX_SWEEP_MODES + 1).is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn read_points_with_budget_enforces_chunk_and_cumulative_bytes() {
        let dir = std::env::temp_dir().join(format!("nyx-storage-sweep-budget-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        // 1. Cumulative column bytes exceed max_total_result_bytes even when each single column fits max_dataset_bytes.
        let path = dir.join("cum.h5");
        let ckpt = SweepCheckpoint::create(&path, &["w", "h"], 2).unwrap();
        for i in 0..8 {
            ckpt.append_point(&SweepPoint {
                params: vec![i as f64, i as f64 * 2.0],
                eig_re: vec![1.0, 2.0],
                eig_im: vec![0.0, 0.0],
            })
            .unwrap();
        }
        // 6 columns * 8 floats * 8 B = 384 B; each column = 64 B.
        let tight_total =
            ReadBudgetConfig { max_dataset_bytes: 256, max_total_result_bytes: 200, ..ReadBudgetConfig::default() };
        let err_cum = ckpt.read_points_with_budget(tight_total).unwrap_err().to_string();
        assert!(err_cum.contains("cumulative result size"), "{err_cum}");

        // 2. Chunk byte size > budget.max_dataset_bytes even when logical shape is small.
        let chunk_path = dir.join("big_chunk.h5");
        let mut fb = FileBuilder::new();
        fb.set_attr("format", AttrValue::VarLenString("nyx-sweep".into()));
        fb.set_attr("param_names_json", AttrValue::VarLenString("[\"w\"]".into()));
        fb.set_attr("n_modes", AttrValue::I64(0));
        fb.create_dataset("w").with_f64_data(&[1.0, 2.0]).with_maxshape(&[MaxExtent::Unlimited]).with_chunks(&[64]); // 64 * 8 = 512 B chunk, while dataset itself is only 2 * 8 = 16 B
        write_file_builder_atomic(fb, &chunk_path).unwrap();
        let reopened = SweepCheckpoint::open(&chunk_path).unwrap();
        let tight_chunk =
            ReadBudgetConfig { max_dataset_bytes: 256, max_total_result_bytes: 1024, ..ReadBudgetConfig::default() };
        let err_chunk = reopened.read_points_with_budget(tight_chunk).unwrap_err().to_string();
        assert!(err_chunk.contains("chunk size"), "{err_chunk}");

        let _ = std::fs::remove_dir_all(&dir);
    }
}
