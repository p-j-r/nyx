//! The single-precision matrix copy used by the multigrid cycles, and a dot product.
//!
//! `Csr32` stores 4-byte indices and `f32` values: the cycle is only a preconditioner and its products are limited by memory bandwidth, so
//! single precision halves the traffic (the sums are still accumulated in double precision). The hierarchy itself is built on the library
//! matrix type `Csr<f64>`.

use crate::linalg::csr::RCsr;

const PAR_MIN_NNZ32: usize = 40_000;
const ROW_CHUNK32: usize = 512;

/// Compressed rows with 32-bit column indices and single-precision values, for matrix-vector
/// products that only need to be accurate to about 1e-7 (multigrid cycles used as a
/// preconditioner): 8 bytes per entry instead of 16, and these products are limited by memory
/// bandwidth. Products accumulate in double precision.
#[derive(Clone, Debug, Default)]
pub struct Csr32 {
    pub(super) nrows: usize,
    pub(super) indptr: Vec<usize>,
    pub(super) indices: Vec<u32>,
    pub(super) data: Vec<f32>,
}

impl Csr32 {
    /// Builds a validated `Csr32`, rejecting malformed row pointers, length mismatches, or out-of-range column indices.
    pub fn try_new(
        nrows: usize,
        ncols: usize,
        indptr: Vec<usize>,
        indices: Vec<u32>,
        data: Vec<f32>,
    ) -> Result<Self, &'static str> {
        if indptr.len() != nrows.checked_add(1).ok_or("nrows overflow")? {
            return Err("Csr32 indptr length != nrows + 1");
        }
        if indptr.first().copied() != Some(0) {
            return Err("Csr32 indptr[0] != 0");
        }
        for w in indptr.windows(2) {
            if w[0] > w[1] {
                return Err("Csr32 indptr is not monotonic");
            }
        }
        let nnz = *indptr.last().ok_or("empty indptr")?;
        if indices.len() != nnz || data.len() != nnz {
            return Err("Csr32 indices/data length != indptr[nrows]");
        }
        if indices.iter().any(|&c| (c as usize) >= ncols) {
            return Err("Csr32 column index out of bounds");
        }
        Ok(Self {
            nrows,
            indptr,
            indices,
            data,
        })
    }

    pub fn from_csr(a: &RCsr) -> Csr32 {
        Self::try_new(
            a.nrows(),
            a.ncols(),
            a.indptr().to_vec(),
            a.indices().to_vec(),
            a.values().iter().map(|&v| v as f32).collect(),
        )
        .expect("Csr32::from_csr received invalid RCsr")
    }
    pub fn nnz(&self) -> usize {
        self.indices.len()
    }
    #[inline]
    fn row_dot(&self, r: usize, x: &[f64]) -> f64 {
        let mut s = 0.0;
        for k in self.indptr[r]..self.indptr[r + 1] {
            s += self.data[k] as f64 * x[self.indices[k] as usize];
        }
        s
    }
    pub fn matvec_into(&self, x: &[f64], y: &mut [f64]) {
        let par = self.nnz() >= PAR_MIN_NNZ32 && crate::par::threads() > 1;
        crate::par::for_chunks_mut(y, ROW_CHUNK32, par, |ci, ys| {
            for (i, v) in ys.iter_mut().enumerate() {
                *v = self.row_dot(ci * ROW_CHUNK32 + i, x);
            }
        });
    }
    pub fn matvec(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.nrows];
        self.matvec_into(x, &mut y);
        y
    }
}

/// Dot product.
#[inline]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[cfg(test)]
mod tests {
    use super::Csr32;

    #[test]
    fn csr32_try_new_validates_invariants() {
        assert!(Csr32::try_new(2, 2, vec![0, 1, 2], vec![0, 1], vec![1.0, 2.0]).is_ok());
        assert!(Csr32::try_new(2, 2, vec![0, 1], vec![0], vec![1.0]).is_err());
        assert!(Csr32::try_new(2, 2, vec![0, 2, 1], vec![0], vec![1.0]).is_err());
        assert!(Csr32::try_new(1, 2, vec![0, 1], vec![2], vec![1.0]).is_err());
    }
}
