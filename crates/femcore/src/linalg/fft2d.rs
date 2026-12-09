// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-Rust radix-2/4 iterative Cooley-Tukey 1D/2D FFT, orthogonal DCT-II/III and DST-II/III,
//! and precomputed 2D cosine [`StaticGridGreenTable`] for cell-centered power-of-two grids.
//!
//! All 2D transforms are separable along the contiguous `y` axis and transposed `x` axis using
//! [`crate::linalg::par`] deterministic chunking so outputs are `0-ULP` independent of `NYX_THREADS`.
//! Two-dimensional arrays of shape `(nx, ny)` use row-major indexing `ix * ny + iy`.

use crate::linalg::par;
use crate::linalg::scalar::C64;
use std::f64::consts::PI;

/// 1D boundary parity on a dimensionless `[0, 1]` interval with cell-centered samples
/// `x_i = (i + 0.5) / M` for `i = 0..M`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BoxParity1d {
    /// Odd reflection across boundaries (`DST-II` / `DST-III`), modes `m = 1..=M`.
    Dirichlet,
    /// Even reflection across boundaries (`DCT-II` / `DCT-III`), modes `m = 0..M`.
    Neumann,
}

impl BoxParity1d {
    /// Image reflection sign (`+1.0` for `Neumann`, `-1.0` for `Dirichlet`).
    #[inline]
    pub const fn sign(self) -> f64 {
        match self {
            Self::Dirichlet => -1.0,
            Self::Neumann => 1.0,
        }
    }

    /// Returns `true` when `self` is [`BoxParity1d::Dirichlet`].
    #[inline]
    pub const fn is_dirichlet(self) -> bool {
        matches!(self, Self::Dirichlet)
    }

    /// Returns `true` when `self` is [`BoxParity1d::Neumann`].
    #[inline]
    pub const fn is_neumann(self) -> bool {
        matches!(self, Self::Neumann)
    }
}

/// 2D separable boundary parity across `(x, y)` on a rectangular box `[0, 1]^2`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BoxParity2d {
    /// Dirichlet in `x`, Dirichlet in `y`.
    DD,
    /// Neumann in `x`, Dirichlet in `y`.
    ND,
    /// Dirichlet in `x`, Neumann in `y`.
    DN,
    /// Neumann in `x`, Neumann in `y`.
    NN,
}

impl BoxParity2d {
    /// Constructs a 2D parity from separate `x` and `y` axis parities.
    #[inline]
    pub const fn from_axes(px: BoxParity1d, py: BoxParity1d) -> Self {
        match (px, py) {
            (BoxParity1d::Dirichlet, BoxParity1d::Dirichlet) => Self::DD,
            (BoxParity1d::Neumann, BoxParity1d::Dirichlet) => Self::ND,
            (BoxParity1d::Dirichlet, BoxParity1d::Neumann) => Self::DN,
            (BoxParity1d::Neumann, BoxParity1d::Neumann) => Self::NN,
        }
    }

    /// Boundary parity along the `x` axis (row index `ix = 0..nx`).
    #[inline]
    pub const fn parity_x(self) -> BoxParity1d {
        match self {
            Self::DD | Self::DN => BoxParity1d::Dirichlet,
            Self::ND | Self::NN => BoxParity1d::Neumann,
        }
    }

    /// Boundary parity along the `y` axis (column index `iy = 0..ny`).
    #[inline]
    pub const fn parity_y(self) -> BoxParity1d {
        match self {
            Self::DD | Self::ND => BoxParity1d::Dirichlet,
            Self::DN | Self::NN => BoxParity1d::Neumann,
        }
    }

    /// Image reflection sign along the `x` axis (`+1.0` Neumann, `-1.0` Dirichlet).
    #[inline]
    pub const fn sign_x(self) -> f64 {
        self.parity_x().sign()
    }

    /// Image reflection sign along the `y` axis (`+1.0` Neumann, `-1.0` Dirichlet).
    #[inline]
    pub const fn sign_y(self) -> f64 {
        self.parity_y().sign()
    }
}

#[derive(Debug, Clone, Copy)]
struct FftStage {
    radix: usize,
    m: usize,
    q: usize,
    twiddle_offset: usize,
}

/// Reusable iterative radix-2/4 Stockham complex FFT plan for power-of-two length `N >= 1`.
#[derive(Debug, Clone)]
pub struct FftPlan1d {
    len: usize,
    stages: Vec<FftStage>,
    twiddles: Vec<C64>,
}

impl FftPlan1d {
    /// Builds a Stockham radix-2/4 plan for power-of-two length `len >= 1`.
    pub fn new(len: usize) -> Self {
        assert!(
            len >= 1 && len.is_power_of_two(),
            "FftPlan1d length must be a power of two >= 1, got {len}"
        );
        let log2 = len.trailing_zeros() as usize;
        let mut stages = Vec::with_capacity(log2.div_ceil(2));
        let mut twiddles = Vec::new();
        let mut m = 1usize;

        if log2 % 2 == 1 {
            let q = len / 2;
            stages.push(FftStage {
                radix: 2,
                m: 1,
                q,
                twiddle_offset: twiddles.len(),
            });
            m = 2;
        }

        while m < len {
            let radix = 4usize;
            let q = len / (radix * m);
            let twiddle_offset = twiddles.len();
            if m > 1 {
                let denom = (radix * m) as f64;
                for j in 0..m {
                    for p in 1..4usize {
                        let angle = -2.0 * PI * ((j * p) as f64) / denom;
                        let (s, c) = angle.sin_cos();
                        twiddles.push(C64::new(c, s));
                    }
                }
            }
            stages.push(FftStage {
                radix,
                m,
                q,
                twiddle_offset,
            });
            m *= 4;
        }

        Self {
            len,
            stages,
            twiddles,
        }
    }

    /// Transform length `N`.
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Always `false` since valid transform lengths are `>= 1`.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Forward unnormalized DFT `X_k = sum_n x_n exp(-i 2 pi k n / N)` in-place.
    pub fn forward(&self, data: &mut [C64], scratch: &mut [C64]) {
        self.execute(data, scratch, false);
    }

    /// Inverse unnormalized DFT `x_n = sum_k X_k exp(+i 2 pi k n / N)` in-place.
    pub fn inverse_unscaled(&self, data: &mut [C64], scratch: &mut [C64]) {
        self.execute(data, scratch, true);
    }

    /// Normalized inverse DFT `x_n = (1/N) sum_k X_k exp(+i 2 pi k n / N)` in-place.
    pub fn inverse(&self, data: &mut [C64], scratch: &mut [C64]) {
        self.execute(data, scratch, true);
        if self.len > 1 {
            let inv_n = 1.0 / (self.len as f64);
            for v in data.iter_mut() {
                *v = v.scale(inv_n);
            }
        }
    }

    fn execute(&self, data: &mut [C64], scratch: &mut [C64], inverse: bool) {
        assert_eq!(
            data.len(),
            self.len,
            "FftPlan1d data length {} != plan length {}",
            data.len(),
            self.len
        );
        assert!(
            scratch.len() >= self.len,
            "FftPlan1d scratch length {} < plan length {}",
            scratch.len(),
            self.len
        );
        if self.len <= 1 {
            return;
        }

        let mut in_data = true;
        let scratch = &mut scratch[..self.len];
        for stage in &self.stages {
            let (src, dst): (&[C64], &mut [C64]) = if in_data {
                (data, scratch)
            } else {
                (scratch, data)
            };
            match stage.radix {
                2 => stockham_radix2(
                    src,
                    dst,
                    stage.m,
                    stage.q,
                    &self.twiddles[stage.twiddle_offset..],
                    inverse,
                ),
                4 => stockham_radix4(
                    src,
                    dst,
                    stage.m,
                    stage.q,
                    &self.twiddles[stage.twiddle_offset..],
                    inverse,
                ),
                r => unreachable!("unexpected Stockham radix {r}"),
            }
            in_data = !in_data;
        }

        if !in_data {
            data.copy_from_slice(scratch);
        }
    }
}

#[inline]
fn stockham_radix2(
    src: &[C64],
    dst: &mut [C64],
    m: usize,
    q: usize,
    twiddles: &[C64],
    inverse: bool,
) {
    let stride_in = q * m;
    if m == 1 {
        for k in 0..q {
            let a0 = src[k];
            let a1 = src[stride_in + k];
            dst[2 * k] = a0 + a1;
            dst[2 * k + 1] = a0 - a1;
        }
        return;
    }

    if inverse {
        for k in 0..q {
            let s0 = &src[k * m..k * m + m];
            let s1 = &src[stride_in + k * m..stride_in + k * m + m];
            let (d0, d1) = dst[k * 2 * m..(k + 1) * 2 * m].split_at_mut(m);
            for j in 0..m {
                let a0 = s0[j];
                let a1 = twiddles[j].conj() * s1[j];
                d0[j] = a0 + a1;
                d1[j] = a0 - a1;
            }
        }
    } else {
        for k in 0..q {
            let s0 = &src[k * m..k * m + m];
            let s1 = &src[stride_in + k * m..stride_in + k * m + m];
            let (d0, d1) = dst[k * 2 * m..(k + 1) * 2 * m].split_at_mut(m);
            for j in 0..m {
                let a0 = s0[j];
                let a1 = twiddles[j] * s1[j];
                d0[j] = a0 + a1;
                d1[j] = a0 - a1;
            }
        }
    }
}

#[inline]
fn stockham_radix4(
    src: &[C64],
    dst: &mut [C64],
    m: usize,
    q: usize,
    twiddles: &[C64],
    inverse: bool,
) {
    let stride_in = q * m;
    if m == 1 {
        if inverse {
            for k in 0..q {
                let a0 = src[k];
                let a1 = src[stride_in + k];
                let a2 = src[2 * stride_in + k];
                let a3 = src[3 * stride_in + k];
                let t0 = a0 + a2;
                let t1 = a0 - a2;
                let t2 = a1 + a3;
                let t3 = a1 - a3;
                let it3 = C64::new(-t3.im, t3.re);
                let out = &mut dst[4 * k..4 * k + 4];
                out[0] = t0 + t2;
                out[1] = t1 + it3;
                out[2] = t0 - t2;
                out[3] = t1 - it3;
            }
        } else {
            for k in 0..q {
                let a0 = src[k];
                let a1 = src[stride_in + k];
                let a2 = src[2 * stride_in + k];
                let a3 = src[3 * stride_in + k];
                let t0 = a0 + a2;
                let t1 = a0 - a2;
                let t2 = a1 + a3;
                let t3 = a1 - a3;
                let it3 = C64::new(t3.im, -t3.re);
                let out = &mut dst[4 * k..4 * k + 4];
                out[0] = t0 + t2;
                out[1] = t1 + it3;
                out[2] = t0 - t2;
                out[3] = t1 - it3;
            }
        }
        return;
    }

    if inverse {
        for k in 0..q {
            let base_in = k * m;
            let s0 = &src[base_in..base_in + m];
            let s1 = &src[stride_in + base_in..stride_in + base_in + m];
            let s2 = &src[2 * stride_in + base_in..2 * stride_in + base_in + m];
            let s3 = &src[3 * stride_in + base_in..3 * stride_in + base_in + m];
            let out = &mut dst[k * 4 * m..(k + 1) * 4 * m];
            for j in 0..m {
                let tw = &twiddles[3 * j..3 * j + 3];
                let a0 = s0[j];
                let a1 = tw[0].conj() * s1[j];
                let a2 = tw[1].conj() * s2[j];
                let a3 = tw[2].conj() * s3[j];
                let t0 = a0 + a2;
                let t1 = a0 - a2;
                let t2 = a1 + a3;
                let t3 = a1 - a3;
                let it3 = C64::new(-t3.im, t3.re);
                out[j] = t0 + t2;
                out[m + j] = t1 + it3;
                out[2 * m + j] = t0 - t2;
                out[3 * m + j] = t1 - it3;
            }
        }
    } else {
        for k in 0..q {
            let base_in = k * m;
            let s0 = &src[base_in..base_in + m];
            let s1 = &src[stride_in + base_in..stride_in + base_in + m];
            let s2 = &src[2 * stride_in + base_in..2 * stride_in + base_in + m];
            let s3 = &src[3 * stride_in + base_in..3 * stride_in + base_in + m];
            let out = &mut dst[k * 4 * m..(k + 1) * 4 * m];
            for j in 0..m {
                let tw = &twiddles[3 * j..3 * j + 3];
                let a0 = s0[j];
                let a1 = tw[0] * s1[j];
                let a2 = tw[1] * s2[j];
                let a3 = tw[2] * s3[j];
                let t0 = a0 + a2;
                let t1 = a0 - a2;
                let t2 = a1 + a3;
                let t3 = a1 - a3;
                let it3 = C64::new(t3.im, -t3.re);
                out[j] = t0 + t2;
                out[m + j] = t1 + it3;
                out[2 * m + j] = t0 - t2;
                out[3 * m + j] = t1 - it3;
            }
        }
    }
}

/// Executes an in-place 1D complex FFT of power-of-two length `N >= 1`.
///
/// Forward (`inverse = false`): `X_k = sum_n x_n exp(-i 2 pi k n / N)`.
/// Inverse (`inverse = true`): `x_n = (1/N) sum_k X_k exp(+i 2 pi k n / N)`.
pub fn fft_1d(data: &mut [C64], inverse: bool) {
    let plan = FftPlan1d::new(data.len());
    let mut scratch = vec![C64::ZERO; data.len()];
    if inverse {
        plan.inverse(data, &mut scratch);
    } else {
        plan.forward(data, &mut scratch);
    }
}

/// Reusable O(M log M) plan for orthogonal `DCT-II` / `DCT-III` (`Neumann`) and
/// `DST-II` / `DST-III` (`Dirichlet`) on power-of-two lengths `M >= 1`.
#[derive(Debug, Clone)]
pub struct DctPlan1d {
    len: usize,
    fft_half: Option<FftPlan1d>,
    fft_full: FftPlan1d,
    unpack_w: Vec<C64>,
    dct_w: Vec<C64>,
    inv_sqrt_m: f64,
    sqrt_2_over_m: f64,
}

impl DctPlan1d {
    /// Builds a reusable orthogonal 1D DCT/DST plan for power-of-two length `len >= 1`.
    pub fn new(len: usize) -> Self {
        assert!(
            len >= 1 && len.is_power_of_two(),
            "DctPlan1d length must be a power of two >= 1, got {len}"
        );
        let fft_full = FftPlan1d::new(len);
        let inv_sqrt_m = (1.0 / (len as f64)).sqrt();
        let sqrt_2_over_m = (2.0 / (len as f64)).sqrt();

        if len == 1 {
            return Self {
                len,
                fft_half: None,
                fft_full,
                unpack_w: Vec::new(),
                dct_w: Vec::new(),
                inv_sqrt_m,
                sqrt_2_over_m,
            };
        }

        let k = len / 2;
        let fft_half = Some(FftPlan1d::new(k));
        let unpack_w = (0..=k)
            .map(|m| {
                let angle = -2.0 * PI * (m as f64) / (len as f64);
                let (s, c) = angle.sin_cos();
                C64::new(c, s)
            })
            .collect();
        let dct_w = (0..=len)
            .map(|m| {
                let angle = -PI * (m as f64) / (2.0 * (len as f64));
                let (s, c) = angle.sin_cos();
                C64::new(c, s)
            })
            .collect();

        Self {
            len,
            fft_half,
            fft_full,
            unpack_w,
            dct_w,
            inv_sqrt_m,
            sqrt_2_over_m,
        }
    }

    /// Transform length `M`.
    #[inline]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Always `false` since valid transform lengths are `>= 1`.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Required scratch length (in `C64` elements) for real `*_with_scratch` methods.
    #[inline]
    pub fn scratch_len_real(&self) -> usize {
        self.len / 2
    }

    /// Required scratch length (in `C64` elements) for complex `*_c64_with_scratch` methods.
    #[inline]
    pub fn scratch_len_c64(&self) -> usize {
        self.len
    }

    /// Orthogonal forward `DCT-II` (`Neumann`) in-place on a real slice.
    pub fn dct2_real(&self, data: &mut [f64]) {
        let s = self.scratch_len_real();
        let mut buf = vec![C64::ZERO; s];
        let mut scratch = vec![C64::ZERO; s];
        self.dct2_real_with_scratch(data, &mut buf, &mut scratch);
    }

    /// Orthogonal inverse `DCT-III` (`Neumann`) in-place on a real slice.
    pub fn idct2_real(&self, data: &mut [f64]) {
        let s = self.scratch_len_real();
        let mut buf = vec![C64::ZERO; s];
        let mut scratch = vec![C64::ZERO; s];
        self.idct2_real_with_scratch(data, &mut buf, &mut scratch);
    }

    /// Orthogonal forward `DST-II` (`Dirichlet`) in-place on a real slice.
    pub fn dst2_real(&self, data: &mut [f64]) {
        let s = self.scratch_len_real();
        let mut buf = vec![C64::ZERO; s];
        let mut scratch = vec![C64::ZERO; s];
        self.dst2_real_with_scratch(data, &mut buf, &mut scratch);
    }

    /// Orthogonal inverse `DST-III` (`Dirichlet`) in-place on a real slice.
    pub fn idst2_real(&self, data: &mut [f64]) {
        let s = self.scratch_len_real();
        let mut buf = vec![C64::ZERO; s];
        let mut scratch = vec![C64::ZERO; s];
        self.idst2_real_with_scratch(data, &mut buf, &mut scratch);
    }

    /// Dispatches a real 1D transform for `parity` (`Dirichlet`/`Neumann`) and direction (`forward`).
    pub fn transform_real(&self, parity: BoxParity1d, forward: bool, data: &mut [f64]) {
        let s = self.scratch_len_real();
        let mut buf = vec![C64::ZERO; s];
        let mut scratch = vec![C64::ZERO; s];
        self.transform_real_with_scratch(parity, forward, data, &mut buf, &mut scratch);
    }

    /// Dispatches a complex 1D transform for `parity` (`Dirichlet`/`Neumann`) and direction (`forward`).
    pub fn transform_c64(&self, parity: BoxParity1d, forward: bool, data: &mut [C64]) {
        let s = self.scratch_len_c64();
        let mut buf = vec![C64::ZERO; s];
        let mut scratch = vec![C64::ZERO; s];
        self.transform_c64_with_scratch(parity, forward, data, &mut buf, &mut scratch);
    }

    /// Allocation-free real `DCT-II` (`Neumann`) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len() / 2`.
    pub fn dct2_real_with_scratch(&self, data: &mut [f64], buf: &mut [C64], scratch: &mut [C64]) {
        let m_len = self.len;
        assert_eq!(data.len(), m_len);
        if m_len == 1 {
            return;
        }
        let k = m_len / 2;
        assert!(buf.len() >= k && scratch.len() >= k);
        let buf = &mut buf[..k];
        let scratch = &mut scratch[..k];

        if m_len == 2 {
            buf[0] = C64::new(data[0], data[1]);
        } else {
            let k2 = k / 2;
            for n in 0..k2 {
                buf[n] = C64::new(data[4 * n], data[4 * n + 2]);
            }
            for n in k2..k {
                let i_even = 2 * m_len - 4 * n - 1;
                let i_odd = 2 * m_len - 4 * n - 3;
                buf[n] = C64::new(data[i_even], data[i_odd]);
            }
        }

        self.fft_half
            .as_ref()
            .expect("fft_half present for M >= 2")
            .forward(buf, scratch);

        let e0 = buf[0].re;
        let o0 = buf[0].im;
        data[0] = self.inv_sqrt_m * (e0 + o0);
        data[k] = self.inv_sqrt_m * (e0 - o0);

        for m in 1..k {
            let a = buf[m];
            let b = buf[k - m].conj();
            let e_m = C64::new(0.5 * (a.re + b.re), 0.5 * (a.im + b.im));
            let o_m = C64::new(0.5 * (a.im - b.im), -0.5 * (a.re - b.re));
            let v_m = e_m + self.unpack_w[m] * o_m;
            let t_m = self.dct_w[m] * v_m;
            data[m] = self.sqrt_2_over_m * t_m.re;
            data[m_len - m] = -self.sqrt_2_over_m * t_m.im;
        }
    }

    /// Allocation-free real `DCT-III` (`Neumann` inverse) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len() / 2`.
    pub fn idct2_real_with_scratch(&self, data: &mut [f64], buf: &mut [C64], scratch: &mut [C64]) {
        let m_len = self.len;
        assert_eq!(data.len(), m_len);
        if m_len == 1 {
            return;
        }
        let k = m_len / 2;
        assert!(buf.len() >= k && scratch.len() >= k);
        let buf = &mut buf[..k];
        let scratch = &mut scratch[..k];

        let c0 = self.inv_sqrt_m * data[0];
        let ck_scaled = self.inv_sqrt_m * data[k];
        buf[0] = C64::new(c0 + ck_scaled, c0 - ck_scaled);

        for m in 1..k {
            let cm = self.sqrt_2_over_m * data[m];
            let cmm = self.sqrt_2_over_m * data[m_len - m];
            scratch[m] = (self.dct_w[m].conj() * C64::new(cm, -cmm)).scale(0.5);
        }

        for m in 1..k {
            let vm = scratch[m];
            let vkm_conj = scratch[k - m].conj();
            let two_e = vm + vkm_conj;
            let two_o = self.unpack_w[m].conj() * (vm - vkm_conj);
            buf[m] = C64::new(two_e.re - two_o.im, two_e.im + two_o.re);
        }

        self.fft_half
            .as_ref()
            .expect("fft_half present for M >= 2")
            .inverse_unscaled(buf, scratch);

        if m_len == 2 {
            data[0] = buf[0].re;
            data[1] = buf[0].im;
        } else {
            let k2 = k / 2;
            for n in 0..k2 {
                data[4 * n] = buf[n].re;
                data[4 * n + 2] = buf[n].im;
            }
            for n in k2..k {
                let i_even = 2 * m_len - 4 * n - 1;
                let i_odd = 2 * m_len - 4 * n - 3;
                data[i_even] = buf[n].re;
                data[i_odd] = buf[n].im;
            }
        }
    }

    /// Allocation-free real `DST-II` (`Dirichlet`) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len() / 2`.
    pub fn dst2_real_with_scratch(&self, data: &mut [f64], buf: &mut [C64], scratch: &mut [C64]) {
        assert_eq!(data.len(), self.len);
        if self.len == 1 {
            return;
        }
        for i in (1..self.len).step_by(2) {
            data[i] = -data[i];
        }
        self.dct2_real_with_scratch(data, buf, scratch);
        data.reverse();
    }

    /// Allocation-free real `DST-III` (`Dirichlet` inverse) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len() / 2`.
    pub fn idst2_real_with_scratch(&self, data: &mut [f64], buf: &mut [C64], scratch: &mut [C64]) {
        assert_eq!(data.len(), self.len);
        if self.len == 1 {
            return;
        }
        data.reverse();
        self.idct2_real_with_scratch(data, buf, scratch);
        for i in (1..self.len).step_by(2) {
            data[i] = -data[i];
        }
    }

    /// Allocation-free real 1D transform dispatch (`parity`, `forward`).
    pub fn transform_real_with_scratch(
        &self,
        parity: BoxParity1d,
        forward: bool,
        data: &mut [f64],
        buf: &mut [C64],
        scratch: &mut [C64],
    ) {
        match (parity, forward) {
            (BoxParity1d::Neumann, true) => self.dct2_real_with_scratch(data, buf, scratch),
            (BoxParity1d::Neumann, false) => self.idct2_real_with_scratch(data, buf, scratch),
            (BoxParity1d::Dirichlet, true) => self.dst2_real_with_scratch(data, buf, scratch),
            (BoxParity1d::Dirichlet, false) => self.idst2_real_with_scratch(data, buf, scratch),
        }
    }

    /// Allocation-free complex `DCT-II` (`Neumann`) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len()`.
    pub fn dct2_c64_with_scratch(&self, data: &mut [C64], buf: &mut [C64], scratch: &mut [C64]) {
        let m_len = self.len;
        assert_eq!(data.len(), m_len);
        if m_len == 1 {
            return;
        }
        let k = m_len / 2;
        assert!(buf.len() >= m_len && scratch.len() >= m_len);
        let buf = &mut buf[..m_len];
        let scratch = &mut scratch[..m_len];

        for n in 0..k {
            buf[n] = data[2 * n];
            buf[m_len - 1 - n] = data[2 * n + 1];
        }
        self.fft_full.forward(buf, scratch);

        data[0] = buf[0].scale(self.inv_sqrt_m);
        let half_scale = 0.5 * self.sqrt_2_over_m;
        for m in 1..m_len {
            let wm = self.dct_w[m];
            let p = wm * buf[m];
            let q = wm.conj() * buf[m_len - m];
            data[m] = (p + q).scale(half_scale);
        }
    }

    /// Allocation-free complex `DCT-III` (`Neumann` inverse) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len()`.
    pub fn idct2_c64_with_scratch(&self, data: &mut [C64], buf: &mut [C64], scratch: &mut [C64]) {
        let m_len = self.len;
        assert_eq!(data.len(), m_len);
        if m_len == 1 {
            return;
        }
        let k = m_len / 2;
        assert!(buf.len() >= m_len && scratch.len() >= m_len);
        let buf = &mut buf[..m_len];
        let scratch = &mut scratch[..m_len];

        buf[0] = data[0].scale(self.inv_sqrt_m);
        let half_scale = 0.5 * self.sqrt_2_over_m;
        for m in 1..m_len {
            let cm = data[m].scale(half_scale);
            let cmm = data[m_len - m].scale(half_scale);
            // cm - i * cmm = (cm.re + cmm.im) + i * (cm.im - cmm.re)
            let diff = C64::new(cm.re + cmm.im, cm.im - cmm.re);
            buf[m] = self.dct_w[m].conj() * diff;
        }
        self.fft_full.inverse_unscaled(buf, scratch);

        for n in 0..k {
            data[2 * n] = buf[n];
            data[2 * n + 1] = buf[m_len - 1 - n];
        }
    }

    /// Allocation-free complex `DST-II` (`Dirichlet`) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len()`.
    pub fn dst2_c64_with_scratch(&self, data: &mut [C64], buf: &mut [C64], scratch: &mut [C64]) {
        assert_eq!(data.len(), self.len);
        if self.len == 1 {
            return;
        }
        for i in (1..self.len).step_by(2) {
            data[i] = -data[i];
        }
        self.dct2_c64_with_scratch(data, buf, scratch);
        data.reverse();
    }

    /// Allocation-free complex `DST-III` (`Dirichlet` inverse) using caller-supplied `buf` and `scratch`
    /// of length `>= self.len()`.
    pub fn idst2_c64_with_scratch(&self, data: &mut [C64], buf: &mut [C64], scratch: &mut [C64]) {
        assert_eq!(data.len(), self.len);
        if self.len == 1 {
            return;
        }
        data.reverse();
        self.idct2_c64_with_scratch(data, buf, scratch);
        for i in (1..self.len).step_by(2) {
            data[i] = -data[i];
        }
    }

    /// Allocation-free complex 1D transform dispatch (`parity`, `forward`).
    pub fn transform_c64_with_scratch(
        &self,
        parity: BoxParity1d,
        forward: bool,
        data: &mut [C64],
        buf: &mut [C64],
        scratch: &mut [C64],
    ) {
        match (parity, forward) {
            (BoxParity1d::Neumann, true) => self.dct2_c64_with_scratch(data, buf, scratch),
            (BoxParity1d::Neumann, false) => self.idct2_c64_with_scratch(data, buf, scratch),
            (BoxParity1d::Dirichlet, true) => self.dst2_c64_with_scratch(data, buf, scratch),
            (BoxParity1d::Dirichlet, false) => self.idst2_c64_with_scratch(data, buf, scratch),
        }
    }
}

/// Orthogonal 1D `DCT-II` (`Neumann` forward) in-place on power-of-two real slice `data`.
pub fn dct2_1d(data: &mut [f64]) {
    DctPlan1d::new(data.len()).dct2_real(data);
}

/// Orthogonal 1D `DCT-III` (`Neumann` inverse = exact transpose) in-place on power-of-two real slice `data`.
pub fn idct2_1d(data: &mut [f64]) {
    DctPlan1d::new(data.len()).idct2_real(data);
}

/// Orthogonal 1D `DST-II` (`Dirichlet` forward) in-place on power-of-two real slice `data`.
pub fn dst2_1d(data: &mut [f64]) {
    DctPlan1d::new(data.len()).dst2_real(data);
}

/// Orthogonal 1D `DST-III` (`Dirichlet` inverse = exact transpose) in-place on power-of-two real slice `data`.
pub fn idst2_1d(data: &mut [f64]) {
    DctPlan1d::new(data.len()).idst2_real(data);
}

/// Orthogonal 1D real transform in-place for `parity` (`Dirichlet`/`Neumann`) and direction (`forward`).
pub fn transform_1d(parity: BoxParity1d, forward: bool, data: &mut [f64]) {
    DctPlan1d::new(data.len()).transform_real(parity, forward, data);
}

/// Orthogonal 1D complex transform in-place (`C`-linear extension of `transform_1d`).
pub fn transform_1d_c64(parity: BoxParity1d, forward: bool, data: &mut [C64]) {
    DctPlan1d::new(data.len()).transform_c64(parity, forward, data);
}

/// Cache-blocked parallel transpose from `src` (`nrows x ncols`) into `dst` (`ncols x nrows`).
fn transpose_blocked<T: Copy + Send + Sync>(
    src: &[T],
    dst: &mut [T],
    nrows: usize,
    ncols: usize,
    chunk_cols: usize,
    parallel: bool,
) {
    const TILE: usize = 16;
    par::for_chunks_mut(dst, chunk_cols * nrows, parallel, |ci, out_cols| {
        let col0 = ci * chunk_cols;
        let n_out = out_cols.len() / nrows;
        for r_base in (0..nrows).step_by(TILE) {
            let r_end = (r_base + TILE).min(nrows);
            for c_base in (0..n_out).step_by(TILE) {
                let c_end = (c_base + TILE).min(n_out);
                for r in r_base..r_end {
                    let src_row = &src[r * ncols + col0..r * ncols + col0 + n_out];
                    for c_loc in c_base..c_end {
                        out_cols[c_loc * nrows + r] = src_row[c_loc];
                    }
                }
            }
        }
    });
}

trait TransformScalar: Copy + Send + Sync {
    const ZERO: Self;
    fn scratch_len(plan: &DctPlan1d) -> usize;
    fn transform_1d_with_scratch(
        plan: &DctPlan1d,
        parity: BoxParity1d,
        forward: bool,
        data: &mut [Self],
        buf: &mut [C64],
        scratch: &mut [C64],
    );
}

impl TransformScalar for f64 {
    const ZERO: Self = 0.0;

    #[inline]
    fn scratch_len(plan: &DctPlan1d) -> usize {
        plan.scratch_len_real()
    }

    #[inline]
    fn transform_1d_with_scratch(
        plan: &DctPlan1d,
        parity: BoxParity1d,
        forward: bool,
        data: &mut [Self],
        buf: &mut [C64],
        scratch: &mut [C64],
    ) {
        plan.transform_real_with_scratch(parity, forward, data, buf, scratch);
    }
}

impl TransformScalar for C64 {
    const ZERO: Self = C64::new(0.0, 0.0);

    #[inline]
    fn scratch_len(plan: &DctPlan1d) -> usize {
        plan.scratch_len_c64()
    }

    #[inline]
    fn transform_1d_with_scratch(
        plan: &DctPlan1d,
        parity: BoxParity1d,
        forward: bool,
        data: &mut [Self],
        buf: &mut [C64],
        scratch: &mut [C64],
    ) {
        plan.transform_c64_with_scratch(parity, forward, data, buf, scratch);
    }
}

fn transform_2d_impl<T: TransformScalar>(
    parity: BoxParity2d,
    nx: usize,
    ny: usize,
    forward: bool,
    data: &mut [T],
    parallel: bool,
) {
    assert!(
        nx >= 1 && nx.is_power_of_two(),
        "nx must be a power of two >= 1, got {nx}"
    );
    assert!(
        ny >= 1 && ny.is_power_of_two(),
        "ny must be a power of two >= 1, got {ny}"
    );
    assert_eq!(
        data.len(),
        nx * ny,
        "2D transform buffer length {} != nx*ny ({nx}*{ny})",
        data.len()
    );
    if nx == 1 && ny == 1 {
        return;
    }

    let py = parity.parity_y();
    let px = parity.parity_x();

    if nx == 1 {
        let plan_y = DctPlan1d::new(ny);
        let slen = T::scratch_len(&plan_y);
        let mut buf = vec![C64::ZERO; slen];
        let mut scratch = vec![C64::ZERO; slen];
        T::transform_1d_with_scratch(&plan_y, py, forward, data, &mut buf, &mut scratch);
        return;
    }
    if ny == 1 {
        let plan_x = DctPlan1d::new(nx);
        let slen = T::scratch_len(&plan_x);
        let mut buf = vec![C64::ZERO; slen];
        let mut scratch = vec![C64::ZERO; slen];
        T::transform_1d_with_scratch(&plan_x, px, forward, data, &mut buf, &mut scratch);
        return;
    }

    let plan_y = DctPlan1d::new(ny);
    let plan_x = DctPlan1d::new(nx);
    let slen_y = T::scratch_len(&plan_y);
    let slen_x = T::scratch_len(&plan_x);

    let chunk_rows = (2048 / ny).clamp(1, 64);
    par::for_chunks_mut(data, chunk_rows * ny, parallel, |_, chunk_slice| {
        let mut buf = vec![C64::ZERO; slen_y];
        let mut scratch = vec![C64::ZERO; slen_y];
        for row in chunk_slice.chunks_exact_mut(ny) {
            T::transform_1d_with_scratch(&plan_y, py, forward, row, &mut buf, &mut scratch);
        }
    });

    let mut work = vec![T::ZERO; ny * nx];
    let chunk_cols = (2048 / nx).clamp(1, 64);
    transpose_blocked(data, &mut work, nx, ny, chunk_cols, parallel);

    par::for_chunks_mut(&mut work, chunk_cols * nx, parallel, |_, chunk_slice| {
        let mut buf = vec![C64::ZERO; slen_x];
        let mut scratch = vec![C64::ZERO; slen_x];
        for col in chunk_slice.chunks_exact_mut(nx) {
            T::transform_1d_with_scratch(&plan_x, px, forward, col, &mut buf, &mut scratch);
        }
    });

    transpose_blocked(&work, data, ny, nx, chunk_rows, parallel);
}

fn transform_2d_real_impl(
    parity: BoxParity2d,
    nx: usize,
    ny: usize,
    forward: bool,
    data: &mut [f64],
    parallel: bool,
) {
    transform_2d_impl::<f64>(parity, nx, ny, forward, data, parallel);
}

fn transform_2d_c64_impl(
    parity: BoxParity2d,
    nx: usize,
    ny: usize,
    forward: bool,
    data: &mut [C64],
    parallel: bool,
) {
    transform_2d_impl::<C64>(parity, nx, ny, forward, data, parallel);
}

/// Separable 2D real orthogonal DCT/DST transform in-place on row-major `nx x ny` data (`ix * ny + iy`).
///
/// Runs in parallel via [`crate::linalg::par`] with deterministic chunking (`0-ULP` across thread counts).
pub fn transform_2d_real(
    parity: BoxParity2d,
    nx: usize,
    ny: usize,
    forward: bool,
    data: &mut [f64],
) {
    let parallel = par::worth_parallel_typed::<f64>(nx.saturating_mul(ny));
    transform_2d_real_impl(parity, nx, ny, forward, data, parallel);
}

/// Separable 2D complex-linear orthogonal DCT/DST transform in-place on row-major `nx x ny` data (`ix * ny + iy`).
///
/// Runs in parallel via [`crate::linalg::par`] with deterministic chunking (`0-ULP` across thread counts).
pub fn transform_2d_c64(
    parity: BoxParity2d,
    nx: usize,
    ny: usize,
    forward: bool,
    data: &mut [C64],
) {
    let parallel = par::worth_parallel_typed::<C64>(nx.saturating_mul(ny));
    transform_2d_c64_impl(parity, nx, ny, forward, data, parallel);
}

/// Precomputed 2D cosine lookup table for exact spectral evaluation of
/// `F_parity^T diag(w) F_parity` between any two cell centers `(ix, iy)` and `(jx, jy)`
/// on an `nx x ny` power-of-two grid.
///
/// Stores `(2 * nx + 1) * (2 * ny + 1)` entries `T(dx, dy)` in row-major order so the
/// 4-term lookup [`StaticGridGreenTable::eval`] reproduces the exact modal sum to machine precision
/// across all four [`BoxParity2d`] modes (`DD`, `ND`, `DN`, `NN`) including corner and boundary cells.
#[derive(Debug, Clone)]
pub struct StaticGridGreenTable {
    parity: BoxParity2d,
    nx: usize,
    ny: usize,
    stride: usize,
    table: Vec<f64>,
}

#[inline]
fn axis_gamma_num(k: usize, n: usize, parity: BoxParity1d) -> f64 {
    match parity {
        BoxParity1d::Neumann => {
            if k == 0 {
                1.0
            } else {
                2.0
            }
        }
        BoxParity1d::Dirichlet => {
            if k + 1 == n {
                1.0
            } else {
                2.0
            }
        }
    }
}

#[inline]
fn pack_even_cosine_pair(
    r0: &[f64],
    r1: Option<&[f64]>,
    n: usize,
    parity: BoxParity1d,
    buf: &mut [C64],
) {
    let n2 = 2 * n;
    let im_at = |idx: usize| r1.map_or(0.0, |s| s[idx]);
    match parity {
        BoxParity1d::Neumann => {
            buf[0] = C64::new(r0[0], im_at(0));
            buf[n] = C64::ZERO;
            for m in 1..n {
                let v = C64::new(0.5 * r0[m], 0.5 * im_at(m));
                buf[m] = v;
                buf[n2 - m] = v;
            }
        }
        BoxParity1d::Dirichlet => {
            buf[0] = C64::ZERO;
            buf[n] = C64::new(r0[n - 1], im_at(n - 1));
            for m in 1..n {
                let v = C64::new(0.5 * r0[m - 1], 0.5 * im_at(m - 1));
                buf[m] = v;
                buf[n2 - m] = v;
            }
        }
    }
}

/// Evaluates `sum_k src[r, k] * cos(m_k * pi * d / n)` for `d = 0..=n` across all `nrows` rows
/// of `src` (`nrows x n`) into `dst` (`nrows x (n + 1)`) using paired 2n-point real-in-complex FFTs.
fn eval_cosine_rows(
    src: &[f64],
    dst: &mut [f64],
    nrows: usize,
    n: usize,
    parity: BoxParity1d,
    parallel: bool,
) {
    let n2 = 2 * n;
    let n1 = n + 1;
    let fft = FftPlan1d::new(n2);
    let rows_per_chunk = (((2048 / n1).clamp(2, 64)) / 2) * 2;
    par::for_chunks_mut(dst, rows_per_chunk * n1, parallel, |ci, chunk_dst| {
        let row_start = ci * rows_per_chunk;
        let chunk_rows = chunk_dst.len() / n1;
        let mut buf = vec![C64::ZERO; n2];
        let mut scratch = vec![C64::ZERO; n2];
        let n_pairs = chunk_rows / 2;
        for pair in 0..n_pairs {
            let r0_idx = row_start + 2 * pair;
            let r1_idx = r0_idx + 1;
            let r0 = &src[r0_idx * n..(r0_idx + 1) * n];
            let r1 = &src[r1_idx * n..(r1_idx + 1) * n];
            pack_even_cosine_pair(r0, Some(r1), n, parity, &mut buf);
            fft.forward(&mut buf, &mut scratch);
            let d0 = &mut chunk_dst[2 * pair * n1..(2 * pair + 1) * n1];
            for d in 0..=n {
                d0[d] = buf[d].re;
            }
            let d1 = &mut chunk_dst[(2 * pair + 1) * n1..(2 * pair + 2) * n1];
            for d in 0..=n {
                d1[d] = buf[d].im;
            }
        }
        if chunk_rows % 2 == 1 {
            let local_row = chunk_rows - 1;
            let r_idx = row_start + local_row;
            debug_assert!(r_idx < nrows);
            let r0 = &src[r_idx * n..(r_idx + 1) * n];
            pack_even_cosine_pair(r0, None, n, parity, &mut buf);
            fft.forward(&mut buf, &mut scratch);
            let d_out = &mut chunk_dst[local_row * n1..(local_row + 1) * n1];
            for d in 0..=n {
                d_out[d] = buf[d].re;
            }
        }
    });
}

impl StaticGridGreenTable {
    /// Builds a [`StaticGridGreenTable`] from row-major `nx * ny` `modal_weights`
    /// where index `kx * ny + ky` corresponds to `mx = 0..nx` (`Neumann`) or `mx = 1..=nx`
    /// (`Dirichlet`), and similarly for `y`.
    pub fn new(parity: BoxParity2d, nx: usize, ny: usize, modal_weights: &[f64]) -> Self {
        Self::try_new(parity, nx, ny, modal_weights)
            .unwrap_or_else(|msg| panic!("StaticGridGreenTable::new: {msg}"))
    }

    /// Fallible constructor for [`StaticGridGreenTable`].
    pub fn try_new(
        parity: BoxParity2d,
        nx: usize,
        ny: usize,
        modal_weights: &[f64],
    ) -> Result<Self, String> {
        if nx < 1 || !nx.is_power_of_two() {
            return Err(format!("nx must be a power of two >= 1, got {nx}"));
        }
        if ny < 1 || !ny.is_power_of_two() {
            return Err(format!("ny must be a power of two >= 1, got {ny}"));
        }
        let expected = nx
            .checked_mul(ny)
            .ok_or_else(|| format!("grid size {nx} * {ny} overflows usize"))?;
        if modal_weights.len() != expected {
            return Err(format!(
                "modal_weights length {} does not match nx*ny ({nx}*{ny} = {expected})",
                modal_weights.len()
            ));
        }

        let parallel = par::worth_parallel_typed::<f64>(4 * expected);
        Ok(Self::build_with_par(
            parity,
            nx,
            ny,
            modal_weights,
            parallel,
        ))
    }

    fn build_with_par(
        parity: BoxParity2d,
        nx: usize,
        ny: usize,
        modal_weights: &[f64],
        parallel: bool,
    ) -> Self {
        let px = parity.parity_x();
        let py = parity.parity_y();
        let nx1 = nx + 1;
        let ny1 = ny + 1;
        let n2x = 2 * nx;
        let n2y = 2 * ny;

        // Pre-scale weights by 0.25 * gamma_x(kx) * gamma_y(ky) in a single pass.
        let mut w_scaled = vec![0.0_f64; nx * ny];
        let inv_nx_ny = 0.25 / ((nx as f64) * (ny as f64));
        let chunk_w = (2048 / ny).clamp(1, 64);
        par::for_chunks_mut(&mut w_scaled, chunk_w * ny, parallel, |ci, dst_rows| {
            let kx0 = ci * chunk_w;
            let n_rows = dst_rows.len() / ny;
            for local_kx in 0..n_rows {
                let kx = kx0 + local_kx;
                let gx = axis_gamma_num(kx, nx, px) * inv_nx_ny;
                let src = &modal_weights[kx * ny..(kx + 1) * ny];
                let dst = &mut dst_rows[local_kx * ny..(local_kx + 1) * ny];
                for ky in 0..ny {
                    let gy = axis_gamma_num(ky, ny, py);
                    dst[ky] = src[ky] * (gx * gy);
                }
            }
        });

        // Pass 1: evaluate cosine sum along y for dy = 0..=ny.
        let mut mid = vec![0.0_f64; nx * ny1];
        eval_cosine_rows(&w_scaled, &mut mid, nx, ny, py, parallel);

        // Transpose mid (nx x ny1) -> mid_t (ny1 x nx).
        let mut mid_t = vec![0.0_f64; ny1 * nx];
        let chunk_cols_t = (2048 / nx).clamp(1, 64);
        transpose_blocked(&mid, &mut mid_t, nx, ny1, chunk_cols_t, parallel);

        // Pass 2: evaluate cosine sum along x for dx = 0..=nx across dy = 0..=ny.
        let mut half = vec![0.0_f64; ny1 * nx1];
        eval_cosine_rows(&mid_t, &mut half, ny1, nx, px, parallel);

        // Expand quarter-domain `half` (ny1 x nx1) into full mirrored `(2*nx + 1) x (2*ny + 1)` table.
        let stride = 2 * ny + 1;
        let mut table = vec![0.0_f64; (2 * nx + 1) * stride];
        let chunk_out_rows = (2048 / stride).clamp(1, 64);
        par::for_chunks_mut(
            &mut table,
            chunk_out_rows * stride,
            parallel,
            |ci, out_rows| {
                let dx_start = ci * chunk_out_rows;
                let n_rows = out_rows.len() / stride;
                for local_dx in 0..n_rows {
                    let dx = dx_start + local_dx;
                    let dx_eff = if dx <= nx { dx } else { n2x - dx };
                    let dst = &mut out_rows[local_dx * stride..(local_dx + 1) * stride];
                    for dy in 0..=ny {
                        let v = half[dy * nx1 + dx_eff];
                        dst[dy] = v;
                        dst[n2y - dy] = v;
                    }
                }
            },
        );

        Self {
            parity,
            nx,
            ny,
            stride,
            table,
        }
    }

    /// 2D parity associated with this table.
    #[inline]
    pub fn parity(&self) -> BoxParity2d {
        self.parity
    }

    /// Number of `x` cells (`M_x`, power of two).
    #[inline]
    pub fn nx(&self) -> usize {
        self.nx
    }

    /// Number of `y` cells (`M_y`, power of two).
    #[inline]
    pub fn ny(&self) -> usize {
        self.ny
    }

    /// Row stride `2 * ny + 1`.
    #[inline]
    pub fn stride(&self) -> usize {
        self.stride
    }

    /// Raw flattened table slice of length `(2 * nx + 1) * (2 * ny + 1)`.
    #[inline]
    pub fn as_slice(&self) -> &[f64] {
        &self.table
    }

    /// Looks up `T(dx, dy)` for `0 <= dx <= 2 * nx` and `0 <= dy <= 2 * ny`.
    #[inline]
    pub fn get(&self, dx: usize, dy: usize) -> f64 {
        debug_assert!(dx <= 2 * self.nx && dy <= 2 * self.ny);
        self.table[dx * self.stride + dy]
    }

    /// Evaluates the exact 4-term Green's kernel entry `(F_parity^T diag(w) F_parity)_{(ix,iy),(jx,jy)}`.
    #[inline]
    pub fn eval(&self, ix: usize, iy: usize, jx: usize, jy: usize) -> f64 {
        debug_assert!(ix < self.nx && jx < self.nx && iy < self.ny && jy < self.ny);
        let dx_diff = ix.abs_diff(jx);
        let dx_sum = ix + jx + 1;
        let dy_diff = iy.abs_diff(jy);
        let dy_sum = iy + jy + 1;
        let sx = self.parity.sign_x();
        let sy = self.parity.sign_y();
        self.get(dx_diff, dy_diff)
            + sx * self.get(dx_sum, dy_diff)
            + sy * self.get(dx_diff, dy_sum)
            + sx * sy * self.get(dx_sum, dy_sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::rng::random_vector;
    use std::time::Instant;

    fn naive_dft(input: &[C64], inverse: bool) -> Vec<C64> {
        let n = input.len();
        let sign = if inverse { 1.0 } else { -1.0 };
        let scale = if inverse { 1.0 / (n as f64) } else { 1.0 };
        let mut out = vec![C64::ZERO; n];
        for k in 0..n {
            let mut acc = C64::ZERO;
            for (j, &x) in input.iter().enumerate() {
                let ang = sign * 2.0 * PI * (((k * j) % n) as f64) / (n as f64);
                let (s, c) = ang.sin_cos();
                acc += x * C64::new(c, s);
            }
            out[k] = acc.scale(scale);
        }
        out
    }

    fn basis_entry_1d(parity: BoxParity1d, mode_idx: usize, cell_idx: usize, m_len: usize) -> f64 {
        let x = ((cell_idx as f64) + 0.5) / (m_len as f64);
        match parity {
            BoxParity1d::Neumann => {
                let norm = if mode_idx == 0 {
                    (1.0 / (m_len as f64)).sqrt()
                } else {
                    (2.0 / (m_len as f64)).sqrt()
                };
                norm * ((mode_idx as f64) * PI * x).cos()
            }
            BoxParity1d::Dirichlet => {
                let m = mode_idx + 1;
                let norm = if m == m_len {
                    (1.0 / (m_len as f64)).sqrt()
                } else {
                    (2.0 / (m_len as f64)).sqrt()
                };
                norm * ((m as f64) * PI * x).sin()
            }
        }
    }

    fn naive_transform_1d(parity: BoxParity1d, forward: bool, input: &[f64]) -> Vec<f64> {
        let n = input.len();
        let mut out = vec![0.0_f64; n];
        if forward {
            for k in 0..n {
                let mut acc = 0.0;
                for i in 0..n {
                    acc += basis_entry_1d(parity, k, i, n) * input[i];
                }
                out[k] = acc;
            }
        } else {
            for i in 0..n {
                let mut acc = 0.0;
                for k in 0..n {
                    acc += basis_entry_1d(parity, k, i, n) * input[k];
                }
                out[i] = acc;
            }
        }
        out
    }

    fn naive_transform_1d_c64(parity: BoxParity1d, forward: bool, input: &[C64]) -> Vec<C64> {
        let n = input.len();
        let mut out = vec![C64::ZERO; n];
        if forward {
            for k in 0..n {
                let mut acc = C64::ZERO;
                for i in 0..n {
                    acc += input[i].scale(basis_entry_1d(parity, k, i, n));
                }
                out[k] = acc;
            }
        } else {
            for i in 0..n {
                let mut acc = C64::ZERO;
                for k in 0..n {
                    acc += input[k].scale(basis_entry_1d(parity, k, i, n));
                }
                out[i] = acc;
            }
        }
        out
    }

    fn max_abs_diff_f64(a: &[f64], b: &[f64]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(&x, &y)| (x - y).abs())
            .fold(0.0_f64, f64::max)
    }

    fn max_abs_diff_c64(a: &[C64], b: &[C64]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(&x, &y)| (x - y).norm())
            .fold(0.0_f64, f64::max)
    }

    #[test]
    fn fft_1d_matches_naive_dft() {
        for (idx, &n) in [1usize, 2, 4, 8, 16, 32, 64].iter().enumerate() {
            let input = random_vector::<C64>(n, 100 + idx as u64);
            let mut got_fwd = input.clone();
            fft_1d(&mut got_fwd, false);
            let ref_fwd = naive_dft(&input, false);
            let err_fwd = max_abs_diff_c64(&got_fwd, &ref_fwd);
            assert!(err_fwd < 1e-13, "fft_1d forward n={n} err={err_fwd:e}");

            let mut got_inv = got_fwd.clone();
            fft_1d(&mut got_inv, true);
            let err_rt = max_abs_diff_c64(&got_inv, &input);
            assert!(err_rt < 1e-13, "fft_1d roundtrip n={n} err={err_rt:e}");
        }
    }

    #[test]
    fn dct_dst_1d_matches_naive_reference() {
        for (idx, &m) in [1usize, 2, 4, 8, 16, 64].iter().enumerate() {
            let input_r = random_vector::<f64>(m, 200 + idx as u64);
            let input_c = random_vector::<C64>(m, 300 + idx as u64);

            for parity in [BoxParity1d::Neumann, BoxParity1d::Dirichlet] {
                let mut got_fwd = input_r.clone();
                match parity {
                    BoxParity1d::Neumann => dct2_1d(&mut got_fwd),
                    BoxParity1d::Dirichlet => dst2_1d(&mut got_fwd),
                }
                let ref_fwd = naive_transform_1d(parity, true, &input_r);
                let err_fwd = max_abs_diff_f64(&got_fwd, &ref_fwd);
                assert!(
                    err_fwd < 1e-13,
                    "1d real forward {parity:?} m={m} err={err_fwd:e}"
                );

                let mut got_inv = got_fwd.clone();
                match parity {
                    BoxParity1d::Neumann => idct2_1d(&mut got_inv),
                    BoxParity1d::Dirichlet => idst2_1d(&mut got_inv),
                }
                let ref_inv = naive_transform_1d(parity, false, &got_fwd);
                let err_inv = max_abs_diff_f64(&got_inv, &ref_inv);
                let err_rt = max_abs_diff_f64(&got_inv, &input_r);
                assert!(
                    err_inv < 1e-13 && err_rt < 1e-13,
                    "1d real inverse {parity:?} m={m} err_inv={err_inv:e} err_rt={err_rt:e}"
                );

                // Also verify transform_1d matches specific functions bit-for-bit.
                let mut disp_fwd = input_r.clone();
                transform_1d(parity, true, &mut disp_fwd);
                assert_eq!(
                    disp_fwd.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                    got_fwd.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
                );

                // Complex 1D transform vs naive.
                let mut got_cfwd = input_c.clone();
                transform_1d_c64(parity, true, &mut got_cfwd);
                let ref_cfwd = naive_transform_1d_c64(parity, true, &input_c);
                let err_cfwd = max_abs_diff_c64(&got_cfwd, &ref_cfwd);
                assert!(
                    err_cfwd < 1e-13,
                    "1d c64 forward {parity:?} m={m} err={err_cfwd:e}"
                );

                let mut got_cinv = got_cfwd.clone();
                transform_1d_c64(parity, false, &mut got_cinv);
                let err_crt = max_abs_diff_c64(&got_cinv, &input_c);
                assert!(
                    err_crt < 1e-13,
                    "1d c64 roundtrip {parity:?} m={m} err={err_crt:e}"
                );
            }
        }
    }

    #[test]
    fn orthogonal_2d_exact_ft_f_and_roundtrip_all_parities() {
        let all_parities = [
            BoxParity2d::DD,
            BoxParity2d::ND,
            BoxParity2d::DN,
            BoxParity2d::NN,
        ];

        // Explicit dense ||F^T F - I||_inf < 1e-13 check on (8, 16) and (16, 8) = 128 DOFs.
        for &(nx, ny) in &[(8usize, 16usize), (16usize, 8usize)] {
            for &parity in &all_parities {
                let n = nx * ny;
                let mut cols = Vec::with_capacity(n);
                for col_idx in 0..n {
                    let mut e = vec![0.0_f64; n];
                    e[col_idx] = 1.0;
                    transform_2d_real(parity, nx, ny, true, &mut e);
                    cols.push(e);
                }
                let mut max_ftf_err = 0.0_f64;
                for i in 0..n {
                    for j in 0..n {
                        let dot: f64 = cols[i].iter().zip(&cols[j]).map(|(&a, &b)| a * b).sum();
                        let target = if i == j { 1.0 } else { 0.0 };
                        max_ftf_err = max_ftf_err.max((dot - target).abs());
                    }
                }
                assert!(
                    max_ftf_err < 1e-13,
                    "||F^T F - I||_inf = {max_ftf_err:e} for {parity:?} ({nx},{ny})"
                );
            }
        }

        // Roundtrip F(F^T u) and F^T(F u) plus adjointness on rectangular sizes and 1xN edge sizes.
        for &(nx, ny) in &[(16usize, 32usize), (64, 32), (1, 16), (16, 1), (1, 1)] {
            for (p_idx, &parity) in all_parities.iter().enumerate() {
                let u = random_vector::<f64>(nx * ny, 1000 + (nx * 97 + ny * 13 + p_idx) as u64);
                let v = random_vector::<f64>(nx * ny, 2000 + (nx * 97 + ny * 13 + p_idx) as u64);

                let mut fu = u.clone();
                transform_2d_real(parity, nx, ny, true, &mut fu);
                let mut ftfu = fu.clone();
                transform_2d_real(parity, nx, ny, false, &mut ftfu);
                let err_rt1 = max_abs_diff_f64(&ftfu, &u);
                assert!(
                    err_rt1 < 1e-13,
                    "F^T(F u) {parity:?} ({nx},{ny}) err={err_rt1:e}"
                );

                let mut ftu = u.clone();
                transform_2d_real(parity, nx, ny, false, &mut ftu);
                let mut fftu = ftu.clone();
                transform_2d_real(parity, nx, ny, true, &mut fftu);
                let err_rt2 = max_abs_diff_f64(&fftu, &u);
                assert!(
                    err_rt2 < 1e-13,
                    "F(F^T u) {parity:?} ({nx},{ny}) err={err_rt2:e}"
                );

                // Adjoint check: <F u, v> == <u, F^T v>.
                let mut ftv = v.clone();
                transform_2d_real(parity, nx, ny, false, &mut ftv);
                let lhs: f64 = fu.iter().zip(&v).map(|(&a, &b)| a * b).sum();
                let rhs: f64 = u.iter().zip(&ftv).map(|(&a, &b)| a * b).sum();
                assert!(
                    (lhs - rhs).abs() < 1e-13 * (nx * ny) as f64,
                    "adjoint mismatch {parity:?} ({nx},{ny}): |{lhs} - {rhs}|"
                );
            }
        }
    }

    #[test]
    fn static_grid_green_table_matches_modal_sum_exact() {
        let all_parities = [
            BoxParity2d::DD,
            BoxParity2d::ND,
            BoxParity2d::DN,
            BoxParity2d::NN,
        ];

        for &(nx, ny) in &[(8usize, 8usize), (16usize, 8usize), (1, 8), (8, 1)] {
            let weights: Vec<f64> = (0..nx * ny)
                .map(|idx| {
                    let kx = idx / ny;
                    let ky = idx % ny;
                    1.0 / (1.0 + (kx as f64) * 0.7 + (ky as f64) * 1.3 + ((kx ^ ky) as f64) * 0.11)
                })
                .collect();

            for &parity in &all_parities {
                let table = StaticGridGreenTable::new(parity, nx, ny, &weights);
                let px = parity.parity_x();
                let py = parity.parity_y();

                let mut max_err = 0.0_f64;
                for ix in 0..nx {
                    for iy in 0..ny {
                        for jx in 0..nx {
                            for jy in 0..ny {
                                let mut ref_val = 0.0;
                                for kx in 0..nx {
                                    let bx = basis_entry_1d(px, kx, ix, nx)
                                        * basis_entry_1d(px, kx, jx, nx);
                                    for ky in 0..ny {
                                        let by = basis_entry_1d(py, ky, iy, ny)
                                            * basis_entry_1d(py, ky, jy, ny);
                                        ref_val += weights[kx * ny + ky] * bx * by;
                                    }
                                }
                                let got = table.eval(ix, iy, jx, jy);
                                max_err = max_err.max((got - ref_val).abs());
                            }
                        }
                    }
                }
                assert!(
                    max_err < 1e-13,
                    "StaticGridGreenTable {parity:?} ({nx},{ny}) max_err={max_err:e}"
                );
            }
        }

        // Also check rectangular (16, 32) on corners, edges, and representative interior cells + spectral operator equivalence.
        let (nx, ny) = (16usize, 32usize);
        let weights = random_vector::<f64>(nx * ny, 777)
            .into_iter()
            .map(|v| v.abs() + 0.1)
            .collect::<Vec<_>>();
        let sample_x = [0, 1, 7, nx - 2, nx - 1];
        let sample_y = [0, 1, 15, ny - 2, ny - 1];

        for (p_idx, &parity) in all_parities.iter().enumerate() {
            let table = StaticGridGreenTable::new(parity, nx, ny, &weights);
            let px = parity.parity_x();
            let py = parity.parity_y();
            let mut max_err = 0.0_f64;
            for &ix in &sample_x {
                for &iy in &sample_y {
                    for &jx in &sample_x {
                        for &jy in &sample_y {
                            let mut ref_val = 0.0;
                            for kx in 0..nx {
                                let bx =
                                    basis_entry_1d(px, kx, ix, nx) * basis_entry_1d(px, kx, jx, nx);
                                for ky in 0..ny {
                                    let by = basis_entry_1d(py, ky, iy, ny)
                                        * basis_entry_1d(py, ky, jy, ny);
                                    ref_val += weights[kx * ny + ky] * bx * by;
                                }
                            }
                            max_err = max_err.max((table.eval(ix, iy, jx, jy) - ref_val).abs());
                        }
                    }
                }
            }
            assert!(
                max_err < 1e-13,
                "StaticGridGreenTable corners/edges/interior {parity:?} (16,32) err={max_err:e}"
            );

            // Check F^T diag(w) F u == sum_{jx,jy} K((ix,iy),(jx,jy)) u[jx,jy].
            let u = random_vector::<f64>(nx * ny, 888 + p_idx as u64);
            let mut spec = u.clone();
            transform_2d_real(parity, nx, ny, true, &mut spec);
            for (s, &w) in spec.iter_mut().zip(&weights) {
                *s *= w;
            }
            transform_2d_real(parity, nx, ny, false, &mut spec);

            let mut matvec_err = 0.0_f64;
            for &ix in &[0usize, 5, nx - 1] {
                for &iy in &[0usize, 11, ny - 1] {
                    let mut sum = 0.0;
                    for jx in 0..nx {
                        for jy in 0..ny {
                            sum += table.eval(ix, iy, jx, jy) * u[jx * ny + jy];
                        }
                    }
                    matvec_err = matvec_err.max((sum - spec[ix * ny + iy]).abs());
                }
            }
            assert!(
                matvec_err < 1e-12,
                "F^T diag(w) F vs StaticGridGreenTable matvec {parity:?} err={matvec_err:e}"
            );
        }
    }

    #[test]
    fn static_grid_green_table_validation() {
        assert!(StaticGridGreenTable::try_new(BoxParity2d::DD, 0, 4, &[]).is_err());
        assert!(StaticGridGreenTable::try_new(BoxParity2d::DD, 4, 6, &[0.0; 24]).is_err());
        assert!(StaticGridGreenTable::try_new(BoxParity2d::DD, 4, 4, &[0.0; 15]).is_err());
    }

    #[test]
    fn complex_2d_linearity_real_imag_consistency_and_0ulp_determinism() {
        let (nx, ny) = (64usize, 32usize);
        let u = random_vector::<C64>(nx * ny, 41);
        let v = random_vector::<C64>(nx * ny, 42);
        let alpha = C64::new(1.37, -0.82);
        let beta = C64::new(-0.49, 2.15);

        for &parity in &[
            BoxParity2d::DD,
            BoxParity2d::ND,
            BoxParity2d::DN,
            BoxParity2d::NN,
        ] {
            let mut tu = u.clone();
            let mut tv = v.clone();
            transform_2d_c64(parity, nx, ny, true, &mut tu);
            transform_2d_c64(parity, nx, ny, true, &mut tv);

            let mut comb: Vec<C64> = u
                .iter()
                .zip(&v)
                .map(|(&ui, &vi)| alpha * ui + beta * vi)
                .collect();
            transform_2d_c64(parity, nx, ny, true, &mut comb);

            let expected: Vec<C64> = tu
                .iter()
                .zip(&tv)
                .map(|(&tui, &tvi)| alpha * tui + beta * tvi)
                .collect();
            let err_lin = max_abs_diff_c64(&comb, &expected);
            assert!(err_lin < 1e-13, "C64 linearity {parity:?} err={err_lin:e}");

            // Consistency with real 2D transforms on Re(u) and Im(u).
            let mut u_re: Vec<f64> = u.iter().map(|z| z.re).collect();
            let mut u_im: Vec<f64> = u.iter().map(|z| z.im).collect();
            transform_2d_real(parity, nx, ny, true, &mut u_re);
            transform_2d_real(parity, nx, ny, true, &mut u_im);
            let from_real: Vec<C64> = u_re
                .iter()
                .zip(&u_im)
                .map(|(&r, &i)| C64::new(r, i))
                .collect();
            let err_ri = max_abs_diff_c64(&tu, &from_real);
            assert!(
                err_ri < 1e-13,
                "C64 vs Re/Im real transform {parity:?} err={err_ri:e}"
            );

            // 0-ULP determinism between serial and parallel execution.
            let mut u_ser = u.clone();
            let mut u_par = u.clone();
            transform_2d_c64_impl(parity, nx, ny, true, &mut u_ser, false);
            transform_2d_c64_impl(parity, nx, ny, true, &mut u_par, true);
            for (idx, (&a, &b)) in u_ser.iter().zip(&u_par).enumerate() {
                assert_eq!(
                    a.re.to_bits(),
                    b.re.to_bits(),
                    "0-ULP mismatch at idx={idx} real part ({parity:?})"
                );
                assert_eq!(
                    a.im.to_bits(),
                    b.im.to_bits(),
                    "0-ULP mismatch at idx={idx} imag part ({parity:?})"
                );
            }
        }
    }

    #[test]
    fn perf_and_determinism_256x256_roundtrip() {
        let (nx, ny) = (256usize, 256usize);
        let u_real = random_vector::<f64>(nx * ny, 901);
        let u_c64 = random_vector::<C64>(nx * ny, 902);
        let weights: Vec<f64> = (0..nx * ny)
            .map(|i| 1.0 / (1.0 + (i as f64) * 1e-3))
            .collect();

        // 0-ULP determinism check for real and complex 2D transforms at 256x256 (exceeds PAR_MIN_BYTES).
        let mut r_ser = u_real.clone();
        let mut r_par = u_real.clone();
        transform_2d_real_impl(BoxParity2d::ND, nx, ny, true, &mut r_ser, false);
        transform_2d_real_impl(BoxParity2d::ND, nx, ny, true, &mut r_par, true);
        assert_eq!(
            r_ser.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            r_par.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            "256x256 real transform must be 0-ULP deterministic"
        );

        let mut c_ser = u_c64.clone();
        let mut c_par = u_c64.clone();
        transform_2d_c64_impl(BoxParity2d::DD, nx, ny, true, &mut c_ser, false);
        transform_2d_c64_impl(BoxParity2d::DD, nx, ny, true, &mut c_par, true);
        assert_eq!(
            c_ser
                .iter()
                .map(|z| (z.re.to_bits(), z.im.to_bits()))
                .collect::<Vec<_>>(),
            c_par
                .iter()
                .map(|z| (z.re.to_bits(), z.im.to_bits()))
                .collect::<Vec<_>>(),
            "256x256 c64 transform must be 0-ULP deterministic"
        );

        let t0 = Instant::now();
        let mut r_buf = u_real.clone();
        transform_2d_real(BoxParity2d::DD, nx, ny, true, &mut r_buf);
        transform_2d_real(BoxParity2d::DD, nx, ny, false, &mut r_buf);
        let dt_real = t0.elapsed();
        let err_r = max_abs_diff_f64(&r_buf, &u_real);
        assert!(err_r < 1e-12, "256x256 real roundtrip err={err_r:e}");

        let t1 = Instant::now();
        let mut c_buf = u_c64.clone();
        transform_2d_c64(BoxParity2d::NN, nx, ny, true, &mut c_buf);
        transform_2d_c64(BoxParity2d::NN, nx, ny, false, &mut c_buf);
        let dt_c64 = t1.elapsed();
        let err_c = max_abs_diff_c64(&c_buf, &u_c64);
        assert!(err_c < 1e-12, "256x256 c64 roundtrip err={err_c:e}");

        let t2 = Instant::now();
        let tbl_ser =
            StaticGridGreenTable::build_with_par(BoxParity2d::DN, nx, ny, &weights, false);
        let tbl_par = StaticGridGreenTable::build_with_par(BoxParity2d::DN, nx, ny, &weights, true);
        let dt_tbl = t2.elapsed();
        assert_eq!(
            tbl_ser
                .as_slice()
                .iter()
                .map(|x| x.to_bits())
                .collect::<Vec<_>>(),
            tbl_par
                .as_slice()
                .iter()
                .map(|x| x.to_bits())
                .collect::<Vec<_>>(),
            "256x256 StaticGridGreenTable must be 0-ULP deterministic"
        );

        assert!(
            dt_real.as_secs_f64() < 5.0
                && dt_c64.as_secs_f64() < 5.0
                && dt_tbl.as_secs_f64() < 5.0,
            "256x256 sanity timing exceeded budget: real={dt_real:?}, c64={dt_c64:?}, table={dt_tbl:?}"
        );
    }
}
