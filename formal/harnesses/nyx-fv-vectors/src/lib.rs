// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Differential test vector harness comparing `femcore` and `nyx-storage` Rust execution
//! against `formal/vectors/phase1_vectors.json` (Tracks C1, A4, A1-pure, B1; ADR 149).

#[cfg(test)]
mod tests {
    use femcore::fem::CurvedTet;
    use femcore::linalg::csr::Csr;
    use femcore::mesh::cells::canonical_quad_face;
    use femcore::mesh::mixed::{
        canonical_quad_by_keys, d3_apply, d3_perm_for_keys, d4_apply, d4_dihedral_for_keys,
        sorted_tri_face,
    };
    use femcore::meshing::curve3::{
        bernstein_is_finite_pos_det, bernstein_margin_f64, bernstein_scalar_guard,
        certify_curved_tet_bernstein,
    };
    use nyx_storage::budget_core::{
        account_budget_bytes_core, capped_solution_capacity_core, check_shape_budget_core,
        packed_1d_slice_range_core, packed_5d_slice_bytes_core, packed_shape_from_tail_core,
        validate_solution_count_core, BudgetErr,
    };
    use serde::Deserialize;

    #[derive(Deserialize)]
    struct Phase1Vectors {
        c1_bernstein3: Vec<Bernstein3Vec>,
        c1_fp_scalar_guard: Vec<Curve3FpVec>,
        a4_mixed: Vec<MixedVec>,
        a1_storage_budget: StorageVecs,
        b1_linalg_csr: Vec<CsrVec>,
    }

    #[derive(Deserialize)]
    struct Curve3FpVec {
        name: String,
        b_min_hex: String,
        b_max_abs_hex: String,
        sample_min_hex: String,
        threshold_hex: String,
        expected_verdict: u8,
        expected_lb_hex: String,
    }

    #[derive(Deserialize)]
    struct Bernstein3Vec {
        name: String,
        vertices: [[f64; 3]; 4],
        threshold: f64,
        expected_certified: bool,
    }

    #[derive(Deserialize)]
    struct MixedVec {
        name: String,
        tri_keys: Option<[u32; 3]>,
        expected_d3_perm: Option<u8>,
        expected_sorted_tri: Option<[u32; 3]>,
        quad_keys: Option<[u32; 4]>,
        quad_vals: Option<[u32; 4]>,
        expected_d4_dihedral: Option<u8>,
        expected_canonical_vals: Option<[u32; 4]>,
    }

    #[derive(Deserialize)]
    struct StorageVecs {
        account_budget: Vec<AccountVec>,
        validate_solution_count: Vec<ValidateVec>,
        capped_solution_capacity: Vec<CapVec>,
        packed_5d_slice_bytes: Vec<Packed5dVec>,
        packed_1d_slice_range: Vec<Packed1dVec>,
        packed_shape_from_tail: Vec<ShapeFromTailVec>,
        check_shape_budget: Vec<CheckShapeVec>,
    }

    #[derive(Deserialize)]
    struct AccountVec {
        total: u64,
        add: u64,
        max_total: u64,
        ok: bool,
        out: u64,
        err: u8,
    }

    #[derive(Deserialize)]
    struct ValidateVec {
        raw_n: i64,
        min_bps: u64,
        max_sol: u64,
        file_bytes: u64,
        ok: bool,
        out: u64,
        err: u8,
    }

    #[derive(Deserialize)]
    struct CapVec {
        n_sol: u64,
        max_sol: u64,
        file_bytes: u64,
        expected: u64,
    }

    #[derive(Deserialize)]
    struct Packed5dVec {
        s: [u64; 5],
        mode_idx: u64,
        max_ds: u64,
        ok: bool,
        elems: u64,
        bytes: u64,
        err: u8,
    }

    #[derive(Deserialize)]
    struct Packed1dVec {
        flat_len: u64,
        tail: [i64; 4],
        mode_idx: u64,
        max_ds: u64,
        ok: bool,
        elems: u64,
        bytes: u64,
        start: u64,
        err: u8,
    }

    #[derive(Deserialize)]
    struct ShapeFromTailVec {
        flat_len: u64,
        tail: [i64; 4],
        ok: bool,
        dims: [u64; 5],
        needs_nsol: bool,
        err: u8,
    }

    #[derive(Deserialize)]
    struct CheckShapeVec {
        shape: Vec<u64>,
        elem_bytes: u64,
        max_ds: u64,
        ok: bool,
        out: u64,
        err: u8,
    }

    #[derive(Deserialize)]
    struct CsrVec {
        name: String,
        nrows: usize,
        ncols: usize,
        triplets: Vec<(usize, usize, f64)>,
        x: Vec<f64>,
        expected_nnz: usize,
        expected_indptr: Vec<usize>,
        expected_spmv: Vec<f64>,
    }

    fn f64_from_hex(h: &str) -> f64 {
        f64::from_bits(u64::from_str_radix(h, 16).expect("valid hex"))
    }

    fn err_code(e: BudgetErr) -> u8 {
        e as u8
    }

    #[test]
    fn verify_phase1_differential_vectors() {
        let json = include_str!("../../../vectors/phase1_vectors.json");
        let vecs: Phase1Vectors = serde_json::from_str(json).expect("valid phase1_vectors.json");

        for v in &vecs.c1_bernstein3 {
            let ct = CurvedTet::straight(v.vertices);
            let (ok, _) = certify_curved_tet_bernstein(&ct, v.threshold);
            assert_eq!(ok, v.expected_certified, "C1 vector {}", v.name);
        }

        assert!(bernstein_is_finite_pos_det(1.0) && !bernstein_is_finite_pos_det(f64::NAN));
        assert_eq!(bernstein_margin_f64(0.5), 32.0 * f64::EPSILON);
        for v in &vecs.c1_fp_scalar_guard {
            let (verdict, lb) = bernstein_scalar_guard(
                f64_from_hex(&v.b_min_hex),
                f64_from_hex(&v.b_max_abs_hex),
                f64_from_hex(&v.sample_min_hex),
                f64_from_hex(&v.threshold_hex),
            );
            assert_eq!(verdict as u8, v.expected_verdict, "C1-FP verdict {}", v.name);
            assert_eq!(
                format!("{:016x}", lb.to_bits()),
                v.expected_lb_hex,
                "C1-FP lb bits {}",
                v.name
            );
        }

        for v in &vecs.a4_mixed {
            if let (Some(k), Some(ep), Some(es)) =
                (v.tri_keys, v.expected_d3_perm, v.expected_sorted_tri)
            {
                let p = d3_perm_for_keys(k);
                assert_eq!(p, ep, "A4 tri perm {}", v.name);
                assert_eq!(d3_apply(p, k), es, "A4 d3_apply {}", v.name);
                assert_eq!(sorted_tri_face(k), es, "A4 sorted_tri_face {}", v.name);
            }
            if let (Some(qk), Some(qv), Some(ed), Some(ec)) = (
                v.quad_keys,
                v.quad_vals,
                v.expected_d4_dihedral,
                v.expected_canonical_vals,
            ) {
                let d = d4_dihedral_for_keys(qk);
                assert_eq!(d, ed, "A4 d4_dihedral {}", v.name);
                let (d2, applied) = canonical_quad_by_keys(qk, qv);
                assert_eq!(d2, ed, "A4 canonical_quad_by_keys dir {}", v.name);
                assert_eq!(applied, ec, "A4 canonical_quad_by_keys vals {}", v.name);
                assert_eq!(d4_apply(d, qv), ec, "A4 d4_apply {}", v.name);
                assert_eq!(
                    canonical_quad_face(qk),
                    d4_apply(d, qk),
                    "A4 canonical_quad_face {}",
                    v.name
                );
            }
        }

        let st = &vecs.a1_storage_budget;
        for (i, v) in st.account_budget.iter().enumerate() {
            match account_budget_bytes_core(v.total, v.add, v.max_total) {
                Ok(out) => {
                    assert!(v.ok && out == v.out, "account_budget[{i}]");
                }
                Err(e) => {
                    assert!(!v.ok && err_code(e) == v.err, "account_budget[{i}]");
                }
            }
        }
        for (i, v) in st.validate_solution_count.iter().enumerate() {
            match validate_solution_count_core(v.raw_n, v.min_bps, v.max_sol, v.file_bytes) {
                Ok(out) => assert!(v.ok && out == v.out, "validate_solution_count[{i}]"),
                Err(e) => assert!(!v.ok && err_code(e) == v.err, "validate_solution_count[{i}]"),
            }
        }
        for (i, v) in st.capped_solution_capacity.iter().enumerate() {
            assert_eq!(
                capped_solution_capacity_core(v.n_sol, v.max_sol, v.file_bytes),
                v.expected,
                "capped_solution_capacity[{i}]"
            );
        }
        for (i, v) in st.packed_5d_slice_bytes.iter().enumerate() {
            match packed_5d_slice_bytes_core(v.s, v.mode_idx, v.max_ds) {
                Ok((elems, bytes)) => {
                    assert!(v.ok && elems == v.elems && bytes == v.bytes, "packed_5d[{i}]");
                }
                Err(e) => assert!(!v.ok && err_code(e) == v.err, "packed_5d[{i}]"),
            }
        }
        for (i, v) in st.packed_1d_slice_range.iter().enumerate() {
            match packed_1d_slice_range_core(v.flat_len, v.tail, v.mode_idx, v.max_ds) {
                Ok((elems, bytes, start)) => {
                    assert!(
                        v.ok && elems == v.elems && bytes == v.bytes && start == v.start,
                        "packed_1d[{i}]"
                    );
                }
                Err(e) => assert!(!v.ok && err_code(e) == v.err, "packed_1d[{i}]"),
            }
        }
        for (i, v) in st.packed_shape_from_tail.iter().enumerate() {
            match packed_shape_from_tail_core(v.flat_len, v.tail) {
                Ok((dims, needs)) => {
                    assert!(v.ok && dims == v.dims && needs == v.needs_nsol, "shape_tail[{i}]");
                }
                Err(e) => assert!(!v.ok && err_code(e) == v.err, "shape_tail[{i}]"),
            }
        }
        for (i, v) in st.check_shape_budget.iter().enumerate() {
            match check_shape_budget_core(&v.shape, v.elem_bytes, v.max_ds) {
                Ok(out) => assert!(v.ok && out == v.out, "check_shape[{i}]"),
                Err(e) => assert!(!v.ok && err_code(e) == v.err, "check_shape[{i}]"),
            }
        }

        for v in &vecs.b1_linalg_csr {
            let csr = Csr::from_triplets(v.nrows, v.ncols, &v.triplets).expect("valid csr");
            assert!(csr.has_sorted_unique_rows(), "B1 sorted/unique {}", v.name);
            assert_eq!(csr.nnz(), v.expected_nnz, "B1 nnz {}", v.name);
            assert_eq!(csr.indptr(), v.expected_indptr.as_slice(), "B1 indptr {}", v.name);
            let mut y = vec![0.0; v.nrows];
            csr.spmv(&v.x, &mut y);
            for (got, exp) in y.iter().zip(v.expected_spmv.iter()) {
                assert!((got - exp).abs() <= 1e-12, "B1 spmv {} got={got} exp={exp}", v.name);
            }
        }
    }
}
