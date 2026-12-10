// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Zero-allocation, panic-free integer arithmetic core for `nyx-storage` HDF5 read budgets and slice bounds (ADR 149).

/// Typed failure codes for checked HDF5 budget and shape calculations.
#[repr(u8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BudgetErr {
    Overflow = 1,
    ExceedsBudget = 2,
    NegativeDimension = 3,
    InvalidRank = 4,
    ModeOutOfBounds = 5,
    OverflowUsize = 6,
}

/// Checks `prod(shape) * elem_bytes <= max_dataset_bytes` without integer overflow.
///
/// Any zero dimension yields `Ok(0)` regardless of element order so `[u64::MAX, 2, 0]` and
/// `[0, u64::MAX, 2]` agree.
pub fn check_shape_budget_core(shape: &[u64], elem_bytes: u64, max_dataset_bytes: u64) -> Result<u64, BudgetErr> {
    for &d in shape {
        if d == 0 {
            return Ok(0);
        }
    }
    let mut elems: u64 = 1;
    for &d in shape {
        elems = elems.checked_mul(d).ok_or(BudgetErr::Overflow)?;
    }
    let bytes = elems.checked_mul(elem_bytes).ok_or(BudgetErr::Overflow)?;
    if bytes > max_dataset_bytes {
        return Err(BudgetErr::ExceedsBudget);
    }
    Ok(elems)
}

/// Adds `add_bytes` to `total_bytes`, returning the updated cumulative total if `<= max_total_result_bytes`.
pub fn account_budget_bytes_core(
    total_bytes: u64,
    add_bytes: u64,
    max_total_result_bytes: u64,
) -> Result<u64, BudgetErr> {
    let next = total_bytes.checked_add(add_bytes).ok_or(BudgetErr::Overflow)?;
    if next > max_total_result_bytes {
        return Err(BudgetErr::ExceedsBudget);
    }
    Ok(next)
}

/// Validates an untrusted `n_solutions` attribute against `max_solutions` and `file_bytes`.
pub fn validate_solution_count_core(
    raw_n: i64,
    min_bytes_per_solution: u64,
    max_solutions: u64,
    file_bytes: u64,
) -> Result<u64, BudgetErr> {
    if raw_n < 0 {
        return Err(BudgetErr::NegativeDimension);
    }
    let n_solutions = raw_n as u64;
    if n_solutions > max_solutions {
        return Err(BudgetErr::ExceedsBudget);
    }
    if min_bytes_per_solution > 0 {
        let min_needed = n_solutions.saturating_mul(min_bytes_per_solution);
        if min_needed > file_bytes {
            return Err(BudgetErr::ExceedsBudget);
        }
    }
    Ok(n_solutions)
}

/// Computes bounded initial vector reservation capacity (`<= 4096`, `<= max_solutions`, `<= file_bytes / 16`).
pub fn capped_solution_capacity_core(n_solutions: u64, max_solutions: u64, file_bytes: u64) -> u64 {
    let file_cap = file_bytes / 16;
    n_solutions.min(max_solutions).min(4096).min(file_cap)
}

/// Computes `(row_elems, row_bytes)` for one mode slice of a 5D `[M, C, N_c, N_v, ri]` dataset.
pub fn packed_5d_slice_bytes_core(
    shape: [u64; 5],
    mode_idx: u64,
    max_dataset_bytes: u64,
) -> Result<(u64, u64), BudgetErr> {
    if mode_idx >= shape[0] {
        return Err(BudgetErr::ModeOutOfBounds);
    }
    if shape[1] == 0 || shape[2] == 0 || shape[3] == 0 || shape[4] == 0 {
        return Ok((0, 0));
    }
    let row_elems = shape[1]
        .checked_mul(shape[2])
        .and_then(|v| v.checked_mul(shape[3]))
        .and_then(|v| v.checked_mul(shape[4]))
        .ok_or(BudgetErr::Overflow)?;
    let row_bytes = row_elems.checked_mul(8).ok_or(BudgetErr::Overflow)?;
    if row_bytes > max_dataset_bytes {
        return Err(BudgetErr::ExceedsBudget);
    }
    Ok((row_elems, row_bytes))
}

/// Computes `(row_elems, row_bytes)` for one mode slice of a 4D `[M, C, 2, N_dof]` nodal dataset.
pub fn packed_4d_slice_bytes_core(
    shape: [u64; 4],
    mode_idx: u64,
    max_dataset_bytes: u64,
) -> Result<(u64, u64), BudgetErr> {
    if mode_idx >= shape[0] {
        return Err(BudgetErr::ModeOutOfBounds);
    }
    if shape[1] == 0 || shape[2] == 0 || shape[3] == 0 {
        return Ok((0, 0));
    }
    let row_elems = shape[1].checked_mul(shape[2]).and_then(|v| v.checked_mul(shape[3])).ok_or(BudgetErr::Overflow)?;
    let row_bytes = row_elems.checked_mul(8).ok_or(BudgetErr::Overflow)?;
    if row_bytes > max_dataset_bytes {
        return Err(BudgetErr::ExceedsBudget);
    }
    Ok((row_elems, row_bytes))
}

/// Computes `(mode_elems, mode_bytes, start_offset)` for a 1D packed dataset slice given `tail = [C, N_c, N_v, ri]`.
///
/// Rejects negative `tail[i]` with [`BudgetErr::NegativeDimension`] instead of clamping to zero.
pub fn packed_1d_slice_range_core(
    flat_len: u64,
    tail: [i64; 4],
    mode_idx: u64,
    max_dataset_bytes: u64,
) -> Result<(u64, u64, u64), BudgetErr> {
    if tail[0] < 0 || tail[1] < 0 || tail[2] < 0 || tail[3] < 0 {
        return Err(BudgetErr::NegativeDimension);
    }
    let d0 = tail[0] as u64;
    let d1 = tail[1] as u64;
    let d2 = tail[2] as u64;
    let d3 = tail[3] as u64;
    if d0 == 0 || d1 == 0 || d2 == 0 || d3 == 0 {
        return Ok((0, 0, 0));
    }
    let mode_elems = d0
        .checked_mul(d1)
        .and_then(|v| v.checked_mul(d2))
        .and_then(|v| v.checked_mul(d3))
        .ok_or(BudgetErr::Overflow)?;
    let mode_bytes = mode_elems.checked_mul(8).ok_or(BudgetErr::Overflow)?;
    if mode_bytes > max_dataset_bytes {
        return Err(BudgetErr::ExceedsBudget);
    }
    let start = mode_idx.checked_mul(mode_elems).ok_or(BudgetErr::Overflow)?;
    let end = start.checked_add(mode_elems).ok_or(BudgetErr::Overflow)?;
    if end > flat_len {
        return Err(BudgetErr::ModeOutOfBounds);
    }
    Ok((mode_elems, mode_bytes, start))
}

/// Infers logical 5D `[M, C, N_c, N_v, ri]` shape from `flat_len` and `tail = [C, N_c, N_v, ri]`.
///
/// Rejects negative `tail[i]` with [`BudgetErr::NegativeDimension`] and returns `([0, d0, d1, d2, d3], true)`
/// when a valid zero dimension makes `mode_elems == 0`.
pub fn packed_shape_from_tail_core(flat_len: u64, tail: [i64; 4]) -> Result<([u64; 5], bool), BudgetErr> {
    if tail[0] < 0 || tail[1] < 0 || tail[2] < 0 || tail[3] < 0 {
        return Err(BudgetErr::NegativeDimension);
    }
    let d0 = tail[0] as u64;
    let d1 = tail[1] as u64;
    let d2 = tail[2] as u64;
    let d3 = tail[3] as u64;
    let mode_elems = d0
        .checked_mul(d1)
        .and_then(|v| v.checked_mul(d2))
        .and_then(|v| v.checked_mul(d3))
        .ok_or(BudgetErr::Overflow)?;
    if mode_elems == 0 {
        return Ok(([0, d0, d1, d2, d3], true));
    }
    Ok(([flat_len / mode_elems, d0, d1, d2, d3], false))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn check_shape_budget_zero_dim_is_permutation_invariant() {
        assert_eq!(check_shape_budget_core(&[u64::MAX, 2, 0], 8, 1024), Ok(0));
        assert_eq!(check_shape_budget_core(&[0, u64::MAX, 2], 8, 1024), Ok(0));
        assert_eq!(check_shape_budget_core(&[u64::MAX, 2, 1], 8, 1024), Err(BudgetErr::Overflow));
        assert_eq!(check_shape_budget_core(&[4, 4, 4], 8, 512), Ok(64));
        assert_eq!(check_shape_budget_core(&[4, 4, 4], 8, 511), Err(BudgetErr::ExceedsBudget));
    }

    #[test]
    fn negative_tail_is_rejected_without_clamping() {
        assert_eq!(packed_shape_from_tail_core(100, [-1, 10, 10, 2]), Err(BudgetErr::NegativeDimension));
        assert_eq!(packed_shape_from_tail_core(100, [10, 10, -5, 2]), Err(BudgetErr::NegativeDimension));
        assert_eq!(packed_1d_slice_range_core(100, [-1, 10, 10, 2], 999, 1_000_000), Err(BudgetErr::NegativeDimension));
        assert_eq!(packed_1d_slice_range_core(100, [2, -1, 5, 2], 0, 1_000_000), Err(BudgetErr::NegativeDimension));
    }

    #[test]
    fn packed_and_budget_edge_cases_hold() {
        assert_eq!(account_budget_bytes_core(u64::MAX - 3, 4, u64::MAX), Err(BudgetErr::Overflow));
        assert_eq!(account_budget_bytes_core(100, 50, 149), Err(BudgetErr::ExceedsBudget));
        assert_eq!(account_budget_bytes_core(100, 50, 150), Ok(150));

        assert_eq!(validate_solution_count_core(-1, 16, 100, 1024), Err(BudgetErr::NegativeDimension));
        assert_eq!(validate_solution_count_core(11, 16, 10, 1024), Err(BudgetErr::ExceedsBudget));
        assert_eq!(validate_solution_count_core(10, 16, 100, 159), Err(BudgetErr::ExceedsBudget));
        assert_eq!(validate_solution_count_core(10, 16, 100, 160), Ok(10));

        assert_eq!(capped_solution_capacity_core(10_000, 5_000, 16 * 32), 32);
        assert_eq!(capped_solution_capacity_core(10_000, 5_000, 16 * 8192), 4096);

        assert_eq!(packed_5d_slice_bytes_core([2, u64::MAX, 2, 0, 2], 1, 1024), Ok((0, 0)));
        assert_eq!(packed_5d_slice_bytes_core([2, 3, 4, 5, 2], 2, 10_000), Err(BudgetErr::ModeOutOfBounds));
        assert_eq!(packed_5d_slice_bytes_core([2, 3, 4, 5, 2], 1, 959), Err(BudgetErr::ExceedsBudget));
        assert_eq!(packed_5d_slice_bytes_core([2, 3, 4, 5, 2], 1, 960), Ok((120, 960)));

        assert_eq!(packed_4d_slice_bytes_core([2, u64::MAX, 0, 4], 1, 1024), Ok((0, 0)));
        assert_eq!(packed_4d_slice_bytes_core([2, 3, 2, 5], 2, 10_000), Err(BudgetErr::ModeOutOfBounds));
        assert_eq!(packed_4d_slice_bytes_core([2, 3, 2, 5], 1, 239), Err(BudgetErr::ExceedsBudget));
        assert_eq!(packed_4d_slice_bytes_core([2, 3, 2, 5], 1, 240), Ok((30, 240)));

        assert_eq!(packed_shape_from_tail_core(400, [2, 10, 5, 2]), Ok(([2, 2, 10, 5, 2], false)));
        assert_eq!(packed_shape_from_tail_core(400, [0, 10, 5, 2]), Ok(([0, 0, 10, 5, 2], true)));
        assert_eq!(packed_1d_slice_range_core(400, [2, 10, 5, 2], 1, 1600), Ok((200, 1600, 200)));
        assert_eq!(packed_1d_slice_range_core(400, [2, 10, 5, 2], 2, 1600), Err(BudgetErr::ModeOutOfBounds));
    }
}
