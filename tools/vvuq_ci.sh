#!/usr/bin/env bash
# VVUQ 3-tier verification runner (Linux / macOS / WSL local mirror of .github/workflows/vvuq-ci.yml).
# Usage:
#   bash tools/vvuq_ci.sh --tier 1 [--exclude-nyx]
#   bash tools/vvuq_ci.sh --tier 2
#   bash tools/vvuq_ci.sh --tier 3
set -euo pipefail

cd "$(dirname "$0")/.."

# Prevent premature workspace-queue dead-lease expiry during heavy 3D factorizations / swapping (§7.3).
export NYX_QUEUE_LEASE_DEAD_SECS="${NYX_QUEUE_LEASE_DEAD_SECS:-60}"

TIER=1
EXCLUDE_NYX=0

while [ $# -gt 0 ]; do
  case "$1" in
    --tier)
      TIER="${2:?--tier requires 1, 2, or 3}"
      shift 2
      ;;
    --exclude-nyx)
      EXCLUDE_NYX=1
      shift
      ;;
    -h|--help)
      sed -n '2,6p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 2
      ;;
  esac
done

run_step() {
  local label="$1"
  shift
  echo "=== [VVUQ Tier ${TIER}] ${label} ==="
  "$@"
}

build_workers() {
  cargo build --release -p nyx-script
  cargo build --release -p nyx-engine --bin nyx-worker
  cargo build --release -p nyx-connect --example fake_mcp
}

run_tier1() {
  run_step "Workspace formatting (all 16 crates)" bash -c '
    set -euo pipefail
    for pkg in geom femcore nyx-physics nyx-dfs nyx-sms nyx-ems nyx-analysis nyx-store nyx-storage nyx-materials nyx-engine nyx-connect nyx-install nyx-mcp nyx-script nyx; do
      cargo fmt -p "$pkg" -- --check
    done
  '

  if [ "$EXCLUDE_NYX" -eq 1 ]; then
    run_step "Clippy (--release, --exclude nyx)" \
      cargo clippy --release --workspace --exclude nyx --all-targets --no-deps -- -D warnings
  else
    run_step "Clippy (--release, workspace)" \
      cargo clippy --release --workspace --all-targets --no-deps -- -D warnings
  fi

  run_step "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" build_workers

  run_step "nyx-engine contracts, layering, security & vvuq_report gates" bash -c '
    set -euo pipefail
    cargo test --release -p nyx-engine --test layering --test contracts
    cargo test --release -p nyx-engine --test it -- geomdesc:: api_docs:: path_guard:: format:: vvuq_phase5_report:: h5::
  '

  run_step "femcore contracts" bash -c '
    set -euo pipefail
    cargo test --release -p femcore --test contracts
    cargo test --release -p femcore --test it -- linalg_contract:: material_contract::
  '

  run_step "Workspace crate contracts (9 crates)" \
    cargo test --release \
      -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems \
      -p nyx-store -p nyx-mcp -p nyx-connect -p nyx-install \
      --test contracts

  run_step "nyx-script contract" cargo test --release -p nyx-script --test contract
  run_step "Website site-prep validation (--check)" \
    cargo run --release --manifest-path website/site-prep/Cargo.toml -- --check

  run_step "Telemetry dry-run smoke check" bash -c '
    if command -v python3 >/dev/null 2>&1; then
      python3 tools/vvuq_telemetry.py --dry-run
    fi
  '

  run_step "P0/P1 soundness, SSRF, proptest & finite_guard regressions" \
    bash -c '
      set -euo pipefail
      cargo test --release -p nyx-analysis --test it -- circuit_vvuq:: macromodel_vf:: pce_sobol::
      cargo test --release -p nyx-engine --lib material_fetch
      cargo test --release -p geom --test it -- props:: gds:: fuzz_gds::
      cargo test --release -p nyx-sms --test it -- finite_guard:: prestressed_modal:: degenerate_subgradient:: piezo_adjoints::
      cargo test --release -p nyx-dfs --test it -- finite_guard:: heat_bdf2_order:: conduction_adjoint::
      cargo test --release -p nyx-ems --test it -- finite_guard:: degenerate_subgradient:: dispersive_qnm::
      cargo test --release -p nyx-storage --test it -- fuzz_nyx_storage::
      cargo test --release -p nyx-script --test it -- fuzz_script_trace::
      cargo test --release -p nyx-mcp --test it -- fuzz_mcp_framing::
      cargo test --release -p femcore --test linalg -- nleigs
      cargo test --release -p nyx-engine --test it -- fuzz_path_and_archive:: dwr_amr:: phase4_macromodel_pce::
    '
}

run_tier2() {
  run_step "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" build_workers
  run_step "Full workspace --release test suite (includes nyx-storage gates, examples & validation)" \
    cargo test --release --workspace
  run_step "Differential portable-kernels & linalg_contract (--features portable-kernels)" \
    cargo test --release -p femcore --features portable-kernels --test it -- portable_kernels:: linalg_contract::
  run_step "femcore extra-solvers feature tests" \
    cargo test --release -p femcore --features extra-solvers --lib --test linalg
}

run_tier3() {
  run_step "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" build_workers
  run_step "Ignored deep verification tests" cargo test --release --workspace -- --ignored

  run_step "Subprocess NYX_THREADS={1,4} & NYX_FACTOR_THREADS={1,4} determinism matrix" bash -c '
    set -euo pipefail
    # Self-spawning cross-thread tests run once (each manages its own NYX_THREADS / NYX_FACTOR_THREADS children).
    cargo test --release -p geom --features parallel --test it -- arrangement:: determinism::
    cargo test --release -p femcore --test it -- periodic_mesh3d:: electro_amr:: rt_equilibration::
    cargo test --release -p nyx-dfs --test it -- qcap_solvers:: farfield_electro:: determinism::
    cargo test --release -p nyx-sms --test it -- determinism::
    cargo test --release -p nyx-ems --test it -- determinism::
    cargo test --release -p nyx-analysis --test it -- figure3d:: circuit_vvuq:: macromodel_vf::
    cargo test --release -p nyx-engine --test it -- squadds_engine_smoke:: dwr_amr:: vvuq_phase5_determinism::
    # Non-self-spawning thread-count parity sweeps.
    for nt in 1 4; do
      NYX_THREADS="$nt" cargo test --release -p femcore --test linalg -- determinism
      NYX_THREADS="$nt" cargo test --release -p femcore --test it -- portable_kernels::
      NYX_THREADS="$nt" cargo test --release -p femcore --features portable-kernels --test it -- portable_kernels::
      NYX_THREADS="$nt" cargo test --release -p nyx-ems --test it -- pml_mixed_curvilinear:: dispersive_qnm::
      NYX_THREADS="$nt" cargo test --release -p nyx-analysis --test it -- uq_cqed:: pce_sobol::
      NYX_THREADS="$nt" cargo test --release -p nyx-sms --test it -- prestressed_modal::
      NYX_THREADS="$nt" cargo test --release -p nyx-engine --test it -- vvuq_phase4_uq:: phase4_macromodel_pce::
    done
    for ft in 1 4; do
      NYX_THREADS=4 NYX_FACTOR_THREADS="$ft" cargo test --release -p nyx-ems --test it -- golden::golden_cavity_3d_box_v1 golden::golden_bloch_3d_wire_v1 golden::golden_driven_3d_prom_v1
    done
  '

  run_step "Full benchmarks/validation/ suites & R22 .fmsh oracle check" bash -c '
    set -euo pipefail
    cargo test --release -p nyx-engine --test it -- \
      validation_cqed_cross_code:: \
      validation_cqed_experiment:: \
      validation_cqed_tls_scqubits:: \
      validation_mems_piezo:: \
      validation_photonics:: \
      validation_thermal_nafems::
    cargo test --release -p femcore --test contracts -- mesh_fmsh_round_trip_and_version
    cargo test --release -p nyx-ems --test it -- golden::golden_soi_wire_and_hybrid_frozen_solver_oracles_r22
  '

  if [ "${VVUQ_SKIP_TELEMETRY:-0}" != "1" ] && command -v python3 >/dev/null 2>&1; then
    run_step "Quiet-runner best-of-3 telemetry ledger" \
      python3 tools/vvuq_telemetry.py \
        --trials "${VVUQ_TELEMETRY_TRIALS:-3}" \
        --out "${VVUQ_TELEMETRY_OUT:-runs/vvuq_telemetry.json}"
  fi

  if [ "$(uname -s)" = "Linux" ]; then
    if rustup toolchain list | grep -q '^nightly'; then
      # Non-rayon crates run cleanly under both Stacked Borrows and Tree Borrows + Strict Provenance.
      # Miri's default ±1-ULP float perturbation breaks exact Shewchuk EFT and analytic ellipse SDF assertions;
      # `-Zmiri-deterministic-floats` keeps all aliasing, provenance, leak, and UB checks enabled.
      for mode in stacked tree; do
        if [ "$mode" = "stacked" ]; then
          mflags="-Zmiri-disable-isolation -Zmiri-deterministic-floats"
        else
          mflags="-Zmiri-tree-borrows -Zmiri-strict-provenance -Zmiri-disable-isolation -Zmiri-deterministic-floats"
        fi
        run_step "Miri (${mode} borrows, non-rayon crates)" env MIRIFLAGS="$mflags" bash -c '
          set -euo pipefail
          # `crates/geom/src/` has zero non-Kani `unsafe` blocks; run the 15 fast core modules + 2 `scene` tests under Miri while heavy pure-safe 3D CAD/PLC3 tessellation tests run in Tier 1/2.
          cargo +nightly miri test -p geom --lib -- \
            arrange:: bvh:: curve:: curve3:: error:: expr:: gds:: labels:: math:: \
            poly_batch:: predicates:: prim:: ssi_tier1:: surface3:: topo3:: \
            scene::tests::scene_bvh3_classify_and_sdf_bound_match_brute_force \
            scene::tests::simplify_large_union_deduplicates_deterministically
          cargo +nightly miri test -p nyx-storage --lib
          # Third-party zlib-rs 0.6.8 `deflate::end`/`inflate::end` triggers Stacked/Tree Borrows UB; skip OS-path/symlink tests under Miri.
          cargo +nightly miri test -p nyx-install --lib -- --skip extract_nyxpack_rejects_expansion_past_declared_uncompressed_size --skip purge_cache_and_history_skips_symlinks_and_removes_regular_nyx_dirs --skip validate_install_root_rejects_bare_temp_and_unsafe_paths
          cargo +nightly miri test -p nyx-install --test contracts
          # Third-party zlib-rs 0.6.8 `deflate::end` (`zfree_rust`) triggers protector UB in `ZipWriter::finish` under both Stacked and Tree Borrows; `archive.rs` contains zero `unsafe` blocks.
          cargo +nightly miri test -p nyx-store --lib -- --skip archive::
        '
      done
      # Third-party `crossbeam-epoch 0.9.21` inside `rayon` requires Tree Borrows (without strict-provenance) and `-Zmiri-ignore-leaks` for global pool threads; `-Zmiri-deterministic-floats` prevents ±1-ULP trig perturbation in `nyx-physics::lumped` exact-equality checks.
      run_step "Miri (Tree Borrows + rayon, NYX_THREADS=2)" env NYX_THREADS=2 MIRIFLAGS="-Zmiri-tree-borrows -Zmiri-ignore-leaks -Zmiri-disable-isolation -Zmiri-deterministic-floats" bash -c '
        set -euo pipefail
        cargo +nightly miri test -p femcore --lib linalg::par::
        cargo +nightly miri test -p femcore --lib linalg::csr::
        cargo +nightly miri test -p femcore --lib linalg::basis::
        cargo +nightly miri test -p femcore --lib linalg::vecops::
        cargo +nightly miri test -p femcore --lib linalg::amg_elastic::
        cargo +nightly miri test -p nyx-physics --lib
      '
    else
      echo "ERROR: nightly toolchain + miri required for Tier 3 Miri checks" >&2
      exit 1
    fi

    if command -v cargo-kani >/dev/null 2>&1 || cargo kani --version >/dev/null 2>&1; then
      run_step "Kani K1 (femcore)" cargo kani -Z unstable-options --ignore-global-asm -p femcore \
        --harness verify_csr_rows_into \
        --harness verify_triplets_to_csr \
        --harness verify_csr_sum_all \
        --harness verify_raw_cols_disjoint_chunks \
        --harness verify_raw_cols_rejects_overflow
      run_step "Kani K2 (nyx-storage)" cargo kani -p nyx-storage \
        --harness verify_read_budget_no_overflow \
        --harness verify_check_shape_budget_core \
        --harness verify_check_shape_budget_overflow \
        --harness verify_packed_shape_from_tail_core \
        --harness verify_packed_5d_slice_bytes_core \
        --harness verify_packed_1d_slice_range_core
      run_step "Kani K3 (geom)" cargo kani -p geom \
        --harness verify_decode_ibm_f64_total \
        --harness verify_decode_ibm_f32_total \
        --harness verify_encode_ibm_f64_edge_cases \
        --harness verify_gds_ibm_and_framing
      run_step "Kani K4 (nyx-ems)" cargo kani -Z unstable-options --ignore-global-asm -p nyx-ems \
        --harness verify_checked_fdtd_grid_dims \
        --harness verify_checked_fdtd_grid_dims_cube_overflow \
        --harness verify_checked_fdtd_grid_dims_stride_overflow
    else
      echo "ERROR: cargo-kani required for Tier 3 Kani checks" >&2
      exit 1
    fi

    if command -v cargo-bolero >/dev/null 2>&1; then
      # Override `cargo-bolero 0.13.0`'s forced `-Clink-dead-code` flag to prevent `pulp v0.22.3` `E0080` compile errors under nightly.
      run_step "Bolero time-boxed libFuzzer + ASan campaigns (900s/target)" env RUSTFLAGS="-Clink-dead-code=no" bash -c '
        set -euo pipefail
        cargo +nightly bolero test -p geom --engine libfuzzer --sanitizer address -T 900s fuzz_gds::fuzz_gds_raw_bytes_no_panic
        cargo +nightly bolero test -p geom --engine libfuzzer --sanitizer address -T 900s fuzz_gds::fuzz_gds_structured_paths_rec_box_and_library_no_panic
        cargo +nightly bolero test -p nyx-storage --engine libfuzzer --sanitizer address -T 900s fuzz_nyx_storage::fuzz_nyx_storage_arbitrary_bytes_no_panic
        cargo +nightly bolero test -p nyx-storage --engine libfuzzer --sanitizer address -T 900s fuzz_nyx_storage::fuzz_nyx_storage_mutated_hdf5_images_and_budgets_no_panic
        cargo +nightly bolero test -p nyx-script --engine libfuzzer --sanitizer address -T 900s fuzz_script_trace::fuzz_trace_guard_and_formula_parse_no_panic
        cargo +nightly bolero test -p nyx-script --engine libfuzzer --sanitizer address -T 900s fuzz_script_trace::fuzz_kernel_timeout_and_bounded_printer_no_panic
        cargo +nightly bolero test -p nyx-engine --engine libfuzzer --sanitizer address -T 900s fuzz_path_and_archive::fuzz_path_guard_and_material_validation_no_panic
        cargo +nightly bolero test -p nyx-engine --engine libfuzzer --sanitizer address -T 900s fuzz_path_and_archive::fuzz_archive_raw_and_crafted_zips_no_panic
        cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address -T 900s fuzz_mcp_framing::fuzz_read_bounded_line_arbitrary_bytes_and_chunking
        cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address -T 900s fuzz_mcp_framing::fuzz_pump_reader_json_rpc_and_overload_invariants
        cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address -T 900s fuzz_mcp_framing::fuzz_session_name_backlog_and_session_cap_no_panic
      '
    else
      echo "ERROR: cargo-bolero required for Linux Tier 3 fuzzing checks" >&2
      exit 1
    fi
  else
    echo "NOTE: Nightly Miri, Kani (K1-K4), and Bolero LibFuzzer+ASan run on Linux."
  fi
}

case "$TIER" in
  1) run_tier1 ;;
  2) run_tier2 ;;
  3) run_tier3 ;;
  *)
    echo "Invalid tier '$TIER' (expected 1, 2, or 3)" >&2
    exit 2
    ;;
esac

echo "=== [VVUQ Tier ${TIER}] PASSED ==="
