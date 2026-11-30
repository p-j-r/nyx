#!/usr/bin/env bash
# Builds release binaries if needed and runs tools/verify_tutorials_and_benchmarks.py.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

TARGET_BASE="${CARGO_TARGET_DIR:-${REPO_ROOT}/target}"
if [[ ! -x "${TARGET_BASE}/release/nyx" ]] || [[ ! -x "${TARGET_BASE}/release/nyx-worker" ]] || [[ ! -x "${TARGET_BASE}/release/nyx-script-worker" ]]; then
  echo "Building release binaries (nyx, nyx-worker, nyx-script)..."
  cargo build --release -p nyx -p nyx-script
  cargo build --release -p nyx-engine --bin nyx-worke
fi

exec python3 "${SCRIPT_DIR}/verify_tutorials_and_benchmarks.py" "$@"
