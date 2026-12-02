#!/usr/bin/env bash
# Fetch pinned google-deepmind/code-verification (arm64-semantics) and build Arm64 + ProofLib.
# Supports NYX_FORMAL_VENDOR_SRC to copy a local prebuilt checkout (no symlinks outside formal/ so bwrap works)
# and NYX_LAKE_TASKSET (e.g. "0,1") to bound parallel Lake workers on memory-constrained CI runners.
set -euo pipefail

PINNED_REPO="https://github.com/google-deepmind/code-verification.git"
PINNED_SHA="8c8d371f1962ac73435c8eb148678991f5c3470d"

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
FORMAL_DIR=$(cd "$SCRIPT_DIR/.." && pwd)
VENDOR_DIR="$FORMAL_DIR/.vendor/code-verification"
ARM64_DIR="$VENDOR_DIR/arm64-semantics"

export PATH="$HOME/.elan/bin:$HOME/.cargo/bin:$PATH"
ulimit -S -s 524288 || true

run_lake() {
  if [ -n "${NYX_LAKE_TASKSET:-}" ] && command -v taskset >/dev/null 2>&1; then
    taskset -c "$NYX_LAKE_TASKSET" lake "$@"
  else
    lake "$@"
  fi
}

if [ -d "$ARM64_DIR/.git" ] || [ -d "$VENDOR_DIR/.git" ]; then
  ACTUAL_SHA=$(git -C "$VENDOR_DIR" rev-parse HEAD 2>/dev/null || echo "")
  if [ "$ACTUAL_SHA" != "$PINNED_SHA" ]; then
    echo "error: $VENDOR_DIR is at '$ACTUAL_SHA', expected '$PINNED_SHA'" >&2
    exit 1
  fi
  echo "code-verification already present at $PINNED_SHA"
elif [ -n "${NYX_FORMAL_VENDOR_SRC:-}" ]; then
  if [ ! -d "$NYX_FORMAL_VENDOR_SRC" ]; then
    echo "error: NYX_FORMAL_VENDOR_SRC directory does not exist: $NYX_FORMAL_VENDOR_SRC" >&2
    exit 1
  fi
  SRC_SHA=$(git -C "$NYX_FORMAL_VENDOR_SRC" rev-parse HEAD 2>/dev/null || echo "")
  if [ "$SRC_SHA" != "$PINNED_SHA" ]; then
    echo "error: NYX_FORMAL_VENDOR_SRC is at '$SRC_SHA', expected '$PINNED_SHA'" >&2
    exit 1
  fi
  echo "Copying prebuilt code-verification from $NYX_FORMAL_VENDOR_SRC -> $VENDOR_DIR ..."
  mkdir -p "$FORMAL_DIR/.vendor"
  cp -a "$NYX_FORMAL_VENDOR_SRC" "$VENDOR_DIR"
else
  echo "Cloning sparse code-verification @ $PINNED_SHA -> $VENDOR_DIR ..."
  mkdir -p "$FORMAL_DIR/.vendor"
  git clone --filter=blob:none --no-checkout --sparse "$PINNED_REPO" "$VENDOR_DIR"
  git -C "$VENDOR_DIR" sparse-checkout init --cone
  git -C "$VENDOR_DIR" sparse-checkout set arm64-semantics scripts
  git -C "$VENDOR_DIR" fetch --depth 1 origin "$PINNED_SHA"
  git -C "$VENDOR_DIR" checkout "$PINNED_SHA"
  git -C "$VENDOR_DIR" -c advice.detachedHead=false checkout -q "$PINNED_SHA"
fi

echo "Building Arm64 + ProofLib (incremental/cached)..."
(
  cd "$ARM64_DIR"
  run_lake build Arm64 ProofLib
)
echo "code-verification ready at $PINNED_SHA"
