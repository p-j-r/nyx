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
REAL_GIT="${WOT_REAL_GIT_BIN:-git}"

export PATH="$HOME/.elan/bin:$HOME/.cargo/bin:$PATH"
ulimit -S -s 524288 || true

run_lake() {
  if [ -n "${NYX_LAKE_TASKSET:-}" ] && command -v taskset >/dev/null 2>&1; then
    taskset -c "$NYX_LAKE_TASKSET" lake "$@"
  else
    lake "$@"
  fi
}

write_vendor_markers() {
  printf '%s\n' "$PINNED_SHA" > "$VENDOR_DIR/.pinned_rev"
  if command -v sha256sum >/dev/null 2>&1; then
    (cd "$ARM64_DIR" && find . -type f ! -path './.git/*' | LC_ALL=C sort | xargs -r sha256sum | sha256sum | awk '{print $1}') > "$VENDOR_DIR/.pinned_sha256"
  elif command -v shasum >/dev/null 2>&1; then
    (cd "$ARM64_DIR" && find . -type f ! -path './.git/*' | LC_ALL=C sort | xargs -r shasum -a 256 | shasum -a 256 | awk '{print $1}') > "$VENDOR_DIR/.pinned_sha256"
  fi
}

STAGE_DIR=""
cleanup_stage() {
  if [ -n "${STAGE_DIR:-}" ] && [ -d "$STAGE_DIR" ]; then
    rm -rf "$STAGE_DIR"
  fi
}
trap cleanup_stage EXIT

if [ -f "$VENDOR_DIR/.pinned_rev" ] && [ -d "$ARM64_DIR" ]; then
  ACTUAL_SHA=$(tr -d '\r\n' < "$VENDOR_DIR/.pinned_rev")
  if [ "$ACTUAL_SHA" != "$PINNED_SHA" ]; then
    echo "error: $VENDOR_DIR is at '$ACTUAL_SHA', expected '$PINNED_SHA'" >&2
    exit 1
  fi
  echo "code-verification already present at $PINNED_SHA"
elif [ -d "$ARM64_DIR/.git" ] || [ -d "$VENDOR_DIR/.git" ]; then
  ACTUAL_SHA=$("$REAL_GIT" -C "$VENDOR_DIR" rev-parse HEAD 2>/dev/null || echo "")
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
  if [ -f "$NYX_FORMAL_VENDOR_SRC/.pinned_rev" ]; then
    SRC_SHA=$(tr -d '\r\n' < "$NYX_FORMAL_VENDOR_SRC/.pinned_rev")
  else
    SRC_SHA=$("$REAL_GIT" -C "$NYX_FORMAL_VENDOR_SRC" rev-parse HEAD 2>/dev/null || echo "")
  fi
  if [ "$SRC_SHA" != "$PINNED_SHA" ]; then
    echo "error: NYX_FORMAL_VENDOR_SRC is at '$SRC_SHA', expected '$PINNED_SHA'" >&2
    exit 1
  fi
  echo "Staging prebuilt code-verification from $NYX_FORMAL_VENDOR_SRC -> $VENDOR_DIR ..."
  STAGE_DIR=$(mktemp -d "${TMPDIR:-/tmp}/nyx-arm64-semantics.XXXXXX")
  cp -a "$NYX_FORMAL_VENDOR_SRC"/. "$STAGE_DIR"/
  rm -rf "$STAGE_DIR/.git" "$STAGE_DIR/arm64-semantics/.git"
  mkdir -p "$FORMAL_DIR/.vendor"
  rm -rf "$VENDOR_DIR"
  mv "$STAGE_DIR" "$VENDOR_DIR"
  STAGE_DIR=""
  write_vendor_markers
else
  echo "Staging sparse code-verification @ $PINNED_SHA in TMPDIR -> $VENDOR_DIR ..."
  STAGE_DIR=$(mktemp -d "${TMPDIR:-/tmp}/nyx-arm64-semantics.XXXXXX")
  "$REAL_GIT" clone --filter=blob:none --no-checkout --sparse "$PINNED_REPO" "$STAGE_DIR"
  "$REAL_GIT" -C "$STAGE_DIR" sparse-checkout init --cone
  "$REAL_GIT" -C "$STAGE_DIR" sparse-checkout set arm64-semantics scripts
  "$REAL_GIT" -C "$STAGE_DIR" fetch --depth 1 origin "$PINNED_SHA"
  "$REAL_GIT" -C "$STAGE_DIR" -c advice.detachedHead=false checkout -q "$PINNED_SHA"
  ACTUAL_SHA=$("$REAL_GIT" -C "$STAGE_DIR" rev-parse HEAD 2>/dev/null || echo "")
  if [ "$ACTUAL_SHA" != "$PINNED_SHA" ]; then
    echo "error: staged clone resolved '$ACTUAL_SHA', expected '$PINNED_SHA'" >&2
    exit 1
  fi
  rm -rf "$STAGE_DIR/.git" "$STAGE_DIR/arm64-semantics/.git"
  mkdir -p "$FORMAL_DIR/.vendor"
  rm -rf "$VENDOR_DIR"
  mv "$STAGE_DIR" "$VENDOR_DIR"
  STAGE_DIR=""
  write_vendor_markers
fi

echo "Building Arm64 + ProofLib (incremental/cached)..."
(
  cd "$ARM64_DIR"
  run_lake build Arm64 ProofLib
)
echo "code-verification ready at $PINNED_SHA"
