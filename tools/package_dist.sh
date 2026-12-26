#!/usr/bin/env bash
# Builds the release programs of nyx and invokes `nyx-pack` to produce dist/<name>/ (split layout),
# dist/<name>.zip, and the self-extracting installer dist/<name>-setup[.exe] with 96B NYXINST1 trailer (ADR 122).
# Usage: bash tools/package_dist.sh [name]  (default: nyx-main-<short commit>).
# Set CARGO_TARGET_DIR to a folder of your own when several Wot or jj workspaces build on one machine.
set -euo pipefail
cd "$(dirname "$0")/.."

read_wot_json_rev() {
    local path="$1"
    local short_key="$2"
    local full_key="$3"
    local full_len="$4"
    local out=""
    [ -f "$path" ] || return 0
    if command -v python3 >/dev/null 2>&1; then
        out=$(python3 -c 'import json, sys
path, sk, fk, flen = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
try:
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    r = str(d.get(sk) or "").strip() or str(d.get(fk) or "").strip()[:flen]
    print(r, end="")
except Exception:
    pass' "$path" "$short_key" "$full_key" "$full_len" 2>/dev/null || true)
    fi
    if [ -z "$out" ]; then
        out=$(sed -n "s/.*\"${short_key}\"[[:space:]]*:[[:space:]]*\"\([^\"]*\)\".*/\1/p" "$path" | head -n 1 || true)
        if [ -z "$out" ]; then
            out=$(sed -n "s/.*\"${full_key}\"[[:space:]]*:[[:space:]]*\"\([^\"]*\)\".*/\1/p" "$path" | head -n 1 | cut -c1-"$full_len" || true)
        fi
    fi
    printf '%s' "$out"
}

resolve_rev() {
    local rev=""
    if [ -n "${NYX_BUILD_WOT_REV:-}" ]; then
        rev="${NYX_BUILD_WOT_REV}"
    elif [ -n "${WOT_REV:-}" ]; then
        rev="${WOT_REV}"
    fi
    if [ -z "$rev" ]; then
        rev=$(read_wot_json_rev ".wot-ws/base-rev" "short_base_rev" "base_rev" 12)
    fi
    if [ -z "$rev" ]; then
        rev=$(read_wot_json_rev ".wot-ws/shim-state.json" "short_rev" "rev_id_40" 8)
    fi
    if [ -z "$rev" ] && command -v jj >/dev/null 2>&1; then
        rev=$(jj --ignore-working-copy log -r 'main' --no-graph -T 'commit_id.short(8)' 2>/dev/null || true)
    fi
    if [ -z "$rev" ] && command -v git >/dev/null 2>&1; then
        rev=$(git rev-parse --short=8 HEAD 2>/dev/null || true)
    fi
    rev=$(printf '%s' "$rev" | tr -cs 'A-Za-z0-9._-' '-' | sed 's/^-*//; s/-*$//')
    printf '%s' "${rev:-local}"
}

name="${1:-nyx-main-$(resolve_rev)}"
target="${CARGO_TARGET_DIR:-target}"

# Verify supply-chain dependency bans on normal runtime dependencies (SEC-17).
cargo tree --locked --workspace --target all -e normal --depth 0 >/dev/null
cargo tree --locked -p nyx -p nyx-engine -p nyx-mcp -p nyx-script --features gpu --target all -e normal --depth 0 >/dev/null
for banned in aws-lc-sys openssl-sys ring zstd-sys; do
    hits=$(cargo tree --locked --workspace --target all -e normal -i "$banned" 2>/dev/null || true)
    gpu_hits=$(cargo tree --locked -p nyx -p nyx-engine -p nyx-mcp -p nyx-script --features gpu --target all -e normal -i "$banned" 2>/dev/null || true)
    if [ -n "$hits" ] || [ -n "$gpu_hits" ]; then
        echo "error: forbidden normal dependency '$banned' found in workspace graph:" >&2
        [ -n "$hits" ] && echo "$hits" >&2
        [ -n "$gpu_hits" ] && echo "$gpu_hits" >&2
        exit 1
    fi
done

# Split nyx-install and GPU-enabled runtime engine builds to avoid unintended feature unification (SEC-18, ADR 146).
cargo build --profile dist --locked -p nyx -p nyx-engine -p nyx-mcp -p nyx-script --features gpu
cargo build --profile dist --locked -p nyx-connect -p nyx-install
if [ "${NYX_INSTALLER_NO_GUI:-0}" != "1" ]; then
    cargo build --profile dist --locked -p nyx-install --features gui --bin nyx-setup
fi

exe_ext=""
[ -f "$target/dist/nyx.exe" ] && exe_ext=".exe"

out="dist/$name"
rm -rf "$out"
"$target/dist/nyx-pack$exe_ext" \
    --target-dir "$target/dist" \
    --repo-root "." \
    --omit-worker \
    --dir "$out" \
    --self-extract "dist/$name-setup$exe_ext" \
    --zip "dist/$name.zip"

# Portability & pure-Rust runtime linkage verification (ADR 107, SEC-17, SEC-18):
# require zero external HDF5, MPI, libzstd, or OpenSSL dynamic dependencies.
check_runtime_deps() {
    local bin="$1"
    local hit=""
    if command -v otool >/dev/null 2>&1 && [ "$(uname -s)" = "Darwin" ]; then
        checked_bins=$((checked_bins + 1))
        hit="$({ otool -L "$bin" 2>/dev/null || true; } | { grep -iE 'libhdf5|libmpi|libzstd|libssl' || true; })"
    elif command -v objdump >/dev/null 2>&1 && [[ "$bin" == *.exe ]]; then
        checked_bins=$((checked_bins + 1))
        hit="$({ objdump -p "$bin" 2>/dev/null || true; } | { grep -iE 'DLL Name:.*(hdf5|zlib|mpi|zstd|ssl)' || true; })"
    elif command -v ldd >/dev/null 2>&1; then
        checked_bins=$((checked_bins + 1))
        hit="$({ ldd "$bin" 2>/dev/null || true; } | { grep -iE 'libhdf5|libmpi|libzstd|libssl' || true; })"
    elif command -v objdump >/dev/null 2>&1; then
        checked_bins=$((checked_bins + 1))
        hit="$({ objdump -p "$bin" 2>/dev/null || true; } | { grep -iE 'NEEDED.*(libhdf5|libmpi|libzstd|libssl)' || true; })"
    fi
    if [ -n "$hit" ]; then
        echo "error: unexpected dynamic runtime linkage in $bin (violates ADR 107 / SEC-17): $hit" >&2
        exit 1
    fi
}

checked_bins=0
for exe in nyx nyx-mcp nyx-script-worker nyx-connect nyx-uninstall; do
    bin="$out/bin/$exe$exe_ext"
    [ -f "$bin" ] || continue
    check_runtime_deps "$bin"
done
for exe in nyx-setup nyx-pack; do
    bin="$target/dist/$exe$exe_ext"
    [ -f "$bin" ] || continue
    check_runtime_deps "$bin"
done
if [ "$checked_bins" -gt 0 ]; then
    echo "verified zero dynamic hdf5/mpi/zstd/ssl dependencies across $checked_bins binaries (pure-Rust hdf5-pure + zlib-rs)"
fi
echo "packaged: $out (+ dist/$name-setup$exe_ext, dist/$name.zip)"
