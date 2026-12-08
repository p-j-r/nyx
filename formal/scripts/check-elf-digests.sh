#!/usr/bin/env bash
# Verify (and optionally rebuild or repair) AArch64 ELF and .text digests against
# formal/kernel-lock.json and per-harness translation.toml (zero .py files, ADR 13/155).
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
FORMAL_DIR=$(cd "$SCRIPT_DIR/.." && pwd)
REPO_ROOT=$(cd "$FORMAL_DIR/.." && pwd)
LOCK_FILE="$FORMAL_DIR/kernel-lock.json"
export PATH="$HOME/.elan/bin:$HOME/.cargo/bin:$PATH"

MODE="check"
REBUILD=0
REPAIR_TARGET=""

while [ $# -gt 0 ]; do
  case "$1" in
    --check)
      MODE="check"
      shift
      ;;
    --rebuild)
      REBUILD=1
      shift
      ;;
    --repair)
      MODE="repair"
      if [ $# -lt 2 ]; then
        echo "error: --repair requires <harness-name>" >&2
        exit 2
      fi
      REPAIR_TARGET="$2"
      shift 2
      ;;
    -h|--help)
      echo "Usage: $0 [--check [--rebuild]] | [--repair <nyx-fv-mixed|nyx-fv-storage|nyx-fv-curve3fp>]"
      exit 0
      ;;
    *)
      echo "error: unknown argument: $1" >&2
      exit 2
      ;;
  esac
done

find_llvm_objcopy() {
  local sysroot bin
  if command -v llvm-objcopy >/dev/null 2>&1; then
    command -v llvm-objcopy
    return 0
  fi
  sysroot=$(rustc --print sysroot 2>/dev/null || true)
  if [ -n "$sysroot" ]; then
    bin=$(find "$sysroot" -type f -name 'llvm-objcopy' 2>/dev/null | head -n 1 || true)
    if [ -n "$bin" ]; then
      printf '%s\n' "$bin"
      return 0
    fi
  fi
  return 1
}

OBJCOPY=$(find_llvm_objcopy) || {
  echo "error: llvm-objcopy not found (install rust component llvm-tools)" >&2
  exit 1
}

measure_text_sha() {
  local elf_path="$1"
  local tmp_in tmp_sec
  tmp_in=$(mktemp)
  tmp_sec=$(mktemp)
  cp "$elf_path" "$tmp_in"
  "$OBJCOPY" -O binary --only-section=.text "$tmp_in" "$tmp_sec" >/dev/null 2>&1
  local sha bytes
  sha=$(sha256sum "$tmp_sec" | awk '{print $1}')
  bytes=$(wc -c < "$tmp_sec" | tr -d ' ')
  rm -f "$tmp_in" "$tmp_sec"
  printf '%s %s\n' "$sha" "$bytes"
}

parse_lock_rows() {
  awk '
    /"name":/ { name=$0; sub(/^.*"name": *"/, "", name); sub(/".*$/, "", name) }
    /"harness":/ { harness=$0; sub(/^.*"harness": *"/, "", harness); sub(/".*$/, "", harness) }
    /"bin_name":/ { bin=$0; sub(/^.*"bin_name": *"/, "", bin); sub(/".*$/, "", bin) }
    /"elf":/ { elf=$0; sub(/^.*"elf": *"/, "", elf); sub(/".*$/, "", elf) }
    /"translation_toml":/ { toml=$0; sub(/^.*"translation_toml": *"/, "", toml); sub(/".*$/, "", toml) }
    /"module_prefix":/ { modp=$0; sub(/^.*"module_prefix": *"/, "", modp); sub(/".*$/, "", modp) }
    /"elf_sha256":/ { esha=$0; sub(/^.*"elf_sha256": *"/, "", esha); sub(/".*$/, "", esha) }
    /"text_sha256":/ { tsha=$0; sub(/^.*"text_sha256": *"/, "", tsha); sub(/".*$/, "", tsha) }
    /"text_bytes":/ {
      tbytes=$0; sub(/^.*"text_bytes": */, "", tbytes); sub(/[^0-9].*$/, "", tbytes)
      if (name != "") {
        printf "%s|%s|%s|%s|%s|%s|%s|%s|%s\n", name, harness, bin, elf, toml, modp, esha, tsha, tbytes
        name=""
      }
    }
  ' "$LOCK_FILE"
}

if [ "$MODE" = "check" ]; then
  rows=$(parse_lock_rows)
  if [ -z "$rows" ]; then
    echo "error: no artifacts parsed from $LOCK_FILE" >&2
    exit 1
  fi
  while IFS='|' read -r name harness bin elf toml modp lock_esha lock_tsha lock_tbytes; do
    elf_abs="$REPO_ROOT/$elf"
    toml_abs="$REPO_ROOT/$toml"
    harness_abs="$REPO_ROOT/$harness"
    [ -f "$elf_abs" ] || { echo "error: missing ELF $elf_abs" >&2; exit 1; }
    [ -f "$toml_abs" ] || { echo "error: missing translation.toml $toml_abs" >&2; exit 1; }

    toml_esha=$(sed -n 's/^elf_sha256 = "\(.*\)"/\1/p' "$toml_abs")
    actual_esha=$(sha256sum "$elf_abs" | awk '{print $1}')
    read -r actual_tsha actual_tbytes < <(measure_text_sha "$elf_abs")

    if [ "$toml_esha" != "$lock_esha" ]; then
      echo "error: $name translation.toml elf_sha256 ($toml_esha) != kernel-lock.json ($lock_esha)" >&2
      exit 1
    fi
    if [ "$actual_esha" != "$lock_esha" ]; then
      echo "error: $name committed ELF sha256 ($actual_esha) != kernel-lock.json ($lock_esha)" >&2
      exit 1
    fi
    if [ "$actual_tsha" != "$lock_tsha" ] || [ "$actual_tbytes" != "$lock_tbytes" ]; then
      echo "error: $name .text ($actual_tsha/$actual_tbytes B) != kernel-lock.json ($lock_tsha/$lock_tbytes B)" >&2
      exit 1
    fi

    echo "OK [committed] $name: elf=${actual_esha:0:12} .text=${actual_tsha:0:12} (${actual_tbytes} B)"

    if [ "$REBUILD" -eq 1 ]; then
      unset RUSTFLAGS || true
      (
        cd "$harness_abs"
        CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUSTFLAGS="-C codegen-units=1 -C relocation-model=static -C target-cpu=generic -C no-vectorize-slp -C no-vectorize-loops --remap-path-prefix=$REPO_ROOT=/nyx" \
          cargo build --release --target aarch64-unknown-linux-musl --locked
      )
      rebuilt_elf="$harness_abs/target/aarch64-unknown-linux-musl/release/$bin"
      rebuilt_esha=$(sha256sum "$rebuilt_elf" | awk '{print $1}')
      read -r rebuilt_tsha rebuilt_tbytes < <(measure_text_sha "$rebuilt_elf")
      if [ "$rebuilt_tsha" = "$lock_tsha" ] && [ "$rebuilt_tbytes" = "$lock_tbytes" ]; then
        if [ "$rebuilt_esha" = "$lock_esha" ]; then
          echo "OK [rebuilt]   $name: EXACT full-ELF + .text match (${rebuilt_esha:0:12})"
        else
          echo "OK [rebuilt]   $name: EXACT .text match (${rebuilt_tsha:0:12}); non-.text metadata differs (${rebuilt_esha:0:12})"
        fi
      else
        echo "error: $name rebuilt .text ($rebuilt_tsha/$rebuilt_tbytes B) != lock ($lock_tsha/$lock_tbytes B)" >&2
        exit 1
      fi
    fi
  done <<< "$rows"
  exit 0
fi

if [ "$MODE" = "repair" ]; then
  OBJ2LEAN="$FORMAL_DIR/.vendor/code-verification/arm64-semantics/tools/target/release/rust-obj2lean"
  [ -x "$OBJ2LEAN" ] || { echo "error: rust-obj2lean not found at $OBJ2LEAN" >&2; exit 1; }
  found=0
  rows=$(parse_lock_rows)
  while IFS='|' read -r name harness bin elf toml modp lock_esha lock_tsha lock_tbytes; do
    if [ "$name" != "$REPAIR_TARGET" ]; then
      continue
    fi
    found=1
    elf_abs="$REPO_ROOT/$elf"
    toml_abs="$REPO_ROOT/$toml"
    harness_abs="$REPO_ROOT/$harness"
    unset RUSTFLAGS || true
    (
      cd "$harness_abs"
      CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUSTFLAGS="-C codegen-units=1 -C relocation-model=static -C target-cpu=generic -C no-vectorize-slp -C no-vectorize-loops --remap-path-prefix=$REPO_ROOT=/nyx" \
        cargo build --release --target aarch64-unknown-linux-musl --locked
    )
    rebuilt_elf="$harness_abs/target/aarch64-unknown-linux-musl/release/$bin"
    cp "$rebuilt_elf" "$elf_abs"
    new_esha=$(sha256sum "$elf_abs" | awk '{print $1}')
    read -r new_tsha new_tbytes < <(measure_text_sha "$elf_abs")

    sed -i "s|^elf_sha256 = \".*\"|elf_sha256 = \"$new_esha\"|" "$toml_abs"
    awk -v tgt="$name" -v ne="$new_esha" -v nt="$new_tsha" -v nb="$new_tbytes" '
      /"name":/ { in_blk = ($0 ~ "\"" tgt "\"") }
      in_blk && /"elf_sha256":/ { sub(/"elf_sha256": "[^"]*"/, "\"elf_sha256\": \"" ne "\"") }
      in_blk && /"text_sha256":/ { sub(/"text_sha256": "[^"]*"/, "\"text_sha256\": \"" nt "\"") }
      in_blk && /"text_bytes":/ { sub(/"text_bytes": [0-9]+/, "\"text_bytes\": " nb); in_blk = 0 }
      { print }
    ' "$LOCK_FILE" > "${LOCK_FILE}.tmp" && mv "${LOCK_FILE}.tmp" "$LOCK_FILE"

    toml_tmp="${toml_abs}.repair.tmp"
    (
      trap 'rm -f "$toml_tmp"' EXIT
      awk -v root="$REPO_ROOT" '
        !inserted && /^\[/ {
          printf "rustflags = [\"--remap-path-prefix=%s=/nyx\"]\n\n", root
          inserted = 1
        }
        { print }
        END {
          if (!inserted) {
            printf "rustflags = [\"--remap-path-prefix=%s=/nyx\"]\n", root
          }
        }
      ' "$toml_abs" > "$toml_tmp"
      cd "$REPO_ROOT"
      "$OBJ2LEAN" \
        --config "${toml}.repair.tmp" \
        --out-dir "formal/binary/NyxBinary" \
        --module-prefix "$modp" \
        --multi-placed --placed-only
    )
    echo "REPAIRED $name: elf=$new_esha .text=$new_tsha (${new_tbytes} B)"
  done <<< "$rows"
  if [ "$found" -eq 0 ]; then
    echo "error: unknown harness '$REPAIR_TARGET' in $LOCK_FILE" >&2
    exit 1
  fi
fi
