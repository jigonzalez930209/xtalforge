#!/usr/bin/env bash
# Builds the optional threaded WebAssembly package (Tasks 23.3.4 and 12.3.5).
#
# The default `scripts/build-wasm-packages.sh` artifacts stay single-threaded.
# This script builds a second full-surface package with `wasm-bindgen-rayon`
# for cross-origin-isolated pages: it enables Rust atomics + shared linear
# memory, imports that memory (so workers share it), exports the TLS symbols
# wasm-bindgen's threads transform needs, and rebuilds std with
# `-Z build-std=panic_abort,std` using a pinned nightly toolchain.
#
# Output: crates/xtalforge-wasm/pkg/threaded/xtalforge_wasm_threaded.{js,wasm}
# Package name: xtalforge-wasm-threaded. The generated JS exposes
# `initThreadPool(n)`; callers must `await init()`, then
# `await initThreadPool(n)` before invoking parallel operations.
#
# Usage:
#   scripts/build-wasm-threaded.sh
# Environment:
#   XTALFORGE_THREADED_TOOLCHAIN  nightly toolchain (default nightly-2026-05-24)
#   XTALFORGE_WASM_OPT=1          also run binaryen wasm-opt on the result
#
# The determinism test loads both packages in a cross-origin-isolated Chromium
# page and checks identical results; run it through scripts/resource-guard.sh.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
WASM_DIR="$ROOT/crates/xtalforge-wasm"
TOOLCHAIN="${XTALFORGE_THREADED_TOOLCHAIN:-nightly-2026-05-24}"
OUT="$WASM_DIR/pkg/threaded"
OUT_NAME="xtalforge_wasm_threaded"

if ! command -v wasm-pack >/dev/null 2>&1; then
  echo "build-wasm-threaded: wasm-pack is not installed" >&2
  exit 2
fi
if ! rustup run "$TOOLCHAIN" rustc --version >/dev/null 2>&1; then
  echo "build-wasm-threaded: nightly toolchain $TOOLCHAIN is missing" >&2
  exit 2
fi
if ! rustup component list --toolchain "$TOOLCHAIN" --installed | grep -qx 'rust-src'; then
  echo "build-wasm-threaded: $TOOLCHAIN needs rust-src (rustup component add rust-src --toolchain $TOOLCHAIN)" >&2
  exit 2
fi
if [ ! -f "$WASM_DIR/pkg/xtalforge_wasm.js" ]; then
  echo "build-wasm-threaded: build the single-threaded full package first (scripts/build-wasm-packages.sh full)" >&2
  exit 2
fi

FLAGS="-C target-feature=+atomics,+bulk-memory,+mutable-globals"
FLAGS="$FLAGS -C link-arg=--shared-memory"
FLAGS="$FLAGS -C link-arg=--import-memory"
FLAGS="$FLAGS -C link-arg=--max-memory=1073741824"
FLAGS="$FLAGS -C link-arg=--export=__heap_base"
FLAGS="$FLAGS -C link-arg=--export=__data_end"
FLAGS="$FLAGS -C link-arg=--export=__wasm_init_tls"
FLAGS="$FLAGS -C link-arg=--export=__tls_size"
FLAGS="$FLAGS -C link-arg=--export=__tls_align"
FLAGS="$FLAGS -C link-arg=--export=__tls_base"

echo "== building threaded package ($TOOLCHAIN)"
(
  cd "$WASM_DIR"
  RUSTFLAGS="$FLAGS" RUSTUP_TOOLCHAIN="$TOOLCHAIN" \
    wasm-pack build --release --no-opt --target web \
      --out-dir pkg/threaded --out-name "$OUT_NAME" \
      --features threaded -Z build-std=panic_abort,std
)

python3 - "$OUT/package.json" <<'PY'
import json
import sys
from pathlib import Path

path = Path(sys.argv[1])
doc = json.loads(path.read_text())
doc["name"] = "xtalforge-wasm-threaded"
doc["description"] = "WebAssembly bindings for xtalforge (optional threaded build)."
path.write_text(json.dumps(doc, indent=2) + "\n")
PY

if [ "${XTALFORGE_WASM_OPT:-0}" = "1" ] && command -v wasm-opt >/dev/null 2>&1; then
  echo "== optimizing threaded wasm with binaryen"
  wasm-opt -Oz --enable-threads --enable-bulk-memory --enable-mutable-globals \
    --enable-reference-types --enable-multivalue --enable-simd \
    --enable-nontrapping-float-to-int --enable-sign-ext \
    "$OUT/${OUT_NAME}_bg.wasm" -o "$OUT/${OUT_NAME}_bg.wasm"
fi

PYTHON="$ROOT/.venv/bin/python"
[ -x "$PYTHON" ] || PYTHON=python3
"$PYTHON" "$WASM_DIR/tests/threaded.py"
