#!/usr/bin/env sh
# Cargo rustdoc wrapper: doc builds and doctests must run inside the guard.
#
# The resource guard exports RUSTDOC to this script. `rustdoc` in PATH is the
# real tool (this wrapper has a different name), so there is no recursion.
set -eu
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if ! command -v rustdoc >/dev/null 2>&1; then
  echo "guard-rustdoc: rustdoc was not found in PATH" >&2
  exit 1
fi
exec "$SCRIPT_DIR/guard-verify.sh" -- rustdoc "$@"
