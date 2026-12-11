#!/usr/bin/env bash
# Runs every fuzz target for ten minutes (Task 24.0.10, full tier).
set -u
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
cd "$ROOT/fuzz" || exit 2
status=0
for target in $(cargo +nightly fuzz list); do
  echo "== fuzz $target"
  cargo +nightly fuzz run "$target" -- -max_total_time=600 || status=1
done
exit "$status"
