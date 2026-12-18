#!/usr/bin/env sh
# Cargo rustc wrapper: every compiler invocation must run inside the guard.
#
# The resource guard exports RUSTC_WRAPPER to this script. Cargo passes the
# real compiler as the first argument, which guard-verify.sh execs after it
# has confirmed the memory ceiling and the no-swap limit.
set -eu
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "$SCRIPT_DIR/guard-verify.sh" -- "$@"
