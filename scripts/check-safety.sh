#!/usr/bin/env bash
# Enforces the safety rules from AGENTS.md:
#   - no unsafe blocks, functions, impls, traits or extern blocks;
#   - no allow(unsafe_code) or expect(unsafe_code) outside the documented pyo3
#     binding crate;
#   - no explicit memory-leak APIs (mem::forget, Box::leak, into_raw, ...).
#
# Usage: scripts/check-safety.sh [ROOT]
#   ROOT defaults to the repository root (the parent of this script).
#
# The workspace lints already deny unsafe_code. This script is the source-level
# backstop used by the resource guard and by scripts/check-rules.sh: it catches
# a relaxed lint or a leak-prone API before a command is allowed to run.
set -u

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="${1:-$(cd "$SCRIPT_DIR/.." && pwd)}"
PYO3_ALLOW="crates/xtalforge-python/src/lib.rs"
status=0

prune=( -path '*/target' -o -path '*/.git' -o -path '*/.venv'
        -o -path '*/node_modules' -o -path '*/.vitepress/cache'
        -o -path '*/.vitepress/dist' -o -path '*/pkg'
        -o -path '*/__pycache__' )

files=()
while IFS= read -r file; do
  files+=("$file")
done < <(
  find "$ROOT" \( "${prune[@]}" \) -prune -o -type f -name '*.rs' -print
)

if [ "${#files[@]}" -eq 0 ]; then
  echo "OK: no Rust files to check"
  exit 0
fi

# `unsafe` followed by a block, fn, impl, trait or extern is real unsafe code.
# The character class avoids matching identifiers such as `unsafe_name`.
unsafe_pattern='(^|[^[:alnum:]_])unsafe[[:space:]]*(\{|fn([^[:alnum:]_]|$)|impl([^[:alnum:]_]|$)|trait([^[:alnum:]_]|$)|extern([^[:alnum:]_]|$))'
allow_pattern='#[[:space:]]*!?[[:space:]]*\[[[:space:]]*(allow|expect)[[:space:]]*\([[:space:]]*unsafe_code'
leak_pattern='(^|[^[:alnum:]_])(mem::forget|Box::leak|Vec::leak|String::leak|Box::into_raw|Rc::into_raw|Arc::into_raw|CString::into_raw|OsString::into_raw|ManuallyDrop)([^[:alnum:]_]|$)'

report_matches() {
  local label="$1" pattern="$2" found
  found=$(grep -HnE "$pattern" "${files[@]}" 2>/dev/null || true)
  if [ -n "$found" ]; then
    echo "$label:"
    printf '%s\n' "$found" | sed "s#^$ROOT/##" | sed 's/^/    /'
    status=1
  fi
}

report_matches "UNSAFE CODE" "$unsafe_pattern"
report_matches "EXPLICIT LEAK API" "$leak_pattern"

# The pyo3 macros expand to FFI code; the crate documents a single local
# relaxation. Any other allow/expect of unsafe_code is rejected.
allows=$(grep -HnE "$allow_pattern" "${files[@]}" 2>/dev/null || true)
if [ -n "$allows" ]; then
  while IFS= read -r line; do
    file=${line%%:*}
    rel=${file#"$ROOT"/}
    if [ "$rel" != "$PYO3_ALLOW" ]; then
      echo "UNSAFE ALLOW outside $PYO3_ALLOW:"
      printf '%s\n' "${line#"$ROOT/"}" | sed 's/^/    /'
      status=1
    fi
  done <<< "$allows"
fi

if [ "$status" -eq 0 ]; then
  echo "OK: no unsafe code or explicit leak APIs"
fi
exit "$status"
