#!/usr/bin/env bash
# Checks that every deprecation inventory entry has its warning (Task 23.4.2).
set -u
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$ROOT" || exit 2
if [ ! -f docs/api/deprecations.json ]; then
  echo "missing docs/api/deprecations.json" >&2
  exit 1
fi
if [ -x "$ROOT/.venv/bin/python" ]; then
  python_command="$ROOT/.venv/bin/python"
else
  python_command=python3
fi
"$python_command" - <<'PY'
import json
import sys
from pathlib import Path

root = Path('.')
inventory = json.loads((root / 'docs/api/deprecations.json').read_text())
errors = 0
if inventory.get('removal_version') != '2.0.0':
    print('removal_version must be 2.0.0', file=sys.stderr)
    errors += 1
sources = {
    'rust': [root / 'crates/xtalforge-ff/src/uff/params.rs'],
    'python': [root / 'crates/xtalforge-python/src/phase9.rs'],
    'wasm': [root / 'crates/xtalforge-wasm/src/phase1.rs'],
    'cli': [root / 'crates/xtalforge-cli/src/symmetry.rs'],
}
for item in inventory.get('items', []):
    for field in ('surface', 'old', 'replacement', 'mechanism'):
        if not item.get(field):
            print(f"inventory entry misses {field}: {item}", file=sys.stderr)
            errors += 1
    surface = item['surface']
    text = '\n'.join(path.read_text() for path in sources.get(surface, []))
    old = item['old'].split('(')[0].strip()
    if old.startswith('--'):
        needle = 'visible_alias = "' + old.lstrip('-') + '"'
        extra = 'warn_deprecated'
    elif '::' in old:
        needle = old.split('::')[-1]
        extra = '#[deprecated'
    else:
        needle = old
        extra = 'deprecation_warning'
    if needle not in text or extra not in text:
        print(f"no warning for {surface} {item['old']}", file=sys.stderr)
        errors += 1
if errors:
    raise SystemExit(1)
print(f"OK: {len(inventory['items'])} deprecated items have a warning")
PY
