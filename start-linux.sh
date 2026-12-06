#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
PYTHON="${PYTHON:-python3}"
if [[ ! -f static/runtime/manifest.json ]]; then "$PYTHON" -B install-runtime.py; fi
exec "$PYTHON" -B server.py "$@"
