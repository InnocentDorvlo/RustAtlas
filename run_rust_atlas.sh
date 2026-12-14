#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
PORT="${1:-8765}"
PY="/Users/apple/miniconda3/envs/wheat_pangenome/bin/python"
if [ ! -x "$PY" ]; then
  PY="$(command -v python3)"
fi

if [ ! -f "$ROOT/data/rust_atlas.sqlite" ] || [ "${2:-}" = "--rebuild" ]; then
  "$PY" "$ROOT/backend/build_db.py"
fi
echo "Starting Rust Atlas Portal at http://127.0.0.1:${PORT}/"
exec "$PY" "$ROOT/backend/server.py" "$PORT"
