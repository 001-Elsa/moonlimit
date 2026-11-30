#!/bin/sh
set -eu
cd "$(dirname "$0")"
moonlimit_python="${PYTHON_BIN:-python3}"
if ! "$moonlimit_python" -c 'import numpy' >/dev/null 2>&1; then
  moonlimit_python="$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3"
fi
if ! "$moonlimit_python" -c 'import numpy' >/dev/null 2>&1; then
  echo 'Validation needs Python with NumPy. Set PYTHON_BIN to that interpreter.' >&2
  exit 2
fi
exec "$moonlimit_python" validation/run-all.py
