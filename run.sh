#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "$#" -ne 1 ]; then
  echo "usage: ./run.sh examples/mixed.json" >&2
  exit 2
fi
moonlimit_tool="${MOON_BIN:-$HOME/.moon/bin/moon}"
exec "$moonlimit_tool" run --target js cmd/main -- "$(cat "$1")"
