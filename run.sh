#!/bin/sh
set -eu
if [ "$#" -ne 1 ]; then
  echo "usage: ./run.sh INPUT.json" >&2
  exit 2
fi
# Read relative inputs in the caller's directory before changing to the project.
if [ ! -r "$1" ]; then
  echo "Cannot read input: $1" >&2
  exit 2
fi
moonlimit_input=$(cat "$1")
if [ -n "${MOON_BIN:-}" ]; then
  moonlimit_tool=$(command -v "$MOON_BIN") || { echo "MOON_BIN is not executable" >&2; exit 2; }
elif command -v moon >/dev/null 2>&1; then
  moonlimit_tool=$(command -v moon)
else
  moonlimit_tool="$HOME/.moon/bin/moon"
fi
case "$moonlimit_tool" in
  /*) ;;
  *) moonlimit_tool="$(pwd)/$moonlimit_tool" ;;
esac
if [ ! -x "$moonlimit_tool" ]; then
  echo "MoonBit not found. Install MoonBit or set MOON_BIN." >&2
  exit 2
fi
cd "$(dirname "$0")"
exec "$moonlimit_tool" run --target js cmd/main -- "$moonlimit_input"
