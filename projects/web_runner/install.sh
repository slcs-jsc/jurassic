#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
VENV="$ROOT/.venv"

if ! command -v python3 >/dev/null 2>&1; then
  echo "Python 3.10 or newer is required (python3 was not found)." >&2
  exit 1
fi
if ! python3 -c 'import sys; sys.exit(sys.version_info < (3, 10))'; then
  echo "Python 3.10 or newer is required; found $(python3 --version 2>&1)." >&2
  exit 1
fi

if [[ ! -x "$VENV/bin/python" ]]; then
  echo "Creating virtual environment in $VENV"
  python3 -m venv "$VENV" || {
    echo "Could not create the virtual environment; check that Python venv support is installed." >&2
    exit 1
  }
fi

echo "Installing JURASSIC Web Runner and development dependencies..."
cd "$ROOT"
PIP_NO_CACHE_DIR=1 "$VENV/bin/pip" install -e ".[dev]"
echo "Installation complete. Run ./check.sh, then ./start.sh."
