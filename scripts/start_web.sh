#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [ -x .venv/bin/python ]; then
  exec .venv/bin/python -B -m surface_workflow.web "$@"
fi
exec python3 -B -m surface_workflow.web "$@"
