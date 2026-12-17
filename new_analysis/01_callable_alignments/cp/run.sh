#!/usr/bin/env bash
# Run only cp callable alignment preparation using the active environment.
set -euo pipefail
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
exec python -B "$step_dir/build_alignment.py" "$@" --organelle cp
