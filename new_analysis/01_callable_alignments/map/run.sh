#!/usr/bin/env bash
# Prepare and checkpoint shared CP/MT BAMs in the active environment.
set -euo pipefail
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
exec python -B "$step_dir/mapping_cache.py" "$@"