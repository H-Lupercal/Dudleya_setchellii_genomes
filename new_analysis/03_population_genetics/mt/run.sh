#!/usr/bin/env bash
# Run only the mitochondrial analysis. Activate the expanded environment first.
set -euo pipefail
# Locate the shared code without changing the caller's working directory.
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
# The fixed argument comes last so this launcher cannot select the other organelle.
exec python "$step_dir/population_genetics.py" "$@" --organelle mt
