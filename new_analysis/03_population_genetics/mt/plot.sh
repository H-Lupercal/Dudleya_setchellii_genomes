#!/usr/bin/env bash
# Plot only the mitochondrial FST matrix. Activate the expanded environment first.
set -euo pipefail
# Locate the shared code without changing the caller's working directory.
step_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
# The fixed argument comes last so this launcher cannot select the other organelle.
exec python "$step_dir/plot_fst.py" "$@" --organelle mt