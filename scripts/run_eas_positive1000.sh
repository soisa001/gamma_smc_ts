#!/usr/bin/env bash
# Resume the selected EAS array, then pack the scores and report matched-neutral power.
set -euo pipefail
cd "$(dirname "$0")/.."
raw="${EAS_POSITIVE_RAW:-$HOME/sim/eas_positive1000}"
workers="${EAS_WORKERS:-4}"
mkdir -p "$raw"
exec 9>"$raw/pipeline.lock"
flock -n 9 || { echo "A pipeline is running in $raw"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ -n "${EAS_PYTHON:-}" ]]; then
    run=(uv --no-config run --no-project --python "$EAS_PYTHON" python -u)
else
    run=(uv run --frozen --extra selection python -u)
fi
"${run[@]}" scripts/run_eas_positive1000.py --raw "$raw" --workers "$workers"
"${run[@]}" scripts/report_eas_positive1000.py prepare --raw "$raw" --workers "$workers"
"${run[@]}" scripts/report_eas_positive1000.py report
