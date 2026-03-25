#!/bin/bash
#SBATCH --job-name=plot_filtered_assembly
#SBATCH --output=logs/plot_filtered_assembly_%j.out
#SBATCH --error=logs/plot_filtered_assembly_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --partition=math-alderaan

# Usage:
#   sbatch plot_filtered_assembly.sh [LOG_FILE] [OUT_ROOT]
# Example:
#   sbatch plot_filtered_assembly.sh ge1000_summary_stats.txt filtered_assembly
#   CONDA_ENV_NAME=myenv sbatch plot_filtered_assembly.sh ge1000_summary_stats.txt filtered_assembly

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="${SLURM_SUBMIT_DIR:-$SCRIPT_DIR}"
LOG_FILE="${1:-$BASE_DIR/ge1000_summary_stats.txt}"
OUT_ROOT="${2:-$BASE_DIR/filtered_assembly}"
PLOTS_DIR="$OUT_ROOT/plots"
DATA_DIR="$OUT_ROOT/data"
PYTHON_BIN="${PYTHON_BIN:-python3}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-}"
CONTAINER=""

container_candidates=(
  "${QC_TOOLS_CONTAINER:-}"
  "$BASE_DIR/containers/qc_tools_miniconda.sif"
  "$BASE_DIR/../containers/qc_tools_miniconda.sif"
  "$BASE_DIR/../Lowry-assemblies/containers/qc_tools_miniconda.sif"
  "/storage/biology/projects/miller-lowry/beitner/Lowry-assemblies/containers/qc_tools_miniconda.sif"
)

for candidate in "${container_candidates[@]}"; do
  if [[ -n "$candidate" && -f "$candidate" ]]; then
    CONTAINER="$candidate"
    break
  fi
done

if [[ ! -f "$LOG_FILE" ]]; then
  echo "Log file not found: $LOG_FILE" >&2
  exit 1
fi

PLOT_IMPORT_CHECK='import pandas, matplotlib, seaborn'
RUN_MODE=""

if [[ -n "$CONDA_ENV_NAME" ]]; then
  if ! command -v conda >/dev/null 2>&1; then
    echo "CONDA_ENV_NAME is set but 'conda' command is not available in PATH." >&2
    exit 1
  fi
  if conda run -n "$CONDA_ENV_NAME" python -c "$PLOT_IMPORT_CHECK" >/dev/null 2>&1; then
    RUN_MODE="conda"
  else
    echo "Conda env '$CONDA_ENV_NAME' does not have required packages (pandas, matplotlib, seaborn)." >&2
    exit 1
  fi
elif command -v "$PYTHON_BIN" >/dev/null 2>&1 && "$PYTHON_BIN" -c "$PLOT_IMPORT_CHECK" >/dev/null 2>&1; then
  RUN_MODE="host"
elif [[ -n "$CONTAINER" ]] && command -v singularity >/dev/null 2>&1 && \
  singularity exec -B "$BASE_DIR:$BASE_DIR,$SCRIPT_DIR:$SCRIPT_DIR" "$CONTAINER" \
    python3 -c "$PLOT_IMPORT_CHECK" >/dev/null 2>&1; then
  RUN_MODE="container"
else
  echo "No plotting runtime found with required packages (pandas, matplotlib, seaborn)." >&2
  echo "Tried host Python: $PYTHON_BIN" >&2
  if [[ -n "$CONTAINER" ]]; then
    echo "Tried container Python: $CONTAINER" >&2
  fi
  echo "Set CONDA_ENV_NAME or PYTHON_BIN to an environment with these packages, or provide a compatible QC_TOOLS_CONTAINER." >&2
  exit 1
fi

run_py() {
  local script_path="$1"
  shift

  if [[ "$RUN_MODE" == "conda" ]]; then
    conda run -n "$CONDA_ENV_NAME" python "$script_path" "$@"
  elif [[ "$RUN_MODE" == "container" ]]; then
    singularity exec -B "$BASE_DIR:$BASE_DIR,$SCRIPT_DIR:$SCRIPT_DIR" "$CONTAINER" \
      python3 "$script_path" "$@"
  else
    "$PYTHON_BIN" "$script_path" "$@"
  fi
}

mkdir -p \
  "$PLOTS_DIR/summary_stats" \
  "$PLOTS_DIR/fragmentation" \
  "$PLOTS_DIR/rarefaction" \
  "$PLOTS_DIR/threshold_curves" \
  "$PLOTS_DIR/threshold_comparisons" \
  "$PLOTS_DIR/yield_complexity" \
  "$DATA_DIR"

echo "Using log file: $LOG_FILE"
echo "Writing plots under: $OUT_ROOT"
if [[ "$RUN_MODE" == "container" ]]; then
  echo "Running plots in container: $CONTAINER"
elif [[ "$RUN_MODE" == "conda" ]]; then
  echo "Running plots in conda env: $CONDA_ENV_NAME"
else
  echo "Running plots with host Python: $PYTHON_BIN"
fi

run_py "$BASE_DIR/plot_summary_stats.py" \
  --log "$LOG_FILE" \
  --outdir "$PLOTS_DIR/summary_stats" \
  --data-dir "$DATA_DIR" \
  --plots-root "$PLOTS_DIR" \
  --skip-report

run_py "$BASE_DIR/plot_fragmentation.py" \
  --log "$LOG_FILE" \
  --outdir "$PLOTS_DIR/fragmentation" \
  --data-dir "$DATA_DIR"

run_py "$BASE_DIR/plot_rarefaction.py" \
  --log "$LOG_FILE" \
  --outdir "$PLOTS_DIR/rarefaction" \
  --data-dir "$DATA_DIR"

run_py "$BASE_DIR/plot_threshold_curves.py" \
  --log "$LOG_FILE" \
  --outdir "$PLOTS_DIR/threshold_curves"

run_py "$BASE_DIR/plot_threshold_comparisons.py" \
  --log "$LOG_FILE" \
  --outdir "$PLOTS_DIR/threshold_comparisons"

run_py "$BASE_DIR/plot_yield_complexity.py" \
  --log "$LOG_FILE" \
  --outdir "$PLOTS_DIR/yield_complexity" \
  --data-dir "$DATA_DIR"

run_py "$BASE_DIR/plot_summary_stats.py" \
  --outdir "$PLOTS_DIR/summary_stats" \
  --plots-root "$PLOTS_DIR" \
  --report-only

echo "Completed filtered-assembly plotting. Outputs in: $OUT_ROOT"
