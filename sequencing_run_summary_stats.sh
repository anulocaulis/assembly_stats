#!/bin/bash
#SBATCH --job-name=sequencing_run_stats
#SBATCH --output=logs/sequencing_run_stats_%j.out
#SBATCH --error=logs/sequencing_run_stats_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=3-00:00:00
#SBATCH --partition=math-alderaan

# Usage:
#   sbatch sequencing_run_summary_stats.sh [RUNS_DIR] [LOG_FILE]
# Example:
#   sbatch sequencing_run_summary_stats.sh /storage/biology/projects/miller-lowry/beitner/data sequencing_run_summary_stats_log.txt

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="${SLURM_SUBMIT_DIR:-$SCRIPT_DIR}"
RUNS_DIR="${1:-$BASE_DIR/../data}"
LOG_FILE="${2:-sequencing_run_summary_stats_log.txt}"
WORKDIR="$(pwd)"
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

if [[ ! -f "$CONTAINER" ]]; then
  echo "Container not found. Set QC_TOOLS_CONTAINER or place qc_tools_miniconda.sif in a standard containers path." >&2
  exit 1
fi

if [[ ! -d "$RUNS_DIR" ]]; then
  echo "Runs directory not found: $RUNS_DIR" >&2
  exit 1
fi

mapfile -t sample_dirs < <(find "$RUNS_DIR" -mindepth 1 -maxdepth 1 -type d -name "S*" | sort)
if [[ ${#sample_dirs[@]} -eq 0 ]]; then
  echo "No sample directories found under: $RUNS_DIR" >&2
  exit 1
fi

processed_files=0
processed_samples=0

for sample_dir in "${sample_dirs[@]}"; do
  sample="$(basename "$sample_dir")"

  mapfile -t run_files < <(
    find "$sample_dir" -maxdepth 1 -type f \
      \( -name "*.fastq.gz" -o -name "*.fq.gz" -o -name "*.fastq" -o -name "*.fq" -o -name "*.bam" \) \
      | sort
  )

  if [[ ${#run_files[@]} -eq 0 ]]; then
    echo "Skipping $sample (no sequencing run files found)" >&2
    continue
  fi

  processed_samples=$((processed_samples + 1))

  for run_file in "${run_files[@]}"; do
    rel_path="${run_file#"$RUNS_DIR"/}"

    {
      echo "============================================================"
      echo "Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
      echo "Sample: $sample"
      echo "Input: $run_file"
      echo "Relative path: $rel_path"
      echo "============================================================"

      singularity exec -B "$WORKDIR:$WORKDIR,$RUNS_DIR:$RUNS_DIR" "$CONTAINER" \
        stats.sh in="$run_file"

      echo
    } >> "$LOG_FILE" 2>&1

    processed_files=$((processed_files + 1))
  done
done

if [[ $processed_files -eq 0 ]]; then
  echo "No sequencing run files processed under: $RUNS_DIR" >&2
  exit 1
fi

echo "Appended stats for $processed_files sequencing files across $processed_samples samples to $LOG_FILE"
