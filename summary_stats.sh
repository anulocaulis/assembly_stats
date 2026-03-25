#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ASSEMBLIES_DIR="${1:-$SCRIPT_DIR/../data/assemblies}"
CONTAINER=""
LOG_FILE="summary_stats_log.txt"
WORKDIR="$(pwd)"

container_candidates=(
  "${QC_TOOLS_CONTAINER:-}"
  "$SCRIPT_DIR/containers/qc_tools_miniconda.sif"
  "$SCRIPT_DIR/../containers/qc_tools_miniconda.sif"
  "$SCRIPT_DIR/../Lowry-assemblies/containers/qc_tools_miniconda.sif"
)

for candidate in "${container_candidates[@]}"; do
  if [[ -n "$candidate" && -f "$candidate" ]]; then
    CONTAINER="$candidate"
    break
  fi
done

pick_final_assembly() {
  local assembly_dir="$1"
  local assembler="$2"
  local candidates=()

  case "$assembler" in
    flye)
      candidates=("$assembly_dir/flye.assembly.fasta" "$assembly_dir/assembly.fasta")
      ;;
    megahit)
      candidates=("$assembly_dir/megahit.final.contigs.fa" "$assembly_dir/final.contigs.fa")
      ;;
    metamdbg)
      candidates=("$assembly_dir/metamdbg.contigs.fasta" "$assembly_dir/contigs.fasta")
      ;;
    metaspades|metaspades_hybrid|spades)
      candidates=("$assembly_dir/contigs.fasta")
      ;;
    idbaud)
      candidates=("$assembly_dir/assembly.fasta")
      ;;
    *)
      candidates=(
        "$assembly_dir/assembly.fasta"
        "$assembly_dir/contigs.fasta"
        "$assembly_dir/final.contigs.fa"
      )
      ;;
  esac

  for candidate in "${candidates[@]}"; do
    if [[ -f "$candidate" ]]; then
      echo "$candidate"
      return 0
    fi
  done

  return 1
}

if [[ ! -f "$CONTAINER" ]]; then
  echo "Container not found. Set QC_TOOLS_CONTAINER or place qc_tools_miniconda.sif in a standard containers path." >&2
  exit 1
fi

if [[ ! -d "$ASSEMBLIES_DIR" ]]; then
  echo "Assemblies directory not found: $ASSEMBLIES_DIR" >&2
  exit 1
fi

mapfile -t sample_dirs < <(find "$ASSEMBLIES_DIR" -mindepth 1 -maxdepth 1 -type d -name "S*" | sort)
if [[ ${#sample_dirs[@]} -eq 0 ]]; then
  echo "No sample directories found under: $ASSEMBLIES_DIR" >&2
  exit 1
fi

shopt -s nullglob
assemblies=()
samples=()
assemblers=()

for sample_dir in "${sample_dirs[@]}"; do
  sample="$(basename "$sample_dir")"
  for asm_dir in "$sample_dir"/assembly.*; do
    [[ -d "$asm_dir" ]] || continue
    assembler="$(basename "$asm_dir")"
    assembler="${assembler#assembly.}"

    if assembly="$(pick_final_assembly "$asm_dir" "$assembler")"; then
      assemblies+=("$assembly")
      samples+=("$sample")
      assemblers+=("$assembler")
    else
      echo "Skipping $asm_dir (no canonical final FASTA found)" >&2
    fi
  done
done
shopt -u nullglob

if [[ ${#assemblies[@]} -eq 0 ]]; then
  echo "No canonical assembly FASTA files found under: $ASSEMBLIES_DIR" >&2
  exit 1
fi

for idx in "${!assemblies[@]}"; do
  assembly="${assemblies[$idx]}"
  sample="${samples[$idx]}"
  assembler="${assemblers[$idx]}"
  rel_path="${assembly#"$ASSEMBLIES_DIR"/}"

  {
    echo "============================================================"
    echo "Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "Sample: $sample"
    echo "Assembler: $assembler"
    echo "Assembly: $assembly"
    echo "Relative path: $rel_path"
    echo "============================================================"

    singularity exec -B "$WORKDIR:$WORKDIR,$ASSEMBLIES_DIR:$ASSEMBLIES_DIR" "$CONTAINER" \
      stats.sh in="$assembly"

    echo
  } >> "$LOG_FILE" 2>&1

done

echo "Appended stats for ${#assemblies[@]} assemblies to $LOG_FILE"