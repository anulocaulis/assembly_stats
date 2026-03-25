# Assembly Stats + Plotting Pipeline

This repository parses assembly `stats.sh` output and generates summary tables/plots for:

- **Full assemblies** (from `summary_stats_log.txt`)
- **Filtered assemblies** (from `ge1000_summary_stats.txt`)

It includes SLURM wrappers for both workflows and writes isolated outputs to:

- `full_assembly/`
- `filtered_assembly/`

---

## Repository Contents

### SLURM wrappers

- `ge1000_summary_stats.sh`
  - Finds `*ge1000*.fa` / `*ge1000*.fasta` files and appends `stats.sh` output to a log.
- `plot_full_assembly.sh`
  - Runs all plotting scripts on full assembly stats.
- `plot_filtered_assembly.sh`
  - Runs all plotting scripts on ge1000-filtered stats.

### Plot scripts

- `plot_summary_stats.py` — parsing + core summary plots + HTML report
- `plot_fragmentation.py` — N50/L50 fragmentation plots
- `plot_rarefaction.py` — per-sample rarefaction plots
- `plot_threshold_curves.py` — threshold retention curves across min contig lengths
- `plot_threshold_comparisons.py` — barplots at selected thresholds (contig count + total contig length)
- `plot_yield_complexity.py` — yield vs complexity plots

---

## Requirements

### Compute environment

- SLURM
- Partition used in wrappers: `math-alderaan`

### Runtime options for plotting wrappers

Wrappers auto-select one of these runtimes:

1. **Conda** (preferred): set `CONDA_ENV_NAME`
2. **Host Python** via `PYTHON_BIN` (default `python3`)
3. **Singularity container** (`qc_tools_miniconda.sif`)

Plotting requires:

- `pandas`
- `matplotlib`
- `seaborn`

### Container for ge1000 stats generation

`ge1000_summary_stats.sh` requires a container with `stats.sh` (typically `qc_tools_miniconda.sif`).

Container resolution order:

1. `QC_TOOLS_CONTAINER` env var
2. `./containers/qc_tools_miniconda.sif`
3. `../containers/qc_tools_miniconda.sif`
4. `../Lowry-assemblies/containers/qc_tools_miniconda.sif`
5. `/storage/biology/projects/miller-lowry/beitner/Lowry-assemblies/containers/qc_tools_miniconda.sif`

---

## Typical Workflow

### 1) Generate ge1000 stats log (filtered dataset)

```bash
sbatch ge1000_summary_stats.sh \
  /storage/biology/projects/miller-lowry/beitner/data/assemblies \
  ge1000_summary_stats.txt
```

### 2) Run filtered plotting pipeline

```bash
CONDA_ENV_NAME=visualization sbatch plot_filtered_assembly.sh \
  ge1000_summary_stats.txt \
  filtered_assembly
```

### 3) Run full plotting pipeline

```bash
CONDA_ENV_NAME=visualization sbatch plot_full_assembly.sh \
  summary_stats_log.txt \
  full_assembly
```

---

## Output Layout

Each wrapper writes to an output root with strict separation of plots/data:

```text
<out_root>/
  plots/
    summary_stats/
      report.html
      *.png
    fragmentation/
      *.png
    rarefaction/
      *.png
    threshold_curves/
      *.png
    threshold_comparisons/
      *contig_count.png
      *contig_length.png
      *_data.csv
    yield_complexity/
      *.png
  data/
    parsed_summary_stats.csv
    parsed_threshold_stats.csv
    fragmentation_data.csv
    rarefaction_data.csv
    yield_complexity_data.csv
```

---

## Threshold Comparison Plots

`plot_threshold_comparisons.py` generates side-by-side bar charts by sample + assembler at selected thresholds.

Default thresholds (Kbp):

- `100 250 500 1000 2500`

Example standalone run:

```bash
conda run -n visualization python plot_threshold_comparisons.py \
  --log ge1000_summary_stats.txt \
  --outdir filtered_assembly/plots/threshold_comparisons \
  --thresholds 100 250 500 1000 2500
```

---

## Notes

- Re-running wrappers against the **same output root** overwrites existing files with updated outputs.
- HTML report generation is wrapper-controlled using:
  - `plot_summary_stats.py --skip-report` during main plotting pass
  - `plot_summary_stats.py --report-only` as final step

---

## Monitoring Jobs

```bash
squeue -j <jobid1>,<jobid2>
sacct -j <jobid1>,<jobid2> --format=JobID,State,ExitCode,Elapsed
```

Check logs:

```bash
tail -n 50 logs/plot_filtered_assembly_<jobid>.out
tail -n 50 logs/plot_full_assembly_<jobid>.out
```
