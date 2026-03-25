#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_threshold_comparisons.py

Bar plots showing contig count and total sequence length above user-specified
minimum contig length thresholds, grouped by assembler and sample.

Figures produced (one per threshold)
------------------------------------
    plots/threshold_comparisons/<threshold>_contig_count.png
    plots/threshold_comparisons/<threshold>_contig_length.png

CSV saved
---------
    plots/threshold_comparisons/<threshold>_data.csv

Usage
-----
    python plot_threshold_comparisons.py --log summary_stats_log.txt
    python plot_threshold_comparisons.py --log summary_stats_log.txt --thresholds 100 250 500 1000 2500 --outdir plots/threshold_comparisons
"""

import argparse
import os
import sys
from typing import List, Dict, Optional

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import pandas as pd
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_summary_stats import parse_threshold_stats_log, classify_assembly_type  # noqa: E402

ASSEMBLY_TYPE_ORDER = ["long_read", "short_read", "hybrid_read"]


def _assembler_sort_key(assembler: str):
    assembly_type = classify_assembly_type(assembler)
    type_rank = ASSEMBLY_TYPE_ORDER.index(assembly_type) if assembly_type in ASSEMBLY_TYPE_ORDER else len(ASSEMBLY_TYPE_ORDER)
    return (type_rank, str(assembler))


def _sample_sort_key(sample: str) -> int:
    try:
        return int(sample[1:])
    except (ValueError, IndexError):
        return 0


def _apply_style() -> None:
    sns.set_context("notebook")
    sns.set_style("darkgrid")
    sns.set_palette("muted")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.titlesize": 14,
            "axes.labelsize": 12,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 9,
            "legend.title_fontsize": 10,
        }
    )


def _format_threshold_label(threshold_kbp: float) -> str:
    """Convert threshold in Kbp to human-readable label."""
    if threshold_kbp == 0:
        return "all"
    elif threshold_kbp < 1:
        return f"{int(threshold_kbp * 1000)}bp"
    elif threshold_kbp < 1000:
        if threshold_kbp == int(threshold_kbp):
            return f"{int(threshold_kbp)}kbp"
        else:
            return f"{threshold_kbp}kbp"
    else:
        mbp = threshold_kbp / 1000.0
        if mbp == int(mbp):
            return f"{int(mbp)}mbp"
        else:
            return f"{mbp}mbp"


def plot_threshold_comparisons(
    threshold_df: pd.DataFrame,
    thresholds_kbp: List[float],
    outdir: str,
) -> None:
    """
    Generate bar plots for contig count and length at specified thresholds.
    
    Parameters
    ----------
    threshold_df : pd.DataFrame
        DataFrame from parse_threshold_stats_log()
    thresholds_kbp : List[float]
        List of thresholds in Kbp to plot
    outdir : str
        Output directory for PNG files and CSV
    """
    if threshold_df.empty:
        print("Warning: threshold_df is empty, skipping threshold comparisons.")
        return

    os.makedirs(outdir, exist_ok=True)
    _apply_style()

    # Ensure assembly_type is present
    if "assembly_type" not in threshold_df.columns:
        threshold_df["assembly_type"] = threshold_df["assembler"].map(classify_assembly_type)
    threshold_df["assembly_type"] = threshold_df["assembly_type"].fillna("short_read")

    # Convert to categorical for proper ordering
    type_order = ["long_read", "short_read", "hybrid_read"]
    threshold_df["assembly_type"] = pd.Categorical(
        threshold_df["assembly_type"],
        categories=type_order,
        ordered=True,
    )

    all_assemblers = sorted(threshold_df["assembler"].unique(), key=_assembler_sort_key)
    all_samples = sorted(threshold_df["sample"].unique(), key=_sample_sort_key)
    palette = dict(zip(all_assemblers, sns.color_palette("muted", len(all_assemblers))))

    for threshold_kbp in thresholds_kbp:
        # Filter to rows at or above this threshold
        subset = threshold_df[threshold_df["threshold_kbp"] == threshold_kbp].copy()
        if subset.empty:
            print(f"Warning: no data for threshold {threshold_kbp} Kbp, skipping.")
            continue

        threshold_label = _format_threshold_label(threshold_kbp)

        # Prepare data for plotting
        plot_data = []
        for _, row in subset.iterrows():
            plot_data.append({
                "sample": row["sample"],
                "assembler": row["assembler"],
                "assembly_type": row["assembly_type"],
                "num_contigs": row["num_contigs"],
                "contig_length_bp": row["contig_length_bp"],
                "contig_length_mb": row["contig_length_bp"] / 1_000_000.0,
            })
        plot_df = pd.DataFrame(plot_data)

        # Save CSV
        csv_path = os.path.join(outdir, f"{threshold_label}_data.csv")
        plot_df.to_csv(csv_path, index=False)
        print(f"Saved CSV: {csv_path}")

        # Contig count plot
        fig, ax = plt.subplots(figsize=(12, 6))
        sns.barplot(
            data=plot_df,
            x="sample",
            y="num_contigs",
            hue="assembler",
            hue_order=all_assemblers,
            palette=palette,
            ax=ax,
        )
        ax.set_title(f"Contig Count ≥ {_format_threshold_label(threshold_kbp).upper()}")
        ax.set_xlabel("Sample")
        ax.set_ylabel("Number of Contigs")
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
        ax.legend(title="Assembler", bbox_to_anchor=(1.01, 1), loc="upper left")
        fig.tight_layout()
        count_path = os.path.join(outdir, f"{threshold_label}_contig_count.png")
        fig.savefig(count_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {count_path}")

        # Contig length plot
        fig, ax = plt.subplots(figsize=(12, 6))
        sns.barplot(
            data=plot_df,
            x="sample",
            y="contig_length_mb",
            hue="assembler",
            hue_order=all_assemblers,
            palette=palette,
            ax=ax,
        )
        ax.set_title(f"Total Contig Length ≥ {_format_threshold_label(threshold_kbp).upper()}")
        ax.set_xlabel("Sample")
        ax.set_ylabel("Total Contig Length (Mb)")
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.legend(title="Assembler", bbox_to_anchor=(1.01, 1), loc="upper left")
        fig.tight_layout()
        length_path = os.path.join(outdir, f"{threshold_label}_contig_length.png")
        fig.savefig(length_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {length_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Bar plots of contig count and length above specified thresholds"
    )
    parser.add_argument("--log", default="summary_stats_log.txt", help="Path to summary stats log")
    parser.add_argument(
        "--thresholds",
        type=float,
        nargs="+",
        default=[100, 250, 500, 1000, 2500],
        help="Thresholds in Kbp to plot (default: 100 250 500 1000 2500)",
    )
    parser.add_argument("--outdir", default="plots/threshold_comparisons", help="Output directory")
    args = parser.parse_args()

    threshold_df = parse_threshold_stats_log(args.log)
    if threshold_df.empty:
        raise SystemExit("No threshold rows parsed. Check --log path.")

    # Filter to requested thresholds
    available_thresholds = sorted(threshold_df["threshold_kbp"].unique())
    requested_thresholds = sorted(set(args.thresholds))
    missing = set(requested_thresholds) - set(available_thresholds)
    if missing:
        print(f"Warning: requested thresholds {missing} not found in log. Available: {available_thresholds}")
    
    valid_thresholds = [t for t in requested_thresholds if t in available_thresholds]
    if not valid_thresholds:
        raise SystemExit(f"No valid thresholds. Requested {requested_thresholds}, available {available_thresholds}")

    plot_threshold_comparisons(threshold_df, valid_thresholds, args.outdir)
    print(f"\nDone. Generated plots for {len(valid_thresholds)} thresholds.")


if __name__ == "__main__":
    main()
