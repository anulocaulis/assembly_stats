#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_yield_complexity.py

Scatter plot of assembly "yield" (total contig sequence in Mb) vs. "complexity"
(total contig count).  The "golden corner" is high yield + low contig count.

Figures produced
----------------
    plots/yield_complexity/yield_vs_complexity.png
    plots/yield_complexity/yield_vs_complexity_log.png   (log-scale y-axis)

CSV saved
---------
    plots/yield_complexity/data/yield_complexity_data.csv

Usage
-----
    python plot_yield_complexity.py
    python plot_yield_complexity.py --log summary_stats_log.txt --outdir plots/yield_complexity
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import pandas as pd
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_summary_stats import parse_summary_stats_log, classify_assembly_type  # noqa: E402

ASSEMBLY_TYPE_ORDER = ["long_read", "short_read", "hybrid_read"]


def _assembler_sort_key(assembler: str):
    assembly_type = classify_assembly_type(assembler)
    type_rank = ASSEMBLY_TYPE_ORDER.index(assembly_type) if assembly_type in ASSEMBLY_TYPE_ORDER else len(ASSEMBLY_TYPE_ORDER)
    return (type_rank, str(assembler))


# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------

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


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _prepare(df: pd.DataFrame) -> pd.DataFrame:
    df = df.drop_duplicates(
        subset=["sample", "assembler", "sequence_total_mb", "scaffold_total"],
        keep="first",
    ).copy()
    df = df.dropna(subset=["assembler", "sequence_total_mb", "scaffold_total"])
    if "assembly_type" not in df.columns:
        df["assembly_type"] = df["assembler"].map(classify_assembly_type)
    df["assembly_type"] = df["assembly_type"].fillna("short_read")
    type_order = ["long_read", "short_read", "hybrid_read"]
    df["assembly_type"] = pd.Categorical(
        df["assembly_type"],
        categories=type_order,
        ordered=True,
    )
    df = df.sort_values(["assembly_type", "assembler", "sample"]).reset_index(drop=True)
    return df


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def _draw_scatter(
    df: pd.DataFrame,
    assembler_order: list,
    palette: dict,
    ax: plt.Axes,
    log_y: bool,
) -> None:
    for assembler in assembler_order:
        sub = df[df["assembler"] == assembler]
        ax.scatter(
            sub["sequence_total_mb"],
            sub["scaffold_total"],
            label=assembler,
            color=palette[assembler],
            s=80,
            alpha=0.8,
            edgecolors="white",
            linewidths=0.5,
            zorder=3,
        )
        for _, row in sub.iterrows():
            ax.annotate(
                row["sample"],
                xy=(row["sequence_total_mb"], row["scaffold_total"]),
                xytext=(4, 3),
                textcoords="offset points",
                fontsize=6.5,
                color=palette[assembler],
                alpha=0.85,
            )

    ax.set_xlabel("Total Contig Sequence (Mb)")
    ax.set_ylabel("Total Contig Count" + (" (log scale)" if log_y else ""))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))

    if log_y:
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(
            mticker.FuncFormatter(lambda v, _: f"{int(v):,}" if v >= 1 else f"{v:.2g}")
        )
    else:
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))

    ax.legend(title="Assembler", bbox_to_anchor=(1.01, 1), loc="upper left")

    # Annotate golden corner (high x, low y)
    ax.annotate(
        "Golden corner\n(high yield, low fragmentation)",
        xy=(0.98, 0.04),
        xycoords="axes fraction",
        fontsize=8,
        color="forestgreen",
        va="bottom",
        ha="right",
        fontstyle="italic",
    )


def plot_yield_complexity(df: pd.DataFrame, outdir: str, data_dir: str) -> None:
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(data_dir, exist_ok=True)
    _apply_style()

    df = _prepare(df)
    assembler_order = sorted(df["assembler"].unique(), key=_assembler_sort_key)
    palette = dict(zip(assembler_order, sns.color_palette("muted", len(assembler_order))))

    csv_cols = ["sample", "assembler", "assembly_type", "sequence_total_mb", "scaffold_total",
                "n50_kbp", "l50", "gc_fraction"]
    out_cols = [c for c in csv_cols if c in df.columns]
    df[out_cols].to_csv(
        os.path.join(data_dir, "yield_complexity_data.csv"), index=False
    )
    print(f"Saved CSV: {os.path.join(data_dir, 'yield_complexity_data.csv')}")

    # Linear y-axis
    fig, ax = plt.subplots(figsize=(10, 7))
    _draw_scatter(df, assembler_order, palette, ax, log_y=False)
    ax.set_title('Assembly Yield vs. Complexity\n("Golden Corner" = high yield, low fragmentation)')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "yield_vs_complexity.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {os.path.join(outdir, 'yield_vs_complexity.png')}")

    # Log y-axis (useful when assemblers span orders of magnitude in contig count)
    fig, ax = plt.subplots(figsize=(10, 7))
    _draw_scatter(df, assembler_order, palette, ax, log_y=True)
    ax.set_title('Assembly Yield vs. Complexity (log contig count)\n("Golden Corner" = high yield, low fragmentation)')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "yield_vs_complexity_log.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {os.path.join(outdir, 'yield_vs_complexity_log.png')}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Scatter plot of assembly yield vs. contig complexity"
    )
    parser.add_argument("--log", default="summary_stats_log.txt")
    parser.add_argument("--outdir", default="plots/yield_complexity")
    parser.add_argument("--data-dir", default=os.path.join("data"))
    args = parser.parse_args()

    df = parse_summary_stats_log(args.log)
    if df.empty:
        raise SystemExit("No assembly blocks parsed. Check --log path.")

    plot_yield_complexity(df, args.outdir, args.data_dir)
    print(f"\nDone. {len(df)} assemblies across "
          f"{df['sample'].nunique()} samples / "
          f"{df['assembler'].nunique()} assemblers.")


if __name__ == "__main__":
    main()
