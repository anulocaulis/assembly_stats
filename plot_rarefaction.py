#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_rarefaction.py

Cumulative-length rarefaction curves derived from the minimum-scaffold-length
threshold tables.  For each assembly, the threshold table tells us how many
contigs are >= each length and their total nucleotide contribution.  Sorting
from the most-restrictive threshold (fewest, longest contigs) to no threshold
(all contigs) directly gives the cumulative curve from the "best" contigs
inward.

Figures produced (one per sample)
----------------------------------
    plots/rarefaction/<sample>_rarefaction_mb.png     -- y-axis: cumulative Mb
    plots/rarefaction/<sample>_rarefaction_pct.png    -- y-axis: % of total length

CSV saved
---------
    plots/rarefaction/data/rarefaction_data.csv

Usage
-----
    python plot_rarefaction.py
    python plot_rarefaction.py --log summary_stats_log.txt --outdir plots/rarefaction

Interpretation
--------------
    Steep curve: most sequence is in a few large contigs  (good, less fragmented)
    Shallow curve: sequence is spread across many small fragments (fragmented)
"""

import argparse
import os
import sys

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
            "xtick.labelsize": 9,
            "ytick.labelsize": 10,
            "legend.fontsize": 9,
            "legend.title_fontsize": 10,
        }
    )


# ---------------------------------------------------------------------------
# Data preparation
# ---------------------------------------------------------------------------

def _prepare(df: pd.DataFrame) -> pd.DataFrame:
    """
    Deduplicate and add cumulative-percentage column.

    The threshold table row at threshold T already stores the cumulative
    length and count of all contigs >= T.  Sorting by threshold_kbp
    descending (most restrictive first) gives the rarefaction curve from
    the longest contig inward.

    Added columns
    -------------
    contig_length_mb    : contig_length_bp / 1e6
    contig_length_pct   : contig_length_bp / "All"-row total * 100
    """
    df = df.drop_duplicates(
        subset=["sample", "assembler", "threshold_label",
                "contig_length_bp", "num_contigs"],
        keep="first",
    ).copy()
    if "assembly_type" not in df.columns:
        df["assembly_type"] = df["assembler"].map(classify_assembly_type)
    df["assembly_type"] = df["assembly_type"].fillna("short_read")
    type_order = ["long_read", "short_read", "hybrid_read"]
    df["assembly_type"] = pd.Categorical(
        df["assembly_type"],
        categories=type_order,
        ordered=True,
    )

    # "All" row is the 100% baseline for each assembly
    base = (
        df[df["threshold_label"] == "All"]
        .drop_duplicates(subset=["sample", "assembler"], keep="first")
        [["sample", "assembler", "contig_length_bp"]]
        .rename(columns={"contig_length_bp": "_total_bp"})
    )

    df = df.merge(base, on=["sample", "assembler"], how="left")
    df["contig_length_mb"]  = df["contig_length_bp"] / 1_000_000.0
    df["contig_length_pct"] = df["contig_length_bp"] / df["_total_bp"] * 100.0
    df = df.drop(columns=["_total_bp"])

    # Sort so the curve runs from the longest (fewest) contigs to all contigs
    df = df.sort_values(
        ["assembly_type", "assembler", "sample", "threshold_kbp"],
        ascending=[True, True, True, False],
    )
    return df


# ---------------------------------------------------------------------------
# Per-sample plot
# ---------------------------------------------------------------------------

def _draw_sample(
    sample_df: pd.DataFrame,
    sample: str,
    assembler_order: list,
    assembler_color: dict,
    y_col: str,
    ylabel: str,
    ylim: "tuple | None",
    yformatter: mticker.Formatter,
    subtitle: str,
    outpath: str,
) -> None:
    fig, ax = plt.subplots(figsize=(9, 5.5))
    fig.suptitle(f"{sample} -- {subtitle}", fontsize=14)

    for assembler in assembler_order:
        asm_df = (
            sample_df[sample_df["assembler"] == assembler]
            .dropna(subset=["num_contigs", y_col])
        )
        if asm_df.empty:
            continue

        # Anchor curve at origin (0 contigs, 0 length)
        x_vals = pd.concat(
            [pd.Series([0], dtype=float), asm_df["num_contigs"].astype(float)],
            ignore_index=True,
        )
        y_vals = pd.concat(
            [pd.Series([0.0]), asm_df[y_col].astype(float)],
            ignore_index=True,
        )

        color = assembler_color[assembler]
        ax.fill_between(x_vals, y_vals, alpha=0.12, color=color)
        ax.plot(x_vals, y_vals, color=color, linewidth=2, label=assembler)
        ax.scatter(
            asm_df["num_contigs"], asm_df[y_col],
            color=color, s=22, zorder=4,
        )

    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(
        mticker.FuncFormatter(
            lambda v, _: (
                f"{int(v):,}" if v >= 1 else f"{v:.2g}"
            )
        )
    )
    ax.set_xlabel("Cumulative contig count (longest to shortest, log scale)")
    ax.set_ylabel(ylabel)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.yaxis.set_major_formatter(yformatter)

    ax.legend(
        title="Assembler",
        bbox_to_anchor=(1.01, 1),
        loc="upper left",
        borderaxespad=0,
    )

    # Steep-curve annotation
    ax.annotate(
        "Steep = most sequence\nin a few large contigs",
        xy=(0.03, 0.95),
        xycoords="axes fraction",
        fontsize=8,
        color="forestgreen",
        va="top",
        fontstyle="italic",
    )

    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {outpath}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def plot_rarefaction(threshold_df: pd.DataFrame, outdir: str, data_dir: str) -> None:
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(data_dir, exist_ok=True)
    _apply_style()

    df = _prepare(threshold_df)

    # Save prepared data
    df.to_csv(os.path.join(data_dir, "rarefaction_data.csv"), index=False)
    print(f"Saved CSV: {os.path.join(data_dir, 'rarefaction_data.csv')}")

    sample_order = sorted(
        df["sample"].unique(),
        key=lambda x: int(x[1:]) if x and x[1:].isdigit() else x,
    )
    assembler_order = sorted(df["assembler"].unique(), key=_assembler_sort_key)
    palette = sns.color_palette("muted", n_colors=len(assembler_order))
    assembler_color = dict(zip(assembler_order, palette))

    mb_fmt  = mticker.FuncFormatter(lambda v, _: f"{v:,.0f} Mb")
    pct_fmt = mticker.FuncFormatter(lambda v, _: f"{v:.0f}%")

    for sample in sample_order:
        sdf = df[df["sample"] == sample]

        _draw_sample(
            sample_df=sdf,
            sample=sample,
            assembler_order=assembler_order,
            assembler_color=assembler_color,
            y_col="contig_length_mb",
            ylabel="Cumulative Contig Length (Mb)",
            ylim=None,
            yformatter=mb_fmt,
            subtitle="Cumulative Contig Length (longest first)",
            outpath=os.path.join(outdir, f"{sample}_rarefaction_mb.png"),
        )

        _draw_sample(
            sample_df=sdf,
            sample=sample,
            assembler_order=assembler_order,
            assembler_color=assembler_color,
            y_col="contig_length_pct",
            ylabel="Cumulative Contig Length (% of total)",
            ylim=(0, 105),
            yformatter=pct_fmt,
            subtitle="Cumulative Contig Length % (longest first)",
            outpath=os.path.join(outdir, f"{sample}_rarefaction_pct.png"),
        )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot per-sample rarefaction curves from summary_stats_log.txt"
    )
    parser.add_argument("--log", default="summary_stats_log.txt")
    parser.add_argument("--outdir", default="plots/rarefaction")
    parser.add_argument("--data-dir", default=os.path.join("data"))
    args = parser.parse_args()

    threshold_df = parse_threshold_stats_log(args.log)
    if threshold_df.empty:
        raise SystemExit("No threshold rows parsed. Check --log path.")

    plot_rarefaction(threshold_df, args.outdir, args.data_dir)
    print(f"\nDone. {threshold_df['sample'].nunique()} samples / "
          f"{threshold_df['assembler'].nunique()} assemblers.")


if __name__ == "__main__":
    main()
