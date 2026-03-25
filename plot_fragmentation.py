#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_fragmentation.py

Box-and-whisker plots of assembly fragmentation metrics (N50, L50) grouped
by assembler, with all samples shown as individual points overlaid.

Figures produced
----------------
    plots/fragmentation/n50_by_assembler.png
    plots/fragmentation/l50_by_assembler.png
    plots/fragmentation/n50_l50_scatter.png

CSV saved
---------
    plots/fragmentation/data/fragmentation_data.csv

Usage
-----
    python plot_fragmentation.py
    python plot_fragmentation.py --log summary_stats_log.txt --outdir plots/fragmentation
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

def _sample_key(s: str) -> int:
    try:
        return int(s[1:])
    except (ValueError, IndexError):
        return 0


def _prepare(df: pd.DataFrame) -> pd.DataFrame:
    df = df.drop_duplicates(
        subset=["sample", "assembler", "n50_kbp", "l50"], keep="first"
    ).copy()
    df = df.dropna(subset=["assembler", "n50_kbp", "l50"])
    if "assembly_type" not in df.columns:
        df["assembly_type"] = df["assembler"].map(classify_assembly_type)
    df["assembly_type"] = df["assembly_type"].fillna("short_read")
    type_order = ["long_read", "short_read", "hybrid_read"]
    df["assembly_type"] = pd.Categorical(
        df["assembly_type"],
        categories=type_order,
        ordered=True,
    )
    df["assembler"] = pd.Categorical(
        df["assembler"],
        categories=sorted(df["assembler"].unique(), key=_assembler_sort_key),
        ordered=True,
    )
    df = df.sort_values(["assembly_type", "assembler", "sample"]).reset_index(drop=True)
    return df


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def _n50_boxplot(df: pd.DataFrame, assembler_order: list, outpath: str) -> None:
    fig, ax = plt.subplots(figsize=(10, 6))

    sns.boxplot(
        data=df,
        x="assembler",
        y="n50_kbp",
        order=assembler_order,
        width=0.5,
        linewidth=1.4,
        fliersize=0,
        ax=ax,
    )
    sns.stripplot(
        data=df,
        x="assembler",
        y="n50_kbp",
        order=assembler_order,
        size=6,
        alpha=0.7,
        jitter=True,
        ax=ax,
    )

    ax.set_title("Assembly Fragmentation: N50 by Assembler")
    ax.set_xlabel("Assembler")
    ax.set_ylabel("N50 (Kbp)")
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.tick_params(axis="x", rotation=30)

    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {outpath}")


def _l50_boxplot(df: pd.DataFrame, assembler_order: list, outpath: str) -> None:
    fig, ax = plt.subplots(figsize=(10, 6))

    sns.boxplot(
        data=df,
        x="assembler",
        y="l50",
        order=assembler_order,
        width=0.5,
        linewidth=1.4,
        fliersize=0,
        ax=ax,
    )
    sns.stripplot(
        data=df,
        x="assembler",
        y="l50",
        order=assembler_order,
        size=6,
        alpha=0.7,
        jitter=True,
        ax=ax,
    )

    ax.set_title("Assembly Fragmentation: L50 by Assembler")
    ax.set_xlabel("Assembler")
    ax.set_ylabel("L50 (lower = less fragmented)")
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.tick_params(axis="x", rotation=30)

    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {outpath}")


def _n50_l50_scatter(df: pd.DataFrame, outpath: str) -> None:
    """N50 vs L50 coloured by assembler — the 'golden corner' is top-left."""
    fig, ax = plt.subplots(figsize=(9, 6))

    assembler_order = sorted(df["assembler"].unique(), key=_assembler_sort_key)
    palette = dict(zip(assembler_order, sns.color_palette("muted", len(assembler_order))))

    for assembler in assembler_order:
        sub = df[df["assembler"] == assembler]
        ax.scatter(
            sub["l50"],
            sub["n50_kbp"],
            label=assembler,
            color=palette[assembler],
            s=70,
            alpha=0.8,
            edgecolors="white",
            linewidths=0.4,
        )
        # Label each point with sample name
        for _, row in sub.iterrows():
            ax.annotate(
                row["sample"],
                xy=(row["l50"], row["n50_kbp"]),
                xytext=(4, 3),
                textcoords="offset points",
                fontsize=6.5,
                color=palette[assembler],
                alpha=0.85,
            )

    ax.set_title("N50 vs L50 (top-left = least fragmented)")
    ax.set_xlabel("L50  (number of contigs needed to reach 50% of assembly)")
    ax.set_ylabel("N50 (Kbp)")
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.legend(title="Assembler", bbox_to_anchor=(1.01, 1), loc="upper left")

    # Annotate the golden corner
    ax.annotate(
        "Golden corner\n(high N50, low L50)",
        xy=(0.02, 0.96),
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

def plot_fragmentation(df: pd.DataFrame, outdir: str, data_dir: str) -> None:
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(data_dir, exist_ok=True)
    _apply_style()

    df = _prepare(df)
    assembler_order = sorted(df["assembler"].unique(), key=_assembler_sort_key)

    df.to_csv(os.path.join(data_dir, "fragmentation_data.csv"), index=False)
    print(f"Saved CSV: {os.path.join(data_dir, 'fragmentation_data.csv')}")

    _n50_boxplot(df, assembler_order, os.path.join(outdir, "n50_by_assembler.png"))
    _l50_boxplot(df, assembler_order, os.path.join(outdir, "l50_by_assembler.png"))
    _n50_l50_scatter(df, os.path.join(outdir, "n50_l50_scatter.png"))


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot N50/L50 fragmentation boxplots from summary_stats_log.txt"
    )
    parser.add_argument("--log", default="summary_stats_log.txt")
    parser.add_argument("--outdir", default="plots/fragmentation")
    parser.add_argument("--data-dir", default=os.path.join("data"))
    args = parser.parse_args()

    df = parse_summary_stats_log(args.log)
    if df.empty:
        raise SystemExit("No assembly blocks parsed. Check --log path.")

    plot_fragmentation(df, args.outdir, args.data_dir)
    print(f"\nDone. {len(df)} assemblies across "
          f"{df['sample'].nunique()} samples / "
          f"{df['assembler'].nunique()} assemblers.")


if __name__ == "__main__":
    main()
