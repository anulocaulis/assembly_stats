#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_threshold_curves.py

Area-under-curve style plots showing contig retention as the minimum-scaffold-
length threshold increases.  For each sample two figures are produced:

    <sample>_contig_count_pct.png   – contigs retained as % of unfiltered total
    <sample>_contig_length_pct.png  – contig length retained as % of unfiltered total
    <sample>_contig_count_abs.png   – absolute contig count
    <sample>_contig_length_abs.png  – absolute contig length (Mb)

Plus one cross-sample figure:

        assembly_type_total_length_vs_min_contig_length.png
                – total assembled length (Mb) vs minimum contig length,
                    faceted by assembly type (long/hybrid/short)

Usage
-----
    python plot_threshold_curves.py
    python plot_threshold_curves.py --log summary_stats_log.txt --outdir plots/threshold_curves
"""

import argparse
import os
import sys
from typing import Dict

import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_summary_stats import parse_threshold_stats_log, classify_assembly_type  # noqa: E402

ASSEMBLY_TYPE_ORDER = ["long_read", "short_read", "hybrid_read"]


def _assembler_sort_key(assembler: str):
    assembly_type = classify_assembly_type(assembler)
    type_rank = ASSEMBLY_TYPE_ORDER.index(assembly_type) if assembly_type in ASSEMBLY_TYPE_ORDER else len(ASSEMBLY_TYPE_ORDER)
    return (type_rank, str(assembler))


# -- Canonical x-axis tick labels ---------------------------------------------

_TICK_LABELS: Dict[float, str] = {
    0.0:    "All",
    0.05:   "50 bp",
    0.1:    "100 bp",
    0.25:   "250 bp",
    0.5:    "500 bp",
    1.0:    "1 Kbp",
    2.5:    "2.5 Kbp",
    5.0:    "5 Kbp",
    10.0:   "10 Kbp",
    25.0:   "25 Kbp",
    50.0:   "50 Kbp",
    100.0:  "100 Kbp",
    250.0:  "250 Kbp",
    500.0:  "500 Kbp",
    1000.0: "1 Mbp",
    2500.0: "2.5 Mbp",
    5000.0: "5 Mbp",
}


# -- Style ---------------------------------------------------------------------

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


# -- Helpers -------------------------------------------------------------------

def _log1p_pos(kbp):
    return np.log1p(kbp)


def _build_ticks(vals):
    positions = [float(_log1p_pos(v)) for v in sorted(vals)]
    labels = [_TICK_LABELS.get(v, f"{v:g} Kbp") for v in sorted(vals)]
    return positions, labels


def _fmt_count(v, _=None):
    if v >= 1_000_000:
        return f"{v / 1_000_000:.1f}M"
    if v >= 1_000:
        return f"{v / 1_000:.0f}K"
    return f"{v:.0f}"


# -- Data preparation ----------------------------------------------------------

def _prepare(df: pd.DataFrame) -> pd.DataFrame:
    """
    Deduplicate and compute contig percent-of-total columns.

    Added columns
    -------------
    contig_length_mb   : contig_length_bp / 1e6
    contig_length_pct  : contig_length_bp / "All"-row value * 100
    contig_count_pct   : num_contigs      / "All"-row value * 100
    x_pos              : pseudo-log x coordinate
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

    base = (
        df[df["threshold_label"] == "All"]
        .drop_duplicates(subset=["sample", "assembler"], keep="first")
        [["sample", "assembler", "contig_length_bp", "num_contigs"]]
        .rename(columns={
            "contig_length_bp": "_total_len_bp",
            "num_contigs":      "_total_count",
        })
    )

    out = df.merge(base, on=["sample", "assembler"], how="left")
    out["contig_length_mb"]  = out["contig_length_bp"] / 1_000_000.0
    out["contig_length_pct"] = out["contig_length_bp"] / out["_total_len_bp"] * 100.0
    out["contig_count_pct"]  = out["num_contigs"]      / out["_total_count"]  * 100.0
    out["x_pos"] = _log1p_pos(out["threshold_kbp"])
    out = out.drop(columns=["_total_len_bp", "_total_count"])
    out = out.sort_values(
        ["assembly_type", "assembler", "sample", "threshold_kbp"]
    ).reset_index(drop=True)
    return out


# -- Single-sample plotting ----------------------------------------------------

def _draw_sample(
    sample_df: pd.DataFrame,
    sample: str,
    assembler_order,
    assembler_color: dict,
    tick_positions,
    tick_labels,
    y_col: str,
    ylabel: str,
    ylim,
    yformatter,
    subtitle: str,
    annotation_col,
    annotation_fmt: str,
    outpath: str,
) -> None:
    fig, ax = plt.subplots(figsize=(9, 5.5))
    fig.suptitle(f"{sample} — {subtitle}", fontsize=14)

    for assembler in assembler_order:
        asm_df = (
            sample_df[sample_df["assembler"] == assembler]
            .sort_values("x_pos")
            .dropna(subset=[y_col])
        )
        if asm_df.empty:
            continue
        color = assembler_color[assembler]
        ax.fill_between(asm_df["x_pos"], asm_df[y_col], alpha=0.13, color=color)
        ax.plot(
            asm_df["x_pos"], asm_df[y_col],
            marker="o", markersize=4,
            linewidth=2, color=color, label=assembler,
        )
        # Annotate the "All" (leftmost) dot with the absolute total
        if annotation_col is not None:
            first = asm_df.sort_values("x_pos").iloc[0]
            raw_val = first[annotation_col]
            label_text = annotation_fmt.format(raw_val)
            ax.annotate(
                label_text,
                xy=(first["x_pos"], first[y_col]),
                xytext=(5, 4),
                textcoords="offset points",
                fontsize=7,
                color=color,
                va="bottom",
            )

    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_xlabel("Minimum Contig Length")
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.yaxis.set_major_formatter(yformatter)

    ax.legend(
        title="Assembler",
        bbox_to_anchor=(1.01, 1),
        loc="upper left",
        borderaxespad=0,
    )

    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {outpath}")


def _draw_assembly_type_total_length(
    df: pd.DataFrame,
    assembler_color: dict,
    tick_positions,
    tick_labels,
    outpath: str,
) -> None:
    assembly_types = ["long_read", "short_read", "hybrid_read"]
    pretty_names = {
        "long_read": "Long-read",
        "hybrid_read": "Hybrid-read",
        "short_read": "Short-read",
    }

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)
    fig.suptitle("Total Assembled Length vs Minimum Contig Length", fontsize=14)

    for ax, assembly_type in zip(axes, assembly_types):
        sdf = df[df["assembly_type"] == assembly_type]
        if sdf.empty:
            ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(pretty_names[assembly_type])
            ax.set_xticks(tick_positions)
            ax.set_xticklabels(tick_labels, rotation=45, ha="right")
            continue

        for (_, sample, assembler), asm_df in sdf.groupby(
            ["assembly_path", "sample", "assembler"], dropna=False
        ):
            asm_df = asm_df.sort_values("x_pos")
            color = assembler_color.get(assembler, "gray")
            ax.plot(
                asm_df["x_pos"],
                asm_df["contig_length_mb"],
                color=color,
                linewidth=1.2,
                alpha=0.5,
            )

        ax.set_title(pretty_names[assembly_type])
        ax.set_xticks(tick_positions)
        ax.set_xticklabels(tick_labels, rotation=45, ha="right")
        ax.set_xlabel("Minimum Contig Length")
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:,.0f} Mb"))

    axes[0].set_ylabel("Total Assembled Length (Mb)")

    legend_handles = [
        plt.Line2D([0], [0], color=assembler_color[a], lw=2, label=a)
        for a in sorted(df["assembler"].dropna().unique(), key=_assembler_sort_key)
    ]
    if legend_handles:
        fig.legend(
            handles=legend_handles,
            title="Assembler",
            loc="center left",
            bbox_to_anchor=(1.0, 0.5),
        )

    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {outpath}")


# -- Public entry point --------------------------------------------------------

def plot_threshold_curves(
    threshold_df: pd.DataFrame,
    outdir: str,
) -> None:
    """
    Write four PNG figures per sample into *outdir*:
        <sample>_contig_count_pct.png
        <sample>_contig_count_abs.png
        <sample>_contig_length_pct.png
        <sample>_contig_length_abs.png
    """
    os.makedirs(outdir, exist_ok=True)
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(data_dir, exist_ok=True)
    _apply_style()

    df = _prepare(threshold_df)
    df = df.dropna(subset=["sample", "assembler", "threshold_kbp"])

    df.to_csv(os.path.join(data_dir, "threshold_curves_data.csv"), index=False)
    print(f"Saved CSV: {os.path.join(data_dir, 'threshold_curves_data.csv')}")

    sample_order = sorted(
        df["sample"].unique(),
        key=lambda x: int(x[1:]) if x and x[1:].isdigit() else x,
    )
    assembler_order = sorted(df["assembler"].unique(), key=_assembler_sort_key)

    palette = sns.color_palette("muted", n_colors=len(assembler_order))
    assembler_color = dict(zip(assembler_order, palette))

    tick_positions, tick_labels = _build_ticks(
        df["threshold_kbp"].dropna().unique().tolist()
    )

    pct_fmt   = mticker.FuncFormatter(lambda v, _: f"{v:.0f}%")
    mb_fmt    = mticker.FuncFormatter(lambda v, _: f"{v:,.0f} Mb")
    count_fmt = mticker.FuncFormatter(_fmt_count)

    for sample in sample_order:
        sdf = df[df["sample"] == sample]

        # -- Contig count – percent ----------------------------------------
        _draw_sample(
            sample_df=sdf,
            sample=sample,
            assembler_order=assembler_order,
            assembler_color=assembler_color,
            tick_positions=tick_positions,
            tick_labels=tick_labels,
            y_col="contig_count_pct",
            ylabel="Contigs Retained (%)",
            ylim=(0, 105),
            yformatter=pct_fmt,
            subtitle="Contig Count Retained",
            annotation_col="num_contigs",
            annotation_fmt="{:,.0f} contigs",
            outpath=os.path.join(outdir, f"{sample}_contig_count_pct.png"),
        )

        # -- Contig count – absolute ---------------------------------------
        _draw_sample(
            sample_df=sdf,
            sample=sample,
            assembler_order=assembler_order,
            assembler_color=assembler_color,
            tick_positions=tick_positions,
            tick_labels=tick_labels,
            y_col="num_contigs",
            ylabel="Number of Contigs",
            ylim=None,
            yformatter=count_fmt,
            subtitle="Contig Count (Absolute)",
            annotation_col=None,
            annotation_fmt="",
            outpath=os.path.join(outdir, f"{sample}_contig_count_abs.png"),
        )

        # -- Contig length – percent ---------------------------------------
        _draw_sample(
            sample_df=sdf,
            sample=sample,
            assembler_order=assembler_order,
            assembler_color=assembler_color,
            tick_positions=tick_positions,
            tick_labels=tick_labels,
            y_col="contig_length_pct",
            ylabel="Contig Length Retained (%)",
            ylim=(0, 105),
            yformatter=pct_fmt,
            subtitle="Contig Length Retained",
            annotation_col="contig_length_mb",
            annotation_fmt="{:,.0f} Mb",
            outpath=os.path.join(outdir, f"{sample}_contig_length_pct.png"),
        )

        # -- Contig length – absolute --------------------------------------
        _draw_sample(
            sample_df=sdf,
            sample=sample,
            assembler_order=assembler_order,
            assembler_color=assembler_color,
            tick_positions=tick_positions,
            tick_labels=tick_labels,
            y_col="contig_length_mb",
            ylabel="Total Contig Length (Mb)",
            ylim=None,
            yformatter=mb_fmt,
            subtitle="Contig Length (Absolute)",
            annotation_col=None,
            annotation_fmt="",
            outpath=os.path.join(outdir, f"{sample}_contig_length_abs.png"),
        )

    _draw_assembly_type_total_length(
        df=df,
        assembler_color=assembler_color,
        tick_positions=tick_positions,
        tick_labels=tick_labels,
        outpath=os.path.join(outdir, "assembly_type_total_length_vs_min_contig_length.png"),
    )


# -- CLI -----------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Plot per-sample contig retention curves "
            "from summary_stats_log.txt"
        )
    )
    parser.add_argument(
        "--log",
        default="summary_stats_log.txt",
        help="Path to summary stats log (default: summary_stats_log.txt)",
    )
    parser.add_argument(
        "--outdir",
        default="plots/threshold_curves",
        help="Output directory for PNG files (default: plots/threshold_curves)",
    )
    args = parser.parse_args()

    threshold_df = parse_threshold_stats_log(args.log)
    if threshold_df.empty:
        raise SystemExit(
            "No threshold table rows were parsed from the log. "
            "Check --log path and file format."
        )

    plot_threshold_curves(threshold_df, args.outdir)
    print(
        f"\nDone. {len(threshold_df)} threshold rows across "
        f"{threshold_df['sample'].nunique()} samples / "
        f"{threshold_df['assembler'].nunique()} assemblers."
    )


if __name__ == "__main__":
    main()
