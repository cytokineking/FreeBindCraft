#!/usr/bin/env python3
"""Render the two README benchmark figures directly from tracked CSVs.

Run with the project environment that includes matplotlib (e.g.
`.venv-metaljax/bin/python scripts/plot_benchmark_figures.py` on macOS or
`python scripts/plot_benchmark_figures.py` inside the `BindCraft` Conda env).

Inputs (tracked under performance_data/figures/):
  - performance_data/figures/steady_state_medians.csv
  - performance_data/figures/optimization_medians.csv

Outputs (300 DPI PNGs):
  - performance_data/figures/timing-3mode-overview.png
  - performance_data/figures/optimization-speedup-overview.png
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "performance_data/figures"
STEADY_CSV = FIG_DIR / "steady_state_medians.csv"
OPT_CSV = FIG_DIR / "optimization_medians.csv"

INK = "#0f172a"
SLATE_DARK = "#334155"
MUTED = "#475569"
SUBTLE = "#64748b"
GRID = "#e2e8f0"
DIVIDER = "#cbd5e1"

TEAL = "#0f766e"
BLUE = "#2563eb"
VIOLET = "#7c3aed"
SKY = "#60a5fa"
SLATE_BAR = "#cbd5e1"
SLATE_EDGE = "#94a3b8"

SYSTEM_ORDER = ["rtx-pro-6000", "h100-pcie", "a100-pcie", "l40", "m5-max"]
ROW_Y = [0.0, 1.0, 2.0, 3.0, 4.30]
DIVIDER_Y = 3.65

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.0,
    "text.color": INK,
    "axes.labelcolor": MUTED,
    "xtick.color": MUTED,
    "ytick.color": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.spines.left": False,
    "axes.edgecolor": DIVIDER,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})


def fmt_mmss(seconds: float) -> str:
    total = int(round(seconds))
    return f"{total // 60}:{total % 60:02d}"


def fmt_rate(seconds: float, target: str) -> str:
    rate = 3600.0 / seconds
    if target == "ubiquitin":
        return f"{int(round(rate))}/hr"
    return f"{rate:.1f}/hr"


def fmt_signed_pct(val: float) -> str:
    rounded = int(round(val))
    if rounded < 0:
        return f"−{abs(rounded)}%"
    if rounded > 0:
        return f"+{rounded}%"
    return "0%"


def load_steady() -> dict[tuple[str, str, str], dict]:
    data: dict[tuple[str, str, str], dict] = {}
    with STEADY_CSV.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            key = (row["system_id"], row["target"], row["backend"])
            data[key] = row
    return data


def load_opt() -> dict[tuple[str, str, str], dict]:
    data: dict[tuple[str, str, str], dict] = {}
    with OPT_CSV.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            key = (row["system_id"], row["target"], row["backend"])
            data[key] = row
    return data


def plot_figure1_steady(steady: dict[tuple[str, str, str], dict]) -> Path:
    mode_order = ["tmol", "openmm", "pyrosetta"]
    mode_colors = {"tmol": TEAL, "openmm": BLUE, "pyrosetta": VIOLET}
    mode_labels = {
        "tmol": "tmol (GPU FastRelax)",
        "openmm": "OpenMM / FASPR",
        "pyrosetta": "PyRosetta",
    }
    offsets = [-0.25, 0.0, 0.25]
    bar_h = 0.22

    # Compute exact empty-cache attempt-1 premium dynamically from tracked CSV
    cold_deltas_min = [
        (float(r["cold_first_s"]) - float(r["steady_median_s"])) / 60.0
        for r in steady.values()
        if r["cold_first_s"]
    ]
    cold_min_m = min(cold_deltas_min)
    cold_max_m = max(cold_deltas_min)

    fig, axes = plt.subplots(1, 2, figsize=(15.6, 7.6))
    fig.patch.set_facecolor("white")

    panels = [
        ("ubiquitin", "Ubiquitin · 146 residues", "76-aa target + 70-aa binder", 3.15, [0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]),
        ("ca2", "Carbonic anhydrase II · 406 residues", "256-aa target + 150-aa binder", 19.8, [0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 17.5]),
    ]

    for col, (target, ptitle, psub, xmax, xticks) in enumerate(panels):
        ax = axes[col]
        ax.set_facecolor("white")

        ax.axhline(DIVIDER_Y, color=DIVIDER, linewidth=0.95, zorder=1)

        for y, sid in zip(ROW_Y, SYSTEM_ORDER):
            for off, mode in zip(offsets, mode_order):
                row = steady[(sid, target, mode)]
                med_s = float(row["steady_median_s"])
                min_s = float(row["steady_min_s"])
                max_s = float(row["steady_max_s"])
                med_m = med_s / 60.0
                min_m = min_s / 60.0
                max_m = max_s / 60.0
                yy = y + off

                ax.barh(yy, med_m, height=bar_h, color=mode_colors[mode], edgecolor="none", zorder=2)
                ax.errorbar(
                    med_m,
                    yy,
                    xerr=[[max(0.0, med_m - min_m)], [max(0.0, max_m - med_m)]],
                    color=INK,
                    capsize=2.0,
                    elinewidth=0.9,
                    capthick=0.85,
                    zorder=3,
                )
                label = f"{fmt_mmss(med_s)} ({fmt_rate(med_s, target)})"
                ax.text(
                    max_m + xmax * 0.015,
                    yy,
                    label,
                    va="center",
                    ha="left",
                    fontsize=8.9,
                    weight="bold" if mode == "tmol" else "normal",
                    color=INK if mode == "tmol" else SLATE_DARK,
                )

        ax.set_yticks(ROW_Y)
        if col == 0:
            ylabels = []
            for sid in SYSTEM_ORDER:
                sample = steady[(sid, target, "tmol")]
                suffix = "*" if sid == "m5-max" else ""
                ylabels.append(f"{sample['system_label']}{suffix}\n{sample['hardware_spec']}")
            ax.set_yticklabels(ylabels, fontsize=9.8, linespacing=1.28)
            for tick in ax.get_yticklabels():
                tick.set_color(INK)
        else:
            ax.set_yticklabels([])

        ax.invert_yaxis()
        ax.set_xlim(0.0, xmax)
        ax.set_xticks(xticks)
        ax.set_ylim(ROW_Y[-1] + 0.55, -0.55)
        ax.grid(axis="x", color=GRID, linewidth=0.85, zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0, pad=10)
        ax.set_xlabel("Trajectory wall time · minutes (lower is faster)", fontsize=10.2, labelpad=8)
        ax.text(0.0, 1.085, ptitle, transform=ax.transAxes, fontsize=13.5, weight="bold", color=INK)
        ax.text(0.0, 1.022, psub, transform=ax.transAxes, fontsize=9.8, color=MUTED)

    fig.text(
        0.032,
        0.945,
        "Workflow Time Across Hardware and Scoring Backends",
        fontsize=18.5,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.032,
        0.903,
        "Fixed-work trajectory wall time (140 design iters + MPNN + AF2 validation + 3× relax & score) · Labels: median m:ss (3600 / median s)",
        fontsize=10.6,
        color=MUTED,
    )
    fig.legend(
        handles=[Patch(color=mode_colors[m], label=mode_labels[m]) for m in mode_order],
        loc="lower left",
        bbox_to_anchor=(0.032, 0.082),
        ncol=3,
        frameon=False,
        fontsize=10.5,
    )
    fig.text(
        0.032,
        0.016,
        f"NVIDIA CUDA (f7caa8c8): steady-state median of trajectories 2–4 (n=3, --trajectory-cache off, XLA disk cache & tmol worker warm); empty-cache attempt 1 adds +{cold_min_m:.1f}–{cold_max_m:.1f} min.\n"
        "*Apple M5 Max (metaljax 0.11.9+fbc4): archived Dec 2026 median of n=3 independent fresh processes (includes startup). Whiskers: observed min–max. Full tables: performance_data/README.md.",
        fontsize=8.5,
        color=SUBTLE,
        linespacing=1.45,
    )
    fig.subplots_adjust(left=0.205, right=0.98, top=0.805, bottom=0.205, wspace=0.11)

    out_path = FIG_DIR / "timing-3mode-overview.png"
    fig.savefig(out_path, dpi=300, facecolor="white")
    plt.close(fig)
    return out_path


def plot_figure2_optimization(opt: dict[tuple[str, str, str], dict]) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(15.6, 7.25))
    fig.patch.set_facecolor("white")

    panels = [
        ("ubiquitin", "Ubiquitin · 146 residues", "76-aa target + 70-aa binder", 6.6, [0, 1, 2, 3, 4, 5, 6]),
        ("ca2", "Carbonic anhydrase II · 406 residues", "256-aa target + 150-aa binder", 52.0, [0, 10, 20, 30, 40, 50]),
    ]
    bar_h = 0.50

    row_specs = [
        ("rtx-pro-6000", "tmol", "RTX PRO 6000 Server\ntmol · Blackwell 96 GB"),
        ("h100-pcie", "tmol", "H100 PCIe\ntmol · Hopper 80 GB"),
        ("a100-pcie", "tmol", "A100 PCIe\ntmol · Ampere 80 GB"),
        ("l40", "tmol", "L40\ntmol · Ada 48 GB"),
        ("m5-max", "openmm", "MacBook Pro · M5 Max*\nOpenMM · fbc3 → fbc4"),
    ]

    for col, (target, ptitle, psub, xmax, xticks) in enumerate(panels):
        ax = axes[col]
        ax.set_facecolor("white")
        ax.axhline(DIVIDER_Y, color=DIVIDER, linewidth=0.95, zorder=1)

        for y, (sid, backend, _) in zip(ROW_Y, row_specs):
            row = opt[(sid, target, backend)]
            before_s = float(row["before_steady_s"])
            after_s = float(row["after_steady_s"])
            after_min_s = float(row["after_min_s"])
            after_max_s = float(row["after_max_s"])
            tot_sp = float(row["total_speedup"])
            mem_before = float(row["before_mem_gib"])
            mem_after = float(row["after_mem_gib"])
            mem_pct = float(row["mem_delta_pct"])

            before_m = before_s / 60.0
            after_m = after_s / 60.0
            after_min_m = after_min_s / 60.0
            after_max_m = after_max_s / 60.0

            # Segment 1: current time
            ax.barh(y, after_m, height=bar_h, color=TEAL, edgecolor="none", zorder=3)
            ax.errorbar(
                after_m,
                y,
                xerr=[[max(0.0, after_m - after_min_m)], [max(0.0, after_max_m - after_m)]],
                color=INK,
                capsize=2.2,
                elinewidth=1.0,
                capthick=0.9,
                zorder=4,
            )

            if sid != "m5-max":
                warm_s = float(row["warm_stock_steady_s"])
                warm_m = warm_s / 60.0
                fp_sp = float(row["fast_path_speedup"])
                cache_sp = float(row["cache_dedup_speedup"])

                # Segment 2: CUDA fast path (fast kernels + unchunking on CA2)
                ax.barh(
                    y,
                    max(0.0, warm_m - after_m),
                    left=after_m,
                    height=bar_h,
                    color=SKY,
                    edgecolor="none",
                    zorder=2,
                )
                # Segment 3: baseline -> warm stock (XLA disk cache + compile deduplication)
                ax.barh(
                    y,
                    max(0.0, before_m - warm_m),
                    left=warm_m,
                    height=bar_h,
                    color=SLATE_BAR,
                    edgecolor=SLATE_EDGE,
                    linewidth=0.7,
                    zorder=2,
                )

                line1 = f"{fmt_mmss(before_s)} → {fmt_mmss(after_s)} · {tot_sp:.2f}×"
                if target == "ubiquitin":
                    line2 = f"{fp_sp:.2f}× kernels · {cache_sp:.2f}× base→warm"
                else:
                    line2 = f"{fp_sp:.2f}× fast path · {fmt_signed_pct(mem_pct)} VRAM"
            else:
                # Apple M5 Max: archived fbc3 -> fbc4 release gain
                ax.barh(
                    y,
                    max(0.0, before_m - after_m),
                    left=after_m,
                    height=bar_h,
                    color=SKY,
                    edgecolor="none",
                    zorder=2,
                )
                line1 = f"{fmt_mmss(before_s)} → {fmt_mmss(after_s)} · {tot_sp:.2f}×"
                line2 = f"{fmt_signed_pct(mem_pct)} RAM ({mem_before:.1f} → {mem_after:.1f} GiB)"

            x_text = before_m + xmax * 0.018
            ax.text(
                x_text,
                y - 0.115,
                line1,
                va="center",
                ha="left",
                fontsize=9.4,
                weight="bold",
                color=INK,
            )
            ax.text(
                x_text,
                y + 0.145,
                line2,
                va="center",
                ha="left",
                fontsize=8.3,
                color=MUTED,
            )

        ax.set_yticks(ROW_Y)
        if col == 0:
            ax.set_yticklabels([r[2] for r in row_specs], fontsize=9.8, linespacing=1.28)
            for tick in ax.get_yticklabels():
                tick.set_color(INK)
        else:
            ax.set_yticklabels([])

        ax.invert_yaxis()
        ax.set_xlim(0.0, xmax)
        ax.set_xticks(xticks)
        ax.set_ylim(ROW_Y[-1] + 0.55, -0.55)
        ax.grid(axis="x", color=GRID, linewidth=0.85, zorder=0)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0, pad=10)
        ax.set_xlabel("Trajectory wall time · minutes (total bar = baseline, teal = current)", fontsize=10.0, labelpad=8)
        ax.text(0.0, 1.09, ptitle, transform=ax.transAxes, fontsize=13.5, weight="bold", color=INK)
        ax.text(0.0, 1.022, psub, transform=ax.transAxes, fontsize=9.8, color=MUTED)

    # Compute Apple PyRosetta comparison summary dynamically from tracked CSV
    pr_ubq = opt[("m5-max", "ubiquitin", "pyrosetta")]
    pr_ca2 = opt[("m5-max", "ca2", "pyrosetta")]
    pr_ubq_sp = float(pr_ubq["total_speedup"])
    pr_ca2_sp = float(pr_ca2["total_speedup"])
    pr_ubq_mem = fmt_signed_pct(float(pr_ubq["mem_delta_pct"]))
    pr_ca2_mem = fmt_signed_pct(float(pr_ca2["mem_delta_pct"]))

    fig.text(
        0.032,
        0.942,
        "Performance Gains: Baseline (9af62280 / fbc3) to Current (f7caa8c8 / fbc4)",
        fontsize=17.5,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.032,
        0.896,
        "Same-host paired time decomposition · Total speedup = baseline ÷ current (whiskers show current min–max)",
        fontsize=10.8,
        color=MUTED,
    )
    legend_handles = [
        Patch(facecolor=TEAL, edgecolor="none", label="Current (f7caa8c8 / fbc4)"),
        Patch(facecolor=SKY, edgecolor="none", label="Saved: CUDA fast path / Apple fbc3→fbc4 release"),
        Patch(facecolor=SLATE_BAR, edgecolor=SLATE_EDGE, linewidth=0.7, label="Saved: baseline → warm stock (XLA cache & dedup, CUDA)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower left",
        bbox_to_anchor=(0.032, 0.088),
        ncol=3,
        frameon=False,
        fontsize=9.3,
        columnspacing=1.4,
    )
    fig.text(
        0.032,
        0.016,
        "NVIDIA (9af62280 → f7caa8c8): same-host paired steady-state medians (trajectories 2–4, tmol); on CA2, fast path combines cuEquivariance Flash TriAttn, PG4 TriMul/OPM, and unchunking (controls: performance_data/README.md).\n"
        f"*Apple M5 Max (74462806/fbc3 → fbc4): archived n=3 fresh runs on the same Mac (OpenMM shown; PyRosetta: {pr_ubq_sp:.2f}× Ubq / {pr_ca2_sp:.2f}× CA2, {pr_ubq_mem} / {pr_ca2_mem} RAM). Memory: NVIDIA device VRAM; Apple process footprint.",
        fontsize=8.0,
        color=SUBTLE,
        linespacing=1.45,
    )
    fig.subplots_adjust(left=0.195, right=0.985, top=0.795, bottom=0.220, wspace=0.09)

    out_path = FIG_DIR / "optimization-speedup-overview.png"
    fig.savefig(out_path, dpi=300, facecolor="white")
    plt.close(fig)
    return out_path


def main() -> None:
    steady = load_steady()
    opt = load_opt()
    p1 = plot_figure1_steady(steady)
    p2 = plot_figure2_optimization(opt)
    print(f"Wrote {p1}")
    print(f"Wrote {p2}")


if __name__ == "__main__":
    main()
