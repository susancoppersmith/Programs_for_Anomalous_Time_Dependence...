#!/usr/bin/env python3
"""Reproduce plots from the Colla et al. digitized data."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)

COLORS = {
    "3.1 kV/cm": "#0072B2",
    "2.9 kV/cm": "#E69F00",
    "2.7 kV/cm": "#009E73",
    "2.5 kV/cm": "#7D3C98",
}
MARKERS = {"3.1 kV/cm": "o", "2.9 kV/cm": "s", "2.7 kV/cm": "^", "2.5 kV/cm": "D"}


def read_curve(label):
    path = DATA / (label.replace(" kV/cm", " kV_cm") + ".csv")
    rows = []
    with path.open() as stream:
        for row in csv.reader(stream):
            if len(row) >= 2:
                rows.append((float(row[0]), float(row[1])))
    return np.array(sorted(rows)).T


def read_fig3():
    rows = []
    with (DATA / "colla_fig3_digitized.csv").open() as stream:
        for row in csv.DictReader(stream):
            rows.append((float(row["1000_over_T_K^-1"]), float(row["log_tau"])))
    return np.array(rows).T


def style(ax):
    ax.minorticks_off()
    ax.tick_params(which="both", direction="in", top=False, right=True)
    ax.grid(False)


def main_panel():
    fig = plt.figure(figsize=(7.0, 6.2))
    ax = fig.add_axes([0.12, 0.11, 0.82, 0.82])
    for label in COLORS:
        t, eps = read_curve(label)
        ax.plot(t, eps, color=COLORS[label], marker=MARKERS[label], ms=5,
                linestyle="-", linewidth=1.0, label=f"E = {label}")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 1e4)
    ax.set_ylim(0.6, 1.15)
    ax.set_xlabel("t (s)", fontsize=15, labelpad=4)
    ax.set_ylabel("ε′ (arb. units)", fontsize=15, labelpad=5)
    ax.tick_params(axis="both", labelsize=12, pad=8)
    ax.text(0.97, 0.96, "T = 175 K", transform=ax.transAxes,
            fontsize=15, ha="right", va="top")
    style(ax)
    ax.tick_params(axis="both", labelsize=12, pad=8)
    fig.savefig(OUT / "colla_fig4_main.png", dpi=600)
    fig.savefig(OUT / "colla_fig4_main.pdf")
    plt.close(fig)


def dependence_axes(fig, rect):
    """Add the temperature/field dependence plot as an inset axes."""
    ax = fig.add_axes(rect, facecolor="white", zorder=5)
    inv_t, log_tau_t = read_fig3()
    fit_t = np.polyfit(inv_t, log_tau_t, 1)
    ax.plot(inv_t, 10**log_tau_t, "o", color="#1E557D", ms=6.0,
            mec="#1E557D", zorder=3)
    grid_t = np.linspace(5.2, 6.3, 200)
    ax.plot(grid_t, 10 ** np.polyval(fit_t, grid_t), color="#1E557D", lw=1.1,
            zorder=2)
    # Small margins keep the first x and y tick labels from colliding.
    ax.set_xlim(4.95, 6.5)
    ax.set_ylim(9, 1e5)
    ax.set_yscale("log")
    ax.set_xticks([5, 5.5, 6, 6.5])
    ax.set_yticks([1e1, 1e2, 1e3, 1e4])
    ax.set_xlabel("1000/T (K⁻¹)", fontsize=12, labelpad=3)
    ax.set_ylabel("τ (s)", fontsize=12, labelpad=3)
    ax.tick_params(axis="both", labelsize=11, pad=4)

    inv_e = np.array([0.321, 0.331, 0.341, 0.371, 0.390])
    log_tau_e = np.array([2.45, 2.70, 2.77, 3.20, 3.70])
    fit_e = np.polyfit(inv_e, log_tau_e, 1)
    top = ax.twiny()
    top.set_zorder(6)
    top.patch.set_visible(False)
    top.plot(inv_e, 10**log_tau_e, "o", color="#B22E45", ms=7.5,
             mec="#B22E45", zorder=7)
    grid_e = np.linspace(0.316, 0.395, 200)
    top.plot(grid_e, 10 ** np.polyval(fit_e, grid_e), color="#B22E45", lw=1.1,
             zorder=6)
    top.set_xlim(0.30, 0.40)
    top.set_xticks([0.30, 0.35, 0.40])
    top.set_xlabel("1/E (cm/kV)", color="#B22E45", fontsize=12, labelpad=8)
    top.tick_params(axis="x", colors="#B22E45", labelsize=11, pad=3,
                    direction="in")

    # Arrows indicate which horizontal scale applies to each data set.
    ax.annotate("", xy=(5.65, 8e2), xytext=(5.65, 8.5e4),
                arrowprops=dict(arrowstyle="-|>", lw=1.5, color="#B22E45"),
                annotation_clip=False, zorder=8)
    ax.annotate("", xy=(5.68, 1.8e2), xytext=(5.68, 1.2e1),
                arrowprops=dict(arrowstyle="-|>", lw=1.5, color="#1E557D"),
                annotation_clip=False, zorder=8)

    ax.minorticks_off()
    top.minorticks_off()
    ax.tick_params(which="both", direction="in", top=False, right=True)
    top.tick_params(which="both", direction="in", top=True, right=True)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
    return ax


def single_column_figure():
    """Create a single-column Figure 4 with the dependence plot as an inset."""
    fig = plt.figure(figsize=(7.0, 6.2))
    ax = fig.add_axes([0.12, 0.11, 0.82, 0.82])
    for label in COLORS:
        t, eps = read_curve(label)
        ax.plot(t, eps, color=COLORS[label], marker=MARKERS[label], ms=4.5,
                linestyle="-", linewidth=1.0, label=f"E = {label}", zorder=2)
    ax.set_xscale("log")
    # The highest digitized point is about 1.121, so 1.15 keeps every point
    # and every line endpoint inside the plotting region.
    ax.set_xlim(0.9, 1e4)
    ax.set_ylim(0.6, 1.15)
    ax.set_xlabel("t (s)", fontsize=15, labelpad=4)
    ax.set_ylabel("ε′ (arb. units)", fontsize=15, labelpad=5)
    ax.tick_params(axis="x", labelsize=12, pad=8)
    ax.tick_params(axis="y", labelsize=12, pad=8)
    ax.text(0.97, 0.96, "T = 175 K", transform=ax.transAxes,
            fontsize=15, ha="right", va="top")
    style(ax)
    ax.tick_params(axis="x", labelsize=12, pad=8)
    ax.tick_params(axis="y", labelsize=12, pad=8)

    # Place the inset in the lower-left blank region so it does not obscure
    # any of the digitized main-panel data points.
    dependence_axes(fig, [0.22, 0.20, 0.32, 0.34])
    fig.savefig(OUT / "colla_fig4_single_column.png", dpi=600)
    fig.savefig(OUT / "colla_fig4_single_column.pdf")
    plt.close(fig)


def inset_panel():
    """Save the dependence plot alone, at standalone panel scale."""
    fig = plt.figure(figsize=(5.2, 4.7))
    dependence_axes(fig, [0.20, 0.20, 0.68, 0.60])
    fig.savefig(OUT / "colla_fig4_inset.png", dpi=600)
    fig.savefig(OUT / "colla_fig4_inset.pdf")
    plt.close(fig)


def dependence_panel():
    fig, ax = plt.subplots(figsize=(7, 6))
    inv_t, log_tau_t = read_fig3()
    fit_t = np.polyfit(inv_t, log_tau_t, 1)
    ax.plot(inv_t, 10**log_tau_t, "o", color="#1E557D", ms=6)
    grid_t = np.linspace(5.2, 6.3, 200)
    ax.plot(grid_t, 10 ** np.polyval(fit_t, grid_t), color="#1E557D", lw=1.2)
    ax.set_xlim(5, 6.5)
    ax.set_ylim(10, 1e5)
    ax.set_yscale("log")
    ax.set_xticks([5, 5.5, 6, 6.5])
    ax.set_yticks([1e1, 1e2, 1e3, 1e4])
    ax.set_xlabel("1000/T (K⁻¹)")
    ax.set_ylabel("τ (s)")

    inv_e = np.array([0.321, 0.331, 0.341, 0.371, 0.390])
    log_tau_e = np.array([2.45, 2.70, 2.77, 3.20, 3.70])
    fit_e = np.polyfit(inv_e, log_tau_e, 1)
    top = ax.twiny()
    top.plot(inv_e, 10**log_tau_e, "o", color="#B22E45", ms=8)
    grid_e = np.linspace(0.316, 0.395, 200)
    top.plot(grid_e, 10 ** np.polyval(fit_e, grid_e), color="#B22E45", lw=1.2)
    top.set_xlim(0.30, 0.40)
    top.set_xticks([0.30, 0.35, 0.40])
    top.set_xlabel("1/E (cm/kV)", color="#B22E45", labelpad=16)
    top.tick_params(axis="x", colors="#B22E45")
    # Arrows indicate the directions of increasing inverse field and inverse temperature.
    ax.annotate("", xy=(5.65, 8e2), xytext=(5.65, 1.0e5),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#B22E45"),
                annotation_clip=False)
    ax.annotate("", xy=(5.68, 1.8e2), xytext=(5.68, 1.1e1),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#1E557D"),
                annotation_clip=False)
    style(ax)
    top.minorticks_off()
    top.tick_params(which="both", direction="in", top=True, right=True)
    fig.tight_layout()
    fig.savefig(OUT / "colla_fig4_dependences.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main_panel()
    dependence_panel()
    single_column_figure()
    inset_panel()
