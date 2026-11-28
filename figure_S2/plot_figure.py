"""Self-contained acquisition-exposure analysis for manuscript Figure S2.

Reconciles the author JSON metadata, preserves integer events, and never
smooths across wall-clock gaps exceeding 600 seconds. See README.md.
"""
import argparse
import hashlib
import json
import gzip
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WINDOW = 20
GAP_SECONDS = 600.0
BLUE = "#1f77b4"
CONFIGS = {
    2: dict(figure="S1", parts=(1, 2, 3), base=22.0,
            windows=((23.0, 25.0), (28.0, 31.5)), cumulative_max=2500,
            cumulative_ticks=[0, 500, 1000, 1500, 2000, 2500],
            inset_ymax=96.76460927565421),
    3: dict(figure="S2", parts=(1, 2), base=20.0,
            windows=((21.0, 23.0), (26.0, 29.5)), cumulative_max=1800,
            cumulative_ticks=[0, 500, 1000, 1500],
            inset_ymax=90.69992272649282),
}


def read_source(directory, name):
    """Read a lossless gzip source and verify its uncompressed SHA-256."""
    logical_path = directory / name
    path = logical_path.with_suffix(".json.gz")
    if path.is_file():
        with gzip.open(path, "rb") as stream:
            payload = stream.read()
    else:
        payload = logical_path.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    manifest_path = directory / "manifest.json"
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        entry = next(row for row in manifest["files"] if row["uncompressed_name"] == name)
        if digest != entry["sha256"] or len(payload) != entry["bytes"]:
            raise ValueError(f"Source checksum/size mismatch: {name}")
    return logical_path, json.loads(payload), digest


def load_blocks(data_root, run):
    ts, ns, es, metadata = [], [], [], []
    for part in CONFIGS[run]["parts"]:
        path, doc, sha = read_source(data_root, f"run{run}_part{part}.json")
        t = np.asarray(doc["Creation times (old QI data)"], dtype=float)
        cumulative = np.asarray(doc["Processed data"]["Kept event cumulative sum"], dtype=float)
        shots = int(doc["Nr of circuit shots"])
        cycles = int(doc["Nr of midcircuit measurements (per circuit)"])
        cycle_seconds = float(doc["Measurement cycle time [s]"])
        measurements = int(doc["Total nr of measurements"])
        attempts = int(doc["Total nr of experiments"])
        total_seconds = float(doc["Total data acquisition time [s]"])
        if shots != 400 or cumulative.size != t.size * shots:
            raise ValueError(f"Unexpected block structure: {path.name}")
        if not np.all(np.isfinite(cumulative)) or np.any(np.diff(cumulative) < 0):
            raise ValueError(f"Invalid cumulative counts: {path.name}")
        if not np.all(cumulative == np.floor(cumulative)):
            raise ValueError(f"Noninteger cumulative counts: {path.name}")
        # Endpoint differences, including the first block, retain integer events.
        endpoints = cumulative.reshape(-1, shots)[:, -1].astype(np.int64)
        counts = np.diff(np.r_[0, endpoints])
        if counts.sum() != int(doc["Total nr of kept events"]):
            raise ValueError(f"Event total mismatch: {path.name}")
        if measurements != len(t) * shots * cycles or attempts < len(t):
            raise ValueError(f"Incomplete or unequal measurement blocks: {path.name}")
        live_seconds = shots * cycles * cycle_seconds
        overhead = (total_seconds - measurements * cycle_seconds) / attempts
        exposure = live_seconds + overhead
        if not np.isclose(overhead, .048, rtol=0, atol=1e-9):
            raise ValueError(f"Unexpected overhead; timing needs review: {path.name}")
        if not np.isclose(exposure, 8.448, rtol=0, atol=1e-9):
            raise ValueError(f"Unexpected block exposure: {path.name}")
        excluded_overhead = (attempts - len(t)) * overhead
        if not np.isclose(len(t) * exposure + excluded_overhead, total_seconds,
                          rtol=0, atol=1e-7):
            raise ValueError(f"Acquisition-duration reconciliation failed: {path.name}")
        ts.append(t)
        ns.append(counts)
        es.append(np.full(t.size, exposure))
        metadata.append(dict(file=path.name, sha256=sha, retained_blocks=len(t),
                             attempted_blocks=attempts, events=int(counts.sum()),
                             live_seconds_per_block=live_seconds,
                             overhead_seconds_per_block=overhead,
                             exposure_seconds_per_block=exposure,
                             overhead_of_unretained_attempts_excluded_seconds=excluded_overhead))
    t, n, e = np.concatenate(ts), np.concatenate(ns), np.concatenate(es)
    if not np.all(np.isfinite(t)) or np.any(np.diff(t) <= 0):
        raise ValueError("Timestamps are not finite and strictly increasing")
    return t, n, e, metadata


def inset_stats(x, n, e, low, high):
    mask = (x >= low) & (x <= high)
    count = int(n[mask].sum())
    hours = float(e[mask].sum() / 3600)
    if hours <= 0:
        raise ValueError("No exposure in the requested inset interval")
    sigma = float(np.sqrt(count) / hours)
    return dict(start_day=low, end_day=high, retained_blocks=int(mask.sum()),
                events=count, acquisition_hours=hours, rate_per_hour=count/hours,
                standard_error_per_hour=sigma,
                rate_minus_sigma=count/hours-sigma, rate_plus_sigma=count/hours+sigma,
                block_count_variance_to_mean=float(n[mask].var(ddof=1)/n[mask].mean()))


def analyze(data_root, run):
    cfg = CONFIGS[run]
    t, n, e, metadata = load_blocks(data_root, run)
    x = cfg["base"] + (t - t[0]) / 86400
    cuts = np.flatnonzero(np.diff(t) > GAP_SECONDS) + 1
    segments = np.split(np.arange(len(t)), cuts)
    pieces = []
    for idx in segments:
        if len(idx) < WINDOW:
            continue
        kernel = np.ones(WINDOW)
        exposure = np.convolve(e[idx], kernel, "valid")
        events = np.convolve(n[idx], kernel, "valid")
        px = np.convolve(x[idx] * e[idx], kernel, "valid") / exposure
        pr = events / exposure * 3600
        # Equal-duration blocks make pooling equivalent to a moving mean.
        assert np.allclose(pr, np.convolve(n[idx]/e[idx]*3600, kernel/WINDOW, "valid"))
        assert np.all(np.diff(t[idx]) <= GAP_SECONDS)
        pieces.append((px, pr))
    stats = [inset_stats(x, n, e, lo, hi) for lo, hi in cfg["windows"]]
    summary = dict(run=run, figure=cfg["figure"], base_day=cfg["base"],
                   final_elapsed_day=float(x[-1]), window_blocks=WINDOW,
                   gap_threshold_seconds=GAP_SECONDS, gap_count=int(len(cuts)),
                   total_retained_blocks=len(t), total_events=int(n.sum()),
                   total_acquisition_hours=float(e.sum()/3600),
                   max_smoothed_rate_per_hour=max(float(pr.max()) for _, pr in pieces),
                   smoothing_windows=sum(len(px) for px, _ in pieces),
                   blocks_in_segments_too_short_for_smoothing=sum(len(i) for i in segments if len(i)<WINDOW),
                   error_bar_standard_deviations=1.0,
                   uncertainty_method="Symmetric sqrt(N)/T estimated one-standard-deviation Poisson counting errors; N is the unsmoothed total count and T is acquisition exposure in hours. Assumes independent Poisson events and known exposures. Not exact confidence intervals; no systematic or correlation adjustment.",
                   input_files=metadata, averaging_windows=stats)
    return dict(x=x, counts=n, exposures=e, segments=segments, pieces=pieces,
                stats=stats, summary=summary, cfg=cfg)


def setup_style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.labelsize": 10.5, "xtick.labelsize": 10,
                         "ytick.labelsize": 10, "legend.fontsize": 9,
                         "pdf.fonttype": 42, "ps.fonttype": 42})


def panel_axes(fig, panel=None):
    # Fixed canvas and axes bounds give identical alignment in LaTeX.
    rect = [.205, .20, .755, .61]
    if panel is not None:
        rect[0] = panel * .5 + rect[0] * .5
        rect[2] *= .5
    return fig.add_axes(rect)


def common_axes(ax):
    ax.set_xlabel("Elapsed time at base temperature (days)", labelpad=5)
    ax.tick_params(direction="in", top=True, right=True)
    ax.grid(alpha=.20)


def draw_cumulative(fig, ax, data):
    x, cfg = data["x"], data["cfg"]
    cumulative = np.cumsum(data["counts"])
    for idx in data["segments"]:
        ax.plot(x[idx], cumulative[idx], color=BLUE, lw=1.05)
    right = max(cfg["base"] + 10, np.ceil(x[-1]*10)/10)
    ax.set_xlim(cfg["base"], right)
    ax.set_ylim(0, cfg["cumulative_max"])
    ax.set_xticks(np.arange(cfg["base"], cfg["base"]+10.01, 2))
    ax.set_yticks(cfg["cumulative_ticks"])
    ax.set_ylabel("Cumulative sum")
    common_axes(ax)
    ax.text(.055, .91, "(a)", transform=ax.transAxes, va="top", fontsize=12)
    hours = np.cumsum(data["exposures"])/3600
    ticks = np.arange(0, np.floor(hours[-1])+1, 2.)
    indices = np.searchsorted(hours, ticks)
    top = ax.twiny()
    top.set_xlim(ax.get_xlim())
    top.set_xticks(x[indices], [f"{v:g}" for v in ticks])
    top.set_xlabel("Acquisition time (hours)", labelpad=5)
    top.tick_params(direction="in", labelsize=10)


def draw_rate(fig, ax, data):
    cfg = data["cfg"]
    for j, (px, pr) in enumerate(data["pieces"]):
        ax.plot(px, pr, color=BLUE, lw=1.05, label="20-block pooled rate" if j==0 else None)
    for lo, hi in cfg["windows"]:
        ax.axvspan(lo, hi, color="gold", alpha=.14, zorder=0)
    ax.set_xlim(cfg["base"], cfg["base"]+12)
    ax.set_xticks(np.arange(cfg["base"], cfg["base"]+12.01, 2))
    peak = data["summary"]["max_smoothed_rate_per_hour"]
    ymax = np.ceil(peak*1.25/500)*500
    ax.set_ylim(0, ymax)
    tick_step = 500 if ymax <= 2500 else (1000 if ymax <= 5000 else 2000)
    ax.set_yticks(np.arange(0, ymax+.1, tick_step))
    ax.set_ylabel("Rate (events/acquisition hour)")
    common_axes(ax)
    ax.text(.055, .91, "(b)", transform=ax.transAxes, va="top", fontsize=12)
    ax.legend(loc="upper right", frameon=False, borderaxespad=.45,
              handlelength=1.8, handletextpad=.6)
    inset = ax.inset_axes([.62, .34, .34, .38])
    stats = data["stats"]
    means = np.array([s["rate_per_hour"] for s in stats])
    errors = np.array([s["standard_error_per_hour"] for s in stats])
    inset.errorbar([0, 1], means, yerr=errors, fmt="o", color=BLUE,
                   ms=3.5, lw=1, capsize=2.5)
    inset.set_xlim(-.4, 1.4)
    # Preserve the previous inset scale while changing only its error bars.
    inset.set_ylim(0, cfg["inset_ymax"])
    inset.set_xticks([0, 1], [f"{lo:g}-{hi:g} d" for lo, hi in cfg["windows"]])
    inset.set_yticks([0, 40, 80])
    inset.set_ylabel("Events/acq. hour", fontsize=8, labelpad=3)
    inset.set_title("Average rates", fontsize=9, pad=5)
    inset.tick_params(direction="in", labelsize=8)
    inset.grid(alpha=.20)


def save_figure(fig, base, pdf=True):
    # No tight cropping: preserve matching canvas sizes and axes placement.
    fig.savefig(base.with_suffix(".png"), dpi=600)
    if pdf:
        fig.savefig(base.with_suffix(".pdf"))
    plt.close(fig)


def render(data, output):
    setup_style()
    output.mkdir(parents=True, exist_ok=True)
    name = f"figure_{data['cfg']['figure']}"
    for label, draw in (("cumulative", draw_cumulative), ("rate", draw_rate)):
        fig = plt.figure(figsize=(4.3, 3.25))
        draw(fig, panel_axes(fig), data)
        save_figure(fig, output / f"{name}_{label}_revised_exposure")
    fig = plt.figure(figsize=(8.6, 3.25))
    draw_cumulative(fig, panel_axes(fig, 0), data)
    draw_rate(fig, panel_axes(fig, 1), data)
    save_figure(fig, output / f"{name}_revised_exposure", pdf=True)
    (output / f"{name}_revised_exposure_summary.json").write_text(
        json.dumps(data["summary"], indent=2)+"\n")


def main(run):
    parser = argparse.ArgumentParser(description=f"Replot Figure {CONFIGS[run]['figure']} using acquisition exposure")
    here = Path(__file__).resolve().parent
    parser.add_argument("--data-dir", type=Path, default=here / "data",
                        help="Directory containing the bundled run3_part*.json.gz files")
    parser.add_argument("--output-dir", type=Path, default=here / "output")
    args = parser.parse_args()
    data = analyze(args.data_dir, run)
    render(data, args.output_dir)
    print(json.dumps(data["summary"], indent=2))


if __name__ == "__main__":
    main(3)
