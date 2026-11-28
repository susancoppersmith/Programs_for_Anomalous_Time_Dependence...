"""Plot Figure 1 / run 1 using counts divided by acquisition exposure.

Example (Python 3.11+, numpy, matplotlib):
    python figure_1/plot_figure.py

Input files: the three losslessly compressed run1_part*.json.gz files in
the data directory beside this script. Inputs are never modified.
"""
from pathlib import Path
import argparse
import hashlib
import json
import gzip

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

BASE_DAY = 23.0
WINDOW_BLOCKS = 10
GAP_SECONDS = 600.0
AVERAGING_WINDOWS = ((24.0, 26.0), (31.0, 36.0))
# Preserve the previous inset scale while changing only its error bars.
INSET_YMAX = 83.5820205001856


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


def load_data(directory):
    times, counts, exposures, metadata = [], [], [], []
    for part in (1, 2, 3):
        path, doc, sha = read_source(directory, f"run1_part{part}.json")
        timestamps = np.asarray(doc["Creation times (old QI data)"], dtype=float)
        cumulative = np.asarray(doc["Processed data"]["Kept event cumulative sum"], dtype=float)
        shots = int(doc["Nr of circuit shots"])
        cycles = int(doc["Nr of midcircuit measurements (per circuit)"])
        cycle_seconds = float(doc["Measurement cycle time [s]"])
        if cumulative.size != timestamps.size * shots:
            raise ValueError(f"Count/timestamp mismatch: {path.name}")
        if not np.all(np.isfinite(cumulative)) or not np.all(np.diff(cumulative) >= 0):
            raise ValueError(f"Invalid cumulative counts: {path.name}")
        if not np.all(cumulative == np.floor(cumulative)):
            raise ValueError(f"Expected integer cumulative counts: {path.name}")
        # Each file starts a new cumulative count. Preserve all events, including
        # those in the first block, and avoid fractional offsets between files.
        end_counts = cumulative.reshape(-1, shots)[:, -1].astype(np.int64)
        block_counts = np.diff(np.r_[0, end_counts])
        if block_counts.sum() != int(doc["Total nr of kept events"]):
            raise ValueError(f"Event total mismatch: {path.name}")

        recorded_measurements = int(doc["Total nr of measurements"])
        attempted_blocks = int(doc["Total nr of experiments"])
        if recorded_measurements != len(timestamps) * shots * cycles:
            raise ValueError(f"Unequal/incomplete measurement blocks: {path.name}")
        # Reconcile the author metadata rather than using wall-clock spacing.
        # The residual overhead is 0.048 s per attempted block in these files.
        live_seconds = shots * cycles * cycle_seconds
        residual_seconds = float(doc["Total data acquisition time [s]"]) - recorded_measurements * cycle_seconds
        overhead_per_attempt = residual_seconds / attempted_blocks
        if not np.isclose(overhead_per_attempt, 0.048, atol=1e-9):
            raise ValueError(f"Unexpected overhead; review timing: {path.name}")
        block_exposure = live_seconds + overhead_per_attempt
        if not np.isclose(block_exposure, 8.448, atol=1e-9):
            raise ValueError(f"Unexpected block exposure: {path.name}")
        if attempted_blocks < len(timestamps):
            raise ValueError(f"Invalid experiment metadata: {path.name}")
        # Some attempts have no retained measurement block. Their reset-only
        # overhead is not paired with any counts and is not added to exposure.
        omitted_overhead = (attempted_blocks - len(timestamps)) * overhead_per_attempt
        assert np.isclose(len(timestamps) * block_exposure + omitted_overhead,
                          float(doc["Total data acquisition time [s]"]))
        times.extend(timestamps)
        counts.extend(block_counts)
        exposures.extend(np.full(len(timestamps), block_exposure))
        metadata.append({
            "file": path.name, "sha256": sha,
            "retained_blocks": len(timestamps), "attempted_blocks": attempted_blocks,
            "events": int(block_counts.sum()), "live_seconds_per_block": live_seconds,
            "overhead_seconds_per_block": overhead_per_attempt,
            "exposure_seconds_per_retained_block": block_exposure,
            "overhead_seconds_of_unretained_attempts_excluded": omitted_overhead,
        })
    t = np.asarray(times)
    if not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0):
        raise ValueError("Timestamps must be finite and strictly increasing")
    return t, np.asarray(counts, dtype=np.int64), np.asarray(exposures), metadata


def segments(timestamps):
    cuts = np.flatnonzero(np.diff(timestamps) > GAP_SECONDS) + 1
    return np.split(np.arange(len(timestamps)), cuts)


def pooled_rates(x, n, seconds, blocks):
    pieces = []
    for indices in blocks:
        if len(indices) < WINDOW_BLOCKS:
            continue  # No incomplete smoothing windows; inset still uses these blocks.
        kernel = np.ones(WINDOW_BLOCKS)
        exposure = np.convolve(seconds[indices], kernel, mode="valid")
        events = np.convolve(n[indices], kernel, mode="valid")
        center = np.convolve(x[indices] * seconds[indices], kernel, mode="valid") / exposure
        rate = events / exposure * 3600.0
        assert len(rate) == len(indices) - WINDOW_BLOCKS + 1
        pieces.append((center, rate))
    return pieces


def interval_stats(x, n, seconds, low, high):
    mask = (x >= low) & (x <= high)
    events = int(n[mask].sum())
    hours = float(seconds[mask].sum() / 3600.0)
    if hours <= 0:
        raise ValueError("No exposure in the requested inset interval")
    sigma = float(np.sqrt(events) / hours)
    return {"start_day": low, "end_day": high, "blocks": int(mask.sum()),
            "events": events, "acquisition_hours": hours, "rate_per_hour": events / hours,
            "standard_error_per_hour": sigma,
            "rate_minus_sigma": events / hours - sigma,
            "rate_plus_sigma": events / hours + sigma,
            "block_count_variance_to_mean": float(n[mask].var(ddof=1) / n[mask].mean())}


def plot_figure(x, cumulative, seconds, blocks, pieces, statistics, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
                         "legend.fontsize": 8, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, (upper, lower) = plt.subplots(2, 1, figsize=(3.8, 4.6), sharex=True,
                                      gridspec_kw={"height_ratios": [0.52, 1.05]})
    color = "#1f77b4"
    for indices in blocks:
        upper.plot(x[indices], cumulative[indices], color=color, lw=1.0)
    upper.set_ylabel("Cumulative sum")
    upper.set_ylim(0, 1130)
    upper.set_yticks([0, 500, 1000])
    upper.tick_params(bottom=False, labelbottom=False, direction="in", right=True)
    upper.text(.055, .89, "(a)", transform=upper.transAxes, va="top", fontsize=11)

    # Upper-axis hours come from the SAME retained-block exposures as the rates.
    # Locate each whole-hour threshold at the first recorded block reaching it;
    # do not interpolate a tick through an unobserved wall-clock gap.
    acquired_hours = np.cumsum(seconds) / 3600.0
    hour_ticks = np.arange(0, np.floor(acquired_hours[-1]) + 1, 2.0)
    tick_indices = np.searchsorted(acquired_hours, hour_ticks, side="left")
    top = upper.twiny()
    upper.set_xlim(BASE_DAY, x[-1])
    top.set_xlim(upper.get_xlim())
    top.set_xticks(x[tick_indices], [f"{h:g}" for h in hour_ticks])
    top.set_xlabel("Acquisition time (hours)", fontsize=10, labelpad=4)
    top.tick_params(direction="in", labelsize=8.5)

    for i, (px, pr) in enumerate(pieces):
        lower.plot(px, pr, color=color, lw=1.0,
                   label="10-block pooled rate" if i == 0 else None)
    for lo, hi in AVERAGING_WINDOWS:
        lower.axvspan(lo, hi, color="gold", alpha=.14, zorder=0)
    lower.set_xlabel("Elapsed time at base temperature (days)")
    lower.set_ylabel("Rate (events/acquisition hour)", fontsize=9.5)
    peak = max(float(pr.max()) for _, pr in pieces)
    lower.set_ylim(0, np.ceil(peak * 1.14 / 500) * 500)
    lower.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    lower.set_xticks([25, 30, 35])
    lower.tick_params(direction="in", right=True)
    lower.text(.055, .965, "(b)", transform=lower.transAxes, va="top", fontsize=11)
    lower.legend(loc="upper right", frameon=False, borderaxespad=.6)

    inset = lower.inset_axes([.53, .23, .40, .38])
    means = np.array([s["rate_per_hour"] for s in statistics])
    errors = np.array([s["standard_error_per_hour"] for s in statistics])
    inset.errorbar([0, 1], means, yerr=errors, fmt="o", color=color, ms=3.5, lw=1.0, capsize=2.5)
    inset.set_xticks([0, 1], ["24-26 d", "31-36 d"])
    inset.set_xlim(-.4, 1.4)
    inset.set_ylim(0, INSET_YMAX)
    inset.set_yticks([0, 20, 40, 60, 80])
    inset.set_ylabel("Events/acq. hour", fontsize=7.5, labelpad=3)
    inset.set_title("Average rates", fontsize=8.5)
    inset.tick_params(direction="in", labelsize=7.5)
    inset.grid(alpha=.20)
    for ax in (upper, lower):
        ax.grid(alpha=.20)
    fig.subplots_adjust(left=.205, right=.97, bottom=.12, top=.89, hspace=.12)
    output.mkdir(parents=True, exist_ok=True)
    base = output / "run1_figure1_revised_exposure"
    fig.savefig(base.with_suffix(".png"), dpi=600)
    fig.savefig(base.with_suffix(".pdf"))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument("--data-dir", type=Path, default=here / "data")
    parser.add_argument("--output-dir", type=Path, default=here / "output")
    args = parser.parse_args()
    t, n, exposure, metadata = load_data(args.data_dir)
    x = BASE_DAY + (t - t[0]) / 86400.0
    blocks = segments(t)
    cumulative = np.cumsum(n)
    pieces = pooled_rates(x, n, exposure, blocks)
    stats = [interval_stats(x, n, exposure, lo, hi) for lo, hi in AVERAGING_WINDOWS]
    plot_figure(x, cumulative, exposure, blocks, pieces, stats, args.output_dir)
    summary = {"run": 1, "figure": "1", "base_day": BASE_DAY,
               "window_blocks": WINDOW_BLOCKS, "gap_threshold_seconds": GAP_SECONDS,
               "gap_count": len(blocks) - 1, "total_blocks": len(n), "total_events": int(n.sum()),
               "total_acquisition_hours": float(exposure.sum()/3600),
               "smoothing_windows": sum(len(px) for px, _ in pieces),
               "blocks_in_segments_too_short_for_smoothing": sum(len(b) for b in blocks if len(b)<WINDOW_BLOCKS),
               "max_smoothed_rate_per_hour": max(float(pr.max()) for _, pr in pieces),
               "error_bar_standard_deviations": 1.0,
               "uncertainty_method": "Symmetric sqrt(N)/T estimated one-standard-deviation Poisson counting errors; N is the unsmoothed total count and T is acquisition exposure in hours. Assumes independent Poisson events and known exposures. Not exact confidence intervals; no systematic or correlation adjustment.",
               "segments": metadata, "averaging_windows": stats}
    (args.output_dir / "run1_revised_exposure_summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
