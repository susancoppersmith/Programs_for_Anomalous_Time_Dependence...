"""Verify bundled data and reference numerical results; no network required."""
from pathlib import Path
import gzip
import hashlib
import json
import math


EXPECTED = {
    "figure_1": ("run1_revised_exposure_summary.json", 1075, 6051, 10, 22,
                 [(24, 26, 147, 2.20352), (31, 36, 19, 4.214613333333335)]),
    "figure_S1": ("figure_S1_revised_exposure_summary.json", 2290, 5633, 20, 8,
                  [(23, 25, 221, 2.888746666666667), (28, 31.5, 61, 4.6628266666666685)]),
    "figure_S2": ("figure_S2_revised_exposure_summary.json", 1713, 5938, 20, 12,
                  [(21, 23, 244, 3.390933333333334), (26, 29.5, 24, 3.381546666666668)]),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    root = Path(__file__).resolve().parent
    for folder, (summary_name, count, blocks, window, gaps, intervals) in EXPECTED.items():
        directory = root / folder
        manifest = json.loads((directory / "data/manifest.json").read_text())
        for row in manifest["files"]:
            path = directory / "data" / row["compressed_name"]
            with path.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            require(digest == row["compressed_sha256"], f"Compressed checksum: {path.name}")
            with gzip.open(path, "rb") as stream:
                payload = stream.read()
            require(hashlib.sha256(payload).hexdigest() == row["sha256"],
                    f"Uncompressed checksum: {path.name}")
            require(len(payload) == row["bytes"], f"Uncompressed size: {path.name}")
        summary = json.loads((directory / "output" / summary_name).read_text())
        require(summary["total_events"] == count, f"Event total: {folder}")
        require(summary.get("total_blocks", summary.get("total_retained_blocks")) == blocks,
                f"Block total: {folder}")
        require(summary["window_blocks"] == window, f"Smoothing: {folder}")
        require(summary["gap_count"] == gaps and summary["gap_threshold_seconds"] == 600,
                f"Gap convention: {folder}")
        require(math.isclose(summary["total_acquisition_hours"], blocks * 8.448 / 3600,
                             rel_tol=1e-12), f"Exposure: {folder}")
        for stats, (lo, hi, n, hours) in zip(summary["averaging_windows"], intervals):
            require(stats["start_day"] == lo and stats["end_day"] == hi,
                    f"Averaging interval: {folder}")
            require(stats["events"] == n, f"Inset count: {folder}")
            for key, expected in (("acquisition_hours", hours), ("rate_per_hour", n / hours),
                                  ("standard_error_per_hour", math.sqrt(n) / hours)):
                require(math.isclose(stats[key], expected, rel_tol=1e-12), f"{key}: {folder}")
        print(f"PASS: {folder}: lossless source data, {count} events, {window}-block rates, sqrt(N) errors")
    # Figure 2: retain the supplied digitized inputs and check all reproduced outputs.
    for name in ("2.5 kV_cm.csv", "2.7 kV_cm.csv", "2.9 kV_cm.csv", "3.1 kV_cm.csv",
                 "colla_fig3_digitized.csv"):
        require((root / "figure_2/data" / name).is_file(), f"Missing Figure 2 data: {name}")
    for name in ("colla_fig4_main", "colla_fig4_inset", "colla_fig4_single_column"):
        for ext in ("png", "pdf"):
            path = root / "figure_2/figures" / f"{name}.{ext}"
            require(path.is_file() and path.stat().st_size > 0, f"Missing Figure 2 output: {path}")
    print("PASS: Figure 2 input files and combined/separate outputs present")
    # Figure 3's original checker validates the regenerated model realization.
    import os
    import subprocess
    import sys
    env = dict(os.environ, MPLBACKEND="Agg")
    subprocess.run([sys.executable, str(root / "figure_3/check_calculation.py")],
                   cwd=root / "figure_3", env=env, check=True)
    require((root / "figure_3/outputs/strain_dipole_ordering_three_panel.svg").is_file(),
            "Missing Figure 3 conceptual schematic")
    # Figure S3 has no external experimental dataset; verify its computed states.
    stats = json.loads((root / "figure_S3/outputs/cage_results.json").read_text())
    require(stats["coupling"] == 0.15, "Figure S3 default coupling changed")
    require(stats["r0_values"] == [0.5127, 0.4891, 0.1982, 0.4898, 0.4288, 0.225],
            "Figure S3 pair parameters changed")
    for label in ("L", "R"):
        state = stats["states"][label]
        require(state["gradient_norm"] < 1e-7 and state["min_eigenvalue"] > 0,
                f"Unconverged or unstable S3 state {label}")
        require(len(state["pos"]) == 6, "Figure S3 host count")
    for name in ("lj_cage_with_center_particle_A0.15", "lj_cage_with_undistorted_reference_A0.15"):
        for ext in ("png", "pdf"):
            require((root / "figure_S3/outputs" / f"{name}.{ext}").is_file(),
                    f"Missing Figure S3 output: {name}.{ext}")
    print("PASS: Figure S3 supplied defaults, positive Hessians, force residuals, and outputs")


if __name__ == "__main__":
    main()
