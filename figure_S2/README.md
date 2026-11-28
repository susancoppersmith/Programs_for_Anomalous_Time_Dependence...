# Figure S2: run 3

This folder contains the complete program and source data needed for both
panels of manuscript Figure S2. No other figure folder or online data download
is required. The files are the authors' processed kept-event data, not the
complete raw-shot archive.

## Contents

- `plot_figure.py`: independent Python plotting program.
- `requirements.txt`: tested NumPy and Matplotlib versions (Python 3.11+).
- `data/run3_part*.json.gz`: full source files, parts 1-2 only, losslessly compressed.
- `data/manifest.json`: original upload names, byte sizes, timestamp coverage,
  and SHA-256 checksums for compressed and decompressed files.
- `output/`: generated vector PDF, 600-dpi PNG, and numerical summary JSON.
- `LICENSE`: MIT license for code and documentation.
- `DATA_LICENSE_AND_ATTRIBUTION.md` and `dataset_metadata.json`: original
  dataset credit and CC0-1.0 license information.

## Run

Open a terminal in this folder, with Python 3.11+ available:

```bash
python -m pip install -r requirements.txt
python plot_figure.py
```

You may use `python3` if that is your Python command. No LaTeX installation
is required. The `.json.gz` files should remain compressed; the program opens
them automatically and verifies the uncompressed source checksums.

Defaults resolve relative to the script, so it also works when launched
from another directory. Use `--output-dir PATH` to write figures elsewhere;
`--data-dir PATH` selects another directory of identically named inputs.
An uncompressed `.json` is accepted if its `.json.gz` counterpart is absent.

The combined two-panel figure is `output/figure_S2_revised_exposure.pdf` (or `.png`).
The two panels are side by side. Separate cumulative and rate PDF/PNG files
are also produced, with matching panel canvases.
Running the script overwrites its generated outputs, never its input data.

## Calculation

Use the last cumulative count in every 400-shot block. Difference endpoints
within each source file, starting from zero; concatenate integer block counts.
Cumulative counts are then the running sum across files. No block means or
every-400th-point subsampling is used for this revised calculation.

Each retained block contributes 8.448 s of acquisition exposure: 8.4 s of
measurements plus 0.048 s of metadata-reconciled overhead. Attempts with no
retained count/timestamp block contribute no exposure. Timestamp differences
locate blocks in elapsed clock time; they are not rate denominators.

The lower axis is day 20 plus elapsed time since the first retained
timestamp. Supplied data cover approximately days 20-30.06. The top axis sums
the same acquisition exposure used for the rates, with two-hour ticks located
at the first retained block reaching each threshold; zero is at the first
timestamp. No tick is interpolated through missing observations.

Rates pool counts and exposures over complete sliding windows of **20
blocks**, advancing one block at a time. Their horizontal positions are the
exposure-weighted mean elapsed days. Equal exposures make this equivalent to
a 20-point moving average of block rates. Lines and smoothing are split
at timestamp gaps greater than 600 s. An isolated segment shorter than
20 blocks has no plotted rate but still contributes counts and exposure
to the cumulative plot and applicable inset averages.

## Inset averages

All retained, unsmoothed blocks with timestamps inside the inclusive intervals
are used. Rate = N/T and error = sqrt(N)/T, in events per acquisition hour.
These symmetric estimated one-standard-deviation Poisson counting errors
assume independent events and known acquisition exposure. They are not exact
confidence intervals and include no systematic or correlation uncertainty.

| Interval | Elapsed days | Events N | Exposure T (hours) | Rate | Error |
|---|---|---:|---:|---:|---:|
| Before | 21-23 | 244 | 3.390933 | 71.956590 | 4.606549 |
| After | 26-29.5 | 24 | 3.381547 | 7.097344 | 1.448739 |

Unrounded values, input hashes, gaps, and totals are stored in the summary JSON.
The shaded intervals show these exact averaging ranges; the inset starts at zero.

## Attribution

See `DATA_LICENSE_AND_ATTRIBUTION.md` for the original experimental data
creators, dataset DOI, paper, and CC0-1.0 terms. The new code and documentation
use MIT. The rate analysis is a subsequent reanalysis, not an original-author
published rate table.

