# Figure 2: Colla et al. figure digitization

This folder is **Figure 2 in the current manuscript**. The `colla_fig4_*`
output names refer to the source publication's Figure 4, not to the current
manuscript figure number. The principal manuscript output is
`figures/colla_fig4_single_column.pdf` (or `.png`).

From anywhere, run `python /path/to/figure_2/plot_figure.py`. This wrapper
uses the supplied `generate_figures.py` unchanged and selects a headless
plotting backend. The original direct command below is also supported.

The inverse-field inset values are embedded explicitly in
`generate_figures.py` as `inv_e` and `log_tau_e`; the other values are in
the supplied CSVs. No external download is required. Data are digitized
estimates, not the original authors' raw measurements. The qubit dataset's
CC0 license does not apply to these Colla data.

This repository contains the digitized data and Python source code used to generate the plots based on Figures 3 and 4 of:

E. V. Colla et al., *Long-Time Relaxation of the Dielectric Response in Lead Magnoniobate*, Phys. Rev. Lett. **74**, 1681 (1995).

## Contents

- `generate_figures.py` — reads the CSV data files, creates the plots from those data points, connects the main-panel points in acquisition-time order, fits the two exponential dependences, and writes the output figures.
- `requirements.txt` — Python package requirements.
- `data/2.5 kV_cm.csv`, `data/2.7 kV_cm.csv`, `data/2.9 kV_cm.csv`, `data/3.1 kV_cm.csv` — WebPlotDigitizer data for the four Figure 4 main-panel curves.
- `data/colla_fig3_digitized.csv` — digitized Figure 3 data.

## Requirements

Python 3 with the packages listed in `requirements.txt`:

```bash
python3 -m pip install -r requirements.txt
```

## Usage

1. Open Terminal.
2. Change directory to the repository folder. For example:

```bash
cd /path/to/colla_figures_repository
```

3. Install the required Python packages:

```bash
python3 -m pip install -r requirements.txt
```

4. Run the plotting script:

```bash
python3 generate_figures.py
```

The script writes the following PNG files into `figures/`:

- `colla_fig4_main.png`
- `colla_fig4_dependences.png`
- `colla_fig4_single_column.png`
- `colla_fig4_inset.png`

The script also writes vector-format PDFs for the main panel, inset, and
single-column composite: `colla_fig4_main.pdf`, `colla_fig4_inset.pdf`, and
`colla_fig4_single_column.pdf`. The composite reproduces the paper-style
main-panel-plus-inset layout. The main panel is also written on its own, and
the inset dependence plot is written on its own. The main panel and composite
have no legend or panel labels; the manuscript caption can identify the field
values. The file `colla_latex_single_column.tex` contains a ready-to-copy LaTeX
inclusion example.

The combined dependence panel includes arrows indicating the inverse-field and inverse-temperature directions, as shown in the manuscript figure.

The script reads the input data from `data/`; it does not depend on the previously generated PNG files. To reproduce the figures from the digitized data, run the command above from the repository root.

## Digitization note

The four Figure 4 CSV files were produced with WebPlotDigitizer. Values are digitized estimates from the published figure, not the authors' original underlying data.
