# Manuscript figures: 1, 2, 3, S1, S2, and S3

One repository containing all six figure packages supplied for the manuscript:
programs, required experimental data, model definitions, generated figures,
and figure-specific READMEs. The figure numbers below are the manuscript's
numbers, not those of the source publications.

| Folder | Contents | Principal output |
|---|---|---|
| `figure_1/` | Run 1 cumulative counts, acquisition-time rates, and inset | `output/run1_figure1_revised_exposure.pdf` |
| `figure_2/` | Colla digitized dielectric-relaxation data, main panel and inset | `figures/colla_fig4_single_column.pdf` |
| `figure_3/` | Three-panel strain-dipole schematic and a separate two-panel numerical illustration | `outputs/strain_dipole_ordering_three_panel.svg`; `outputs/strain_dipoles_biaxial_compression.pdf` |
| `figure_S1/` | Run 2 cumulative counts, rates, and inset | `output/figure_S1_revised_exposure.pdf` |
| `figure_S2/` | Run 3 cumulative counts, rates, and inset | `output/figure_S2_revised_exposure.pdf` |
| `figure_S3/` | Relaxed spring cage with a Lennard-Jones particle, L/R configurations and reference-cage layout | `outputs/lj_cage_with_undistorted_reference_A0.15.pdf`; `outputs/lj_cage_with_center_particle_A0.15.pdf` |

PNG alternatives and separate panels are included where the original programs
produce them. Figure 3's supplied three-panel schematic is a native SVG, not
the two-panel PDF: the two drawings are different outputs and both are kept.
Figure S3's supplied program generates both listed layouts at its default
coupling of 0.15. No manuscript image was supplied inside that S3 package for
an independent image match; the reproduction uses the command and parameters
specified in its supplied instructions.

## Install and run

Python 3.11 or newer is required; Python 3.12.14 was used for testing. The root
requirements pin NumPy 2.3.5, Matplotlib 3.10.8, and SciPy 1.17.0. No LaTeX,
Git LFS, or external dataset download is needed to run the figures. Installing
Python packages requires internet access unless they are already installed.

In Terminal, change into this extracted directory and run:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run_all.py
```

On Windows Command Prompt, activate with `.venv\Scripts\activate` instead.
The model calculations can take a few minutes on some computers.

To regenerate selected figures only:

```bash
python run_all.py 2 S3
```

Or use a figure's independent entry point:

```bash
python figure_3/plot_figure.py
```

The `plot_figure.py` entry points work from any current working directory.
For Figures 2, 3, and S3, these are small wrappers around the supplied original
programs; original scientific programs and parameters have not been altered.
The S3 wrapper additionally exports its calculated states and input constants
to `outputs/cage_results.json`. The original S3 program writes to its working
directory; use the wrapper for the organized `outputs/` layout.

Running a figure overwrites its generated outputs, never its experimental
input data. The scripts do not read stored figure images to make the plots.

`python verify_repository.py` checks qubit source-data hashes and numerical
summaries, the presence of Figure 2 inputs/outputs, the original Figure 3
finite-difference/stability tests, and the S3 convergence/stability results.
`REPRODUCIBILITY.md` describes the checks performed before packaging.

## Data and model inputs

- Figures 1, S1, and S2 contain the eight full author-supplied processed JSON
  files as lossless `.json.gz` files. **Leave them compressed**: the programs
  read them directly. The original data, timestamp coverage, byte sizes, and
  SHA-256 hashes are recorded in each `data/manifest.json`.
- Figure 2 contains the supplied digitized CSVs. Its inverse-field inset
  values are also explicitly listed in `generate_figures.py`. They are
  digitized estimates, not the original authors' raw data.
- Figure 3 is a model/schematic, not experimental data. All parameters, the
  random seed, and schematic site records are in the programs. The numerical
  realization is saved in `outputs/strain_dipole_realization.npz`.
- Figure S3 is a model, not experimental data. Its spring geometry, pair
  parameters, starting positions, and minimization procedure are specified
  in the original program and explained in its README.

For the qubit figures, rates use 8.448 seconds of retained acquisition exposure
per 400-shot block, not wall-clock timestamp differences. Figures 1, S1, and S2
use 10-, 20-, and 20-block pooled sliding rates respectively, with no smoothing
across timestamp gaps over 600 seconds. Insets use unsmoothed counts N and
exposure T with rate N/T and symmetric approximate one-standard-deviation
counting errors sqrt(N)/T. Detailed intervals and assumptions are documented
in each folder. These conventions are unchanged from the supplied revised
figure packages.

The strain-dipole conceptual schematic does not compute a thermodynamic phase
transition or transition kinetics. Its 18 explicitly positioned symbols are
distinct from the 36-site interacting numerical model. S3 reports a best-fit
infinitesimal affine strain, not a Green-Lagrange strain.

## Licensing, attribution, and publication

The code and documentation use the MIT license approved for this project;
see `LICENSE`. Experimental data are not relicensed by that software license.
See `CREDITS_AND_DATA.md` for source attribution and the distinction between
the qubit dataset's CC0-1.0 terms and the Colla digitized values.

The repository preserves the supplied calculation programs and scientific
choices. Packaging adds uniform entry points, explanatory documentation,
numerical checking, and a root runner. It does not establish the correctness
of every physical interpretation in the manuscript.

See `UPLOAD_TO_GITHUB.md` for browser-upload steps, making a release, and
optionally archiving the entire code-and-data repository through Zenodo. No
GitHub repository, release, or Zenodo record has been created on your behalf.
