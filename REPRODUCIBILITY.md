# Reproducibility and packaging checks

Checked on 2026-11-29.

Environment: Python 3.12.14, NumPy 2.3.5,
Matplotlib 3.10.8, SciPy 1.17.0.

All six independent entry points and the root runner completed successfully.
The ZIP was also extracted into a separate clean directory. Running the root
runner from outside that directory regenerated all six figure packages and
passed 33 output comparisons with the packaged results.
All original scientific programs, CSV inputs, and compressed qubit data were
preserved byte-for-byte from the supplied packages. Source hashes and the
packaging-only changes are recorded in `PROVENANCE.json`.

## Figure-specific checks

- Figures 1/S1/S2: original-data hashes, integer counts, acquisition exposures,
  smoothing choices, gaps, and sqrt(N) inset errors pass. Reproduced PNGs,
  rendered PDFs, and numerical summaries match the supplied revised outputs.
- Figure 2: source digitizations and original program unchanged; all supplied
  PNG/PDF outputs reproduce (pixel comparisons, allowing PDF metadata dates).
- Figure 3: saved numerical arrays reproduce. The supplied finite-difference
  Kelvin-Hessian, tensor-eigenvalue, reciprocity, and single-flip stability
  checks pass. The three-panel SVG reproduces byte-for-byte; the separate
  two-panel numerical PNG/PDF reproduce their supplied images.
- Figure S3: the command in the supplied RTF instructions runs at A=0.15.
  Both layouts are generated. There was no reference manuscript image in
  this supplied S3 package, so no independent manuscript-image match is claimed.
  Both relaxed states have force residuals below 1e-7 and positive eigenvalues
  of the gauge-fixed Hessian. Results are in `figure_S3/outputs/cage_results.json`.

| S3 branch | Gradient norm | Smallest Hessian eigenvalue |
|---|---:|---:|
| L | 6.88500042e-11 | 0.0474010449 |
| R | 2.13849193e-10 | 0.0481924098 |

These are code/reproduction and local numerical checks, not a validation
of all physical interpretations or proof of global energy minima.

## Packaging

- 97 files in the repository, below the browser's 100-files-per-upload limit.
- Largest file: `figure_S1/data/run2_part2.json.gz`, 9,420,712 bytes, below 25 MiB.
- Eight full processed qubit JSON sources are included as lossless `.json.gz` files.
- The outer ZIP contains one copy of each figure package, not nested duplicate archives.
- No virtual environments, caches, OS metadata, credentials, or absolute local paths are included.
- Original uploaded files remain unchanged.

PDF/SVG metadata and numerical rendering may vary across Python/font/platform
versions. Pinned dependency versions and the complete source data are provided.
