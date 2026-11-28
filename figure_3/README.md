# Figure 3: strain-dipole ordering figures

This is the Figure 3 package supplied for the current manuscript. It contains
both the three-panel conceptual schematic and a separate two-panel numerical
illustration. Both original programs and their scientific parameters are
preserved. The schematic is **not** the output of the 36-site simulation.

Run `python /path/to/figure_3/plot_figure.py` from anywhere to regenerate both
and run the calculation checks. The three-panel output is
`outputs/strain_dipole_ordering_three_panel.svg`; the numerical illustration
is `outputs/strain_dipoles_biaxial_compression.pdf` (and `.png`/`.svg`).
The source package supplies the three-panel drawing in SVG format; this
repository preserves that native vector output rather than substituting the
two-panel PDF for it.

No external experimental data are needed. All input parameters, seeds, and
schematic site records are in the programs. The numerical calculation writes
`outputs/strain_dipole_realization.npz` as its computed data.

Source code, numerical data, and figures illustrating fixed two-site
interstitial occupations in a strained thin-film geometry.

## Requirements and execution

Tested using Python 3.12.14, NumPy 2.3.5, and Matplotlib 3.10.8. Use Python 3.11
or newer with the pinned dependencies. No input images or external datasets are
required. All paths are resolved relative to the programs, not the working directory.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python make_strain_dipole_orientation_figure.py
python make_three_panel_schematic.py
python check_calculation.py
```

On Windows activate with `.venv\Scripts\activate`. For a headless machine set
`MPLBACKEND=Agg` before running the calculation (PowerShell:
`$env:MPLBACKEND="Agg"`). The calculation runs Metropolis annealing followed by
single-spin descent and then draws the figure from the computed occupations.
It does not display a stored picture.

## Programs and outputs

- `make_strain_dipole_orientation_figure.py`: 36-site interacting calculation;
  generates `outputs/strain_dipoles_biaxial_compression.png`, `.pdf`, and `.svg`.
  Panel (a) is an annealed zero-applied-strain state; panel (b) is annealed in a
  uniform applied strain bias. Fixed axes and site identities are retained.
- `outputs/strain_dipole_realization.npz`: fractional drawing positions,
  interaction positions, axes, in-plane flags, difference tensors, coupling
  matrix, quenched fields, applied strain template/bias, and both occupation
  configurations. Read with `numpy.load(path)`; `.files` lists array names.
- `make_three_panel_schematic.py`: draws
  `outputs/strain_dipole_ordering_three_panel.svg` using explicit vector geometry
  and 18 site records. The panels illustrate an unstrained disordered substrate,
  a strained substrate with unchanged occupations, and an ordered strained
  substrate. The transition is labeled “Ordering transition”.
- `check_calculation.py`: independently checks the Kelvin Hessian by finite
  differences, coupling reciprocity, tensor eigenvalues, and single-flip stability.
- `strain_dipole_calculations.tex`: appendix section for inclusion in a manuscript.
  It uses standard LaTeX tables with `l` columns, not paragraph-width columns.
- `references.bib`: elastic-dipole reference cited by the appendix.

The three-panel SVG is a conceptual schematic with explicitly specified glyph
positions and occupations, not a 36-site simulation output. It does not compute
transition kinetics or a thermodynamic phase transition. No image or SVG is read
as input by either drawing program. The simulated and conceptual figures are
distinguished in the appendix.

## Model

The implemented dimensionless energy is

`H = (1/2) sum_ij J_ij sigma_i sigma_j - sum_i (h_i + b_i) sigma_i`,

with `sigma_i=+/-1`, `DeltaP_i=-0.40 I + 1.40 n_i n_i.T`,
`J_ij=30 DeltaP_i,ab (partial_b partial_d G_ac) DeltaP_j,cd`, and
`b_i=80 DeltaP_i:diag(-1,-1,0.12)` in the strained calculation (zero otherwise).
The Kelvin tensor is that of an infinite isotropic elastic host, with `nu=0.30`
and `mu=1`. All pairs are included, with zero diagonal and no periodic images.
Tensor axes never rotate during energy minimization; colors encode occupations.

The numerical coefficients 30 and 80 define the model normalization. If physical
two-state tensors are written `P=Pbar+sigma DeltaP/2`, their pair and applied-strain
couplings contain factors 1/4 and 1/2 respectively; these must be accounted for
when relating the numerical coefficients to dimensional quantities. The strain
template `diag(-1,-1,0.12)` specifies relative components and is not a literal
order-one physical strain. The displayed deformation is visually enlarged and
chosen separately from the energetic bias. Interaction positions and the pair
matrix are held fixed in the two calculations. No film-surface, substrate, or
elastic-anisotropy boundary-value problem is solved.

## Numerical parameters and random sampling

NumPy `default_rng(20261009)` uses PCG64. All normal distributions below specify
**standard deviation**, not variance. Clipping sets a sample outside the interval
to the nearest endpoint, rather than redrawing it.

| Quantity | Value or distribution |
|---|---|
| Number of sites | 36 on a 6 x 6 grid |
| Lateral coordinates | grid index + 0.5 + independent Uniform(-0.19,0.19) |
| Fractional depth | clip(0.50 + Normal(0,0.105), 0.28,0.72) |
| Interaction depth | 0.50 times fractional depth, in grid-spacing units |
| Display lengths, unstrained | (3.60,2.84,0.30) |
| Display lengths, strained | (3.12,2.46,0.345) |
| Tensor principal values | (-0.40,-0.40,1.00) |
| Backbone population | 27 sites; polar angle Uniform(10 degrees,45 degrees) |
| Nearly-in-plane population | 9 sites, uniformly chosen without replacement |
| Nearly-in-plane polar angle | clip(pi/2 + Normal(0,0.12),1.25,1.89) radians |
| Azimuth | independent Uniform(0,2 pi) for all sites |
| Quenched biases | independent Normal(0,5) |
| Initial occupations | independent +/-1 with equal probabilities |
| Trial-site index | discrete uniform over all 36 sites |
| Acceptance variate | Uniform[0,1) for positive-energy flips |
| Restarts | 32 per bias condition; minimum attained energy retained |
| Temperature schedule | 75 logarithmically spaced values from 2.5 to 0.012 |
| Attempts per temperature | 360 = 10 N |
| Descent stopping criterion | no single-flip energy change below -1e-12 |
| Minority/backbone glyph opacity | 0.38 / 0.95; visualization only |

The factor 80/5=16 compares coefficients, not every site's actual bias ratio;
the applied field also contains the tensor contraction. Polar-angle sampling is
uniform in angle, not uniform solid angle. A single RNG stream generates
positions, orientations, local fields, and then annealing in each condition.
The algorithm finds single-flip-stable low-energy states, not proven global
ground states. The temperature schedule is an optimization device, not a
time-resolved cooling model.

## Reproducibility and checks

Run the calculation in a fresh process with the supplied dependencies. The
calculation seed resets on each invocation of `main()`. Expected zero-field
energy, rounded to six decimals: -145.127673 in model units. Floating-point and
font differences across platforms can affect exact rendering; PDF/SVG timestamps
can differ without a numerical change. The validation script compares the
analytic Hessian to finite differences at separation (1.1,0.7,0.3), step 1e-4,
relative tolerance 1e-4 and absolute tolerance 3e-9, and verifies local stability
of both saved states.

## Reference

E. Clouet, C. Varvenne, and T. Jourdan, “Elastic modeling of point-defects and
their interaction”, Computational Materials Science 147, 49–63 (2018),
doi:10.1016/j.commatsci.2018.01.053.
