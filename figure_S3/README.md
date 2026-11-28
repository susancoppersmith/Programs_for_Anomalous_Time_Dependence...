# Figure S3: relaxed spring cage and Lennard-Jones particle

This is the supplied Figure S3 program, with an added reproducible entry point
and numerical-result export. The original scientific program is unchanged.
The original short RTF instructions are retained as `README_original.rtf`.

## Run

Use the root repository's Python environment, or install this folder's
requirements with Python 3.12:

```bash
python -m pip install -r requirements.txt
python plot_figure.py
```

The wrapper can be launched from any working directory. It runs the original
program at its supplied defaults, writes to `outputs/`, and saves the relaxed
coordinates, energies, strains, force residuals, and Hessian stability checks
in `outputs/cage_results.json`. It does not read an existing image.

The relaxation follows stable solution branches through many small coupling
increments, so this figure may take a few minutes on some computers.

## Inputs and calculation

No external dataset is needed. All model inputs are explicit in
`make_lj_cage_with_center_particle.py`:

- Six host particles connected by the nine springs in `EDGES`, each with
  spring constant 1 and rest length given by the initial geometry `HOST0`.
- Additional particle with pair potential
  `V_i(r) = A * [(r0_i/r)^12 - 2*(r0_i/r)^6]` to each host particle.
- Default coupling `A = 0.15`.
- Pair-specific minimum separations, in host-particle order:
  `[0.5127, 0.4891, 0.1982, 0.4898, 0.4288, 0.2250]`.
- Initial additional-particle positions `(0.70, -0.30)` for L and
  `(1.27, -0.50)` for R. The same six pair parameters apply to both branches.
- Host 0 fixes translation and host 1 lies on the x axis to remove rotation;
  the remaining relative coordinates relax.
- SciPy BFGS minimization and continuation from `A = 0.0001` to the target
  in increments no larger than approximately `0.0005`.
- The strain is the symmetric part of a best-fit affine deformation minus
  the identity: an infinitesimal affine strain, not Green-Lagrange strain.

These are model calculations in dimensionless units, not measurements.
The numerical export records the same input constants and the results for
both configurations. It is generated data, not an input configuration file.

## Outputs

- `outputs/lj_cage_with_center_particle_A0.15.png` and `.pdf`: L/R configurations.
- `outputs/lj_cage_with_undistorted_reference_A0.15.png` and `.pdf`: an
  undistorted reference cage above the L/R configurations.
- `outputs/cage_results.json`: machine-readable input constants and results.

Both layouts are retained because the supplied program generates both.
The default is the command specified by the supplied RTF instructions.

## Optional parameter exploration

To reproduce the alternative example from those instructions, run the
original program with `--coupling 0.1755`. It writes into your current working
directory; run from an appropriate output folder. This is an optional
parameter study, not the default manuscript reproduction.

The original program also supports `--uniform-r0` and `--r0-values`; consult
`python make_lj_cage_with_center_particle.py --help`. Changing any of these
parameters changes the model and resulting figure.
