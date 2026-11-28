# Source-data license and attribution

The MIT license applies to the new analysis/plotting programs and their
documentation, not to the third-party experimental data.

## Original experimental data

The source dataset is:

Giuseppe Ruggero Di Carlo, Marios Samiotis, Anand Kamlapure, Matvey Finkel,
Nandini Muthusubramanian, Marc Beekman, Nadia Haider, Bart Segers,
Santiago Valles Sanclemente, and Leonardo DiCarlo (2026),
*Data supporting the publication "Qubit error bursts in superconducting
quantum processors of Quantum Inspire: quasiparticle pumping and anomalous
time dependence"*, 4TU.ResearchData.

- Dataset DOI: https://doi.org/10.4121/5fe71572-e7a9-4c07-88dd-3dfda3ff99a2
- Dataset landing page: https://data.4tu.nl/datasets/5fe71572-e7a9-4c07-88dd-3dfda3ff99a2
- Original paper: https://arxiv.org/abs/2602.18388
- Original authors' analysis repository: https://github.com/DiCarloLab-Delft/QubitErrorBursts

The dataset's DataCite metadata, checked on 2026-11-28, specifies
**Creative Commons Zero v1.0 Universal (CC0-1.0)**:

- https://creativecommons.org/publicdomain/zero/1.0/
- Legal text: https://creativecommons.org/publicdomain/zero/1.0/legalcode
- Metadata source: https://api.datacite.org/dois/10.4121/5fe71572-e7a9-4c07-88dd-3dfda3ff99a2

The metadata extract in `dataset_metadata.json` records that source,
attribution, and license. This repository does not relicense the source data.
Scientific reuse should cite the original dataset and original paper as well
as the subsequent analysis/manuscript when appropriate.

## Exactly what is included

The eight JSON files are the authors' **processed data files supplied for this
analysis**, not the complete original raw-shot archive. They are included in
full, with no columns or arrays removed. Gzip compression is lossless: the
decompressed bytes, including formatting, match the received JSON files.
The files are renamed to `runX_partY.json.gz`; original upload names, source
SHA-256 hashes, byte sizes, and compressed-file hashes are recorded in each
figure's `data/manifest.json`.

The new rates, summary statistics, and figure layout are a subsequent
analysis. They must not be attributed to the original authors as if they
were the original paper's numerical results. No original-author plotting
code is copied into these independent replotting programs.
