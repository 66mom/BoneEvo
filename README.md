# BoneEvo

BoneEvo is the public analysis and figure-reproduction repository for the study
**“Benchmarking Evo 2 zero-shot variant scores and downstream molecular prediction in osteosarcoma.”**

The study evaluated strand-aware Evo 2 zero-shot scores across 4,089 variants
from the open TARGET osteosarcoma resource. Evo 2 produced technically stable,
partially distinct rankings. A fully cross-fitted corrective patient-level
analysis found only a 0.0003303 reduction in mean absolute error, with a 95%
patient-bootstrap interval spanning zero and profile-exchange tail fractions
of 0.108 and 0.145. Incremental predictive value was therefore not established.
This repository supports transparent reproduction of the benchmark; it is not
a clinical decision-support tool.

## Contents

- `src/boneevo_openonly/`: patient-level evaluation modules.
- `scripts/`: primary, permutation, robustness, table, and figure workflows.
- `config/cp07.yaml`: analysis configuration and decision rules.
- `config/cp07r_corrective.yaml`: concise specification of the corrective analysis.
- `results/corrective/`: deidentified aggregate corrected results.
- `release_preview/results/figures/cp07_resource_pivot/source_data/`: sanitized aggregate source tables for Main Figures 1-4 and 6, plus the non-patient-level components of Figure 5.
- `supplementary_tables/`: publication-facing tables that do not contain patient-level derived records; patient-level Tables S10 and S13 remain available through the journal review process.
- `figures/`: rendered main and supplementary figures.
- `tests/`: focused tests for the public evaluation workflow.
- `provenance/`: model and runtime identity records needed to interpret the
  reported scores.

## Environment

The Python environment is described by `pyproject.toml`, `uv.lock`, and the
files under `env/`. The figure scripts were developed with R 4.6.1; package
versions are recorded under `provenance/figure_environment/`.

Run the focused public test suite with `pytest -q tests/unit`.

## Figure reproduction

From the repository root, regenerate Main Figures 1-4 and 6 from the sanitized
source tables with:

```bash
Rscript scripts/plot_cp07_resource_figures.R release_preview
```

The script leaves the distributed Figures 5 and 6 unchanged because their
patient-level source tables are not included in the public repository. The
supplementary figure workflow and non-patient-level machine-readable tables are
included for inspection and extension. Re-running the full patient-level model comparison
requires reacquisition of the cited TARGET-OS and comparator sources and the
authorized Evo 2 checkpoint; those third-party payloads are not redistributed.

## Public-data and privacy boundary

This release contains no controlled GDC data, raw reads, direct patient or
sample identifiers, patient/sample mapping keys, credentials, Evo 2 model
weights, 8,192-nucleotide model-scoring contexts, or patient-level derived
performance and influence rows. Corrective Figures 5 and 6 are distributed only
as rendered aggregate visualizations, with aggregate numerical summaries under
`results/corrective/`.

## Licensing

Original BoneEvo software is released under the MIT License. Data tables and
source-derived fields are not relicensed by that software license; see
`THIRD_PARTY_NOTICE.md` and the source/version table in `supplementary_tables/`.

## Citation

Citation metadata are provided in `CITATION.cff`. Please cite the associated
manuscript and the underlying TARGET-OS, comparator, and Evo 2 sources listed in
the manuscript.
