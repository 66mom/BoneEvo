# BoneEvo public figure-source release

This directory contains sanitized aggregate source tables first released with BoneEvo v1.0.0 for reproduction of Main Figures 1-4 and the non-patient-level components of the historical Figures 5 and 6. BoneEvo v1.1.0 adds corrected rendered Figures 5 and 6 plus aggregate numerical summaries under `results/corrective/`.

The sixteen files under `results/figures/cp07_resource_pivot/source_data/` let a reviewer regenerate Main Figures 1-4 and 6 with:

```text
Rscript scripts/plot_cp07_resource_figures.R release_preview
```

The preview removes `evo2_raw` and `comparator_raw` from the Figure 4 direction table. It omits the Figure 5 patient-error table and patient-level supplementary tables; the published Figure 5 image remains available in `figures/main/`. The preview includes no 8,192-nucleotide model-scoring context, patient/sample mapping, patient-level derived row, credential, controlled GDC payload, raw read, model weight, or direct third-party comparator file.

`release_preview_manifest.tsv` records each output's source hash, output hash, and transformation. The repository software license does not relicense third-party source material; see the root `THIRD_PARTY_NOTICE.md` for the source-specific boundary.
