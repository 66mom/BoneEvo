# Figure statistics and reproducibility ledger

This ledger documents visualization semantics only. Figure rendering introduced no new statistical analysis.

| Figure | Analysis unit / n | Center, spread, or interval | Test or calibration shown | Source |
|---|---|---|---|---|
| Main 1 / S1 | 4,091 admitted variants; 4,089 accepted; 3,900 SNVs; 189 non-SNVs; 65 patients; 2,173 patient-gene pairs | Counts only | None | `figure1_workflow.tsv`, `figure1_modalities.tsv`, `cp06_exact_exclusion_ledger.tsv` |
| Main 2 / S2 | 4,089 variants by event and frozen consequence group | Box: median/IQR; violin: descriptive density; displayed y-range is 1st-99th percentile only | None | `figure2_score_landscape.tsv` |
| Main 2 / S3 | 50 function-intact and 50 loss-of-function BRCA1 controls | Median/IQR and individual strand points | None added | `figure2_brca1_controls.tsv` |
| Main 2 / S4 | 100 unique deterministic rescoring checks | Individual absolute differences and maximum by check type | Exact repeat/concordance checks; no biological test | `figure2_repeat_concordance.tsv` |
| Main 3 / S5 | Predictor-specific eligible/scored denominators | Counts and fractions | None | `figure3_coverage.tsv` |
| Main 3 / S6 | CADD PHRED n=3,793; phyloP n=3,793; AlphaMissense n=1,739; SIFT damage n=2,171; PolyPhen-2 n=2,190 | Spearman rho with frozen gene-block 95% bootstrap CI | Frozen symmetric within-class common-subset correlations | `figure3_correlations.tsv` |
| Main 3 / S7 | Same five comparator-specific common subsets; Top 5% and Top 10% | Observed Jaccard; matched-null median and frozen 95% interval | Descriptive matched null; tail fractions are not declared p-values | `figure3_topk.tsv` |
| Main 4 / S8 | 23 unique variants; 30 direction records | Counts and within-class percentile positions | Outcome-independent frozen discordance thresholds | `figure4_discordant_unique.tsv`, `figure4_direction_records.tsv` |
| Main 5 / S9 | 65 patients; 2,173 patient-gene pairs | Patient-paired baseline/extended MAE; patient-weighted delta MAE; 2,000-draw frozen bootstrap CI | Frozen nested patient-level contrast and leave-one-patient-out influence | The rendered figure and aggregate summary are public; patient-level source rows are supplied only through journal review. |
| Main 5-6 / S10 | 65 patients; 1,000 ordinary and 1,000 burden-stratified permutations | Null delta-MAE histograms and observed delta line | Add-one one-sided empirical p: ordinary 0.053946 primary; burden-stratified 0.045954 sensitivity only | `figure5_ordinary_permutation.tsv`, `figure5_burden_permutation.tsv`, `figure6_robustness.tsv`, `figure6_post_gate_modes.tsv` |

The misleading consequence correlation summary (`n=28`, one ambiguous deletion class) is deliberately absent from the final correlation display. Its omission is a display-scope correction, not a new filter or statistical decision. All five displayed comparator correlations and their bootstrap intervals are copied from frozen source data.

Source provenance and SHA-256 values are in `supplementary/figures/source_data/source_provenance.tsv` and `derived_source_sha256.tsv`. The exact delivered 20-file supplement manifest is `supplementary/figures/supplementary_figures_manifest.json`.
