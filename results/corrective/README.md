# Corrective patient-level analysis

These three small tables contain only aggregate results from the fully cross-fitted corrective analysis. They contain no patient or sample identifiers, mapping keys, sequence contexts, model weights, or row-level patient predictions.

- `historical_and_corrected_summary.tsv` places the historical and corrected estimates side by side.
- `corrected_sensitivity_summary.tsv` reports six predefined corrected sensitivity estimates.
- `corrected_permutation_summary.tsv` reports the completed fixed-universe and complete-pipeline profile-exchange analyses.

The corrected analysis was designed after the historical result and is therefore interpreted as an integrity correction, not as a new confirmatory test. It does not overturn the historical conclusion that incremental value was not established.

The tables are produced by `scripts/build_cp07r_public_release.py`. Full patient-level inputs and outputs are deliberately excluded from the public repository.
