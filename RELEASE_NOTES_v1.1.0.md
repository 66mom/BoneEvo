# BoneEvo v1.1.0

This release adds the fully cross-fitted corrective patient-level analysis described in the revised manuscript.

Key additions:

- training-only target construction with exclusion of each inner validation patient from target estimation;
- patient-equal scaling and ridge fitting;
- patient-gene variant-count adjustment in both model arms;
- a 2,000-replicate patient-cluster bootstrap;
- fixed-universe and complete-pipeline patient-profile permutations;
- corrected Figures 5 and 6 in PNG and editable PDF format;
- aggregate corrective result tables and focused unit tests.

The corrected baseline-minus-extended mean absolute error was 0.0003303 (95% patient-bootstrap interval -0.0000930 to 0.0007950), approximately 77% smaller than the historical estimate. The fixed-universe and complete-pipeline tail fractions were 0.108 and 0.145. These post hoc corrective analyses did not establish incremental predictive value.

No Evo 2 rescoring was performed. This release contains no patient identifiers, patient/sample mappings, sequence-context payloads, controlled data, or model weights.
