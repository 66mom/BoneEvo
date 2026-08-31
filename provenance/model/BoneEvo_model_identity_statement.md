# BoneEvo Evo 2 model identity statement

## Accepted checkpoint

BoneEvo used the exact checkpoint `evo2_7b`, not `evo2_7b_base`.

- Evo2 package: `evo2==0.6.0`
- Arc Institute source commit: `53f195997257c56c00e5ef8d33a54f5baad143a6`
- installed Evo2 package-tree SHA-256: `eb3884de849c37edd2d70b02d18a538b35df3ecc4bed8c3d3ff02e34940603d5`
- wheel SHA-256: `9765a9dd80ab6802a2d88f0e334383746d78a651b3d6889a8c62474d3ab565f3`
- Hugging Face repository: `arcinstitute/evo2_7b`
- weight revision: `a374d4957fdfa1b99c90b3dca53bff88ffa5bdc5`
- weight object: `evo2_7b.pt`
- weight bytes: `13,766,621,200`
- weight SHA-256: `c66645929dc1b9c631f5be656da8726f38946315dc9167000a615dd626fcecf4`
- configured model file: `evo2/configs/evo2-7b-1m.yml`
- configuration SHA-256: `9637f84ffd796f42cce3f926832b3999ff34a82686beba04505327162b288b1a`
- configured maximum sequence length: `1,048,576`
- study scoring window: `8,192 nt`

The accepted SNV formal-run manifest has SHA-256 `544296c52b05cc446749734d49bc0306af955dc4f7fddea9300f6fa369544b58`. The accepted non-SNV formal-run manifest has SHA-256 `23bc4c8fd763278533668338ea55e117132ac1b41995fefcceee159dac962d46`. Both record the same checkpoint and weight identity.

The formal manifests directly record the checkpoint name, weight byte count and SHA-256, context and scoring options, and run outputs. The Hugging Face repository/revision, weight filename, and configuration path/hash are a post-run provenance crosswalk established by the exact weight hash and the pinned official source commit; they were not separate fields in both formal manifests. This distinction preserves the original run record while documenting the official artifact that matches it.

## Scoring semantics

Every input was exactly 8,192 uppercase A/C/G/T characters. Any other character failed validation before tokenization. Evo2 instantiated `CharLevelTokenizer(512)`. Batch size was one, no beginning-of-sequence token was prepended, custom kernels were disabled, and `reduce_method="mean"` was used. An 8,192-token input without a beginning-of-sequence token produced 8,191 next-token likelihood terms, corresponding to input positions 2 through 8,192; the first input token was excluded. Positional log probabilities were converted to float32 before NumPy mean reduction.

Wild-type and alternate sequences were scored separately in the forward and exact full-sequence reverse-complement orientations. The frozen direction was:

`delta_fwd = LL(ALT_FWD) - LL(WT_FWD)`

`delta_rc = LL(ALT_RC) - LL(WT_RC)`

`disruption_score = -(delta_fwd + delta_rc) / 2`

The accepted runtime used Python 3.11.6, PyTorch 2.6.0+cu124, CUDA runtime 12.4, and an NVIDIA A10 with compute capability 8.6. Model weights are not part of the shareable BoneEvo release.

## Retained provenance limitations

The formal-run evidence did not record the exact VTX package version or source hash for the external `CharLevelTokenizer` implementation. The Evo2 package-tree hash therefore does not by itself cover the tokenizer implementation. The evidence also did not record whether the active model forward pass used the configuration's FP8 input-projection path or a BF16 fallback; hardware BF16 capability and float32 reduction do not resolve the forward arithmetic precision. These two fields are not inferred from defaults.

This incomplete tokenizer and forward-precision provenance is a submission-level model-provenance blocker under the v3 closeout protocol. It does not change the already frozen numerical results, but it prevents a claim that every runtime component has been exactly identified.
