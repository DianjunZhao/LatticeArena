# D11 public Q0 real-link CPU smoke

**Real public input bytes, one CPU operator application.** This demonstrates that the pinned Q0 tensor can be mapped into the existing `(direction,z,y,x,color,color)` reader layout and accepted by its opt-in approximate-unitarity guard. It does not train or score an arm; `physical_score=null`.

## Source and conversion

The source is the byte-pinned LATTICE2025 `configs/16c32/Q0.pt` file, SHA-256 `de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`. The shared strict ZIP reader does not execute pickle. Source axes are `(direction,x,y,z,t,color,color)`; the D11 helper expects three spatial directions with site axes `(z,y,x)`, so each spatial slice is explicitly transposed and time slice `t=0` is selected. The residual screen includes the three spatial link directions at all 32 source times.

## Numeric smoke

The maximum observed spatial-link Frobenius Gram residual across all times is `3.113436e-08`. The smoke passes caller cap `1.0e-07` to the helper, about `3.21x` this floating diagnostic. The cap is not an outward-rounded or independently certified source bound. On `t=0`, the existing CPU `G²P₄(H)G²` helper accepted a deterministic complex field (seed `20261201`), controls `[0.2, 0.4, 0.6, 0.8, 1.0]`, `alpha=0.1`, `steps=2`; input norm `1.111427e+02`, output norm `1.652335e+02`. These controls are an arbitrary valid-domain smoke value, not a trained model or calibrated filter.

![D11 public-link smoke diagnostics](d11_public_link_smoke.png)

Figure: left, maximum spatial-link Gram Frobenius residual at each of the 32 times; dashed line, analyst-supplied CPU guard cap. Right, deterministic field norm before and after one D11 helper call. Neither panel estimates physics risk.

## Remaining D11 and Optimize gates

This advances the source-byte and layout smoke only. The residual arithmetic still needs directed enclosure and independent SU(3)/determinant review. The Q0 configuration is topology-selected and cannot supply independent blocks. D04 candidate-blind PP/A4P reference, D06 paired planned macroblocks/chain calibration and full setup/solve/recovery costs, and both trainable-W comparisons (same-budget SLSQP and fixed degree-4 Chebyshev) remain unmeasured. No GPU/MPI, production evaluator, sealed input, or blind split was used.

Reproduce from repository root: `python -m tasks.optimize_gaussian.d11_public_config_smoke`. The output path is no-clobber. `protocol.json` and `summary.json` bind the source and CPU call; `artifact_hashes.json` records the report and copied source files.
