# Pion known-spectrum finite-reference score stress test

**Synthetic only.** `physical_score=null`; the Pion v1 evaluator and data remain unchanged. The signal model is
`C(t)=A0 f(m0,t)+A1 f(m1,t)`, with `f(m,t)=exp(-m t)+exp(-m(16-t))`. The reader's existing `statistics.risk()` is evaluated over a declared synthetic mass sensitivity domain `[0.30,0.60]` at six fixed points. It is not a continuous confidence set.

![Known-spectrum score ratios across reference masses](known_spectrum_reference_scores.png)

The four panels place the known true ground mass against the same reference grid and plot the paired score envelope `100×risk(local)/risk(candidate)`. A horizontal 100 line marks equal risk. The inside (`m0=.40`) and boundary (`m0=.30`) positive-excited cases show reference-dependent rank changes; the outside (`m0=.70`) case tests a truth beyond the declared family. The final panel uses a negative excited overlap chosen so the noiseless candidate correlator cancels at `t=2`. A separate near-zero ground-overlap control fails the existing amplitude-identifiability rule and stays in `failed`.

Each arm's risk comes from `tasks.pion_projection.statistics.risk` using 32 blocks and 32 paired resampling rows. The 128 panels are independent Gaussian perturbations generated with a fixed seed. Percentile/Bonferroni intervals are a pipeline stress display only: the panels have no Markov dependence, no coverage receipt, and no interpretation as calibrated confidence intervals. Denominators are 4 known-spectrum cases, 24 reference cells, 3,072 score-panel replicas, plus one near-zero-overlap planned failure.

Text flow: `known spectrum -> paired block panels -> production risk() at each mass point -> finite-family score envelope -> compare against 100; low-overlap fit failure remains failed`. This does not reconstruct PP/A4P from source bytes, handle a continuous `F0` enclosure, or complete dependent-block calibration. No production, validation, or sealed data were read.
