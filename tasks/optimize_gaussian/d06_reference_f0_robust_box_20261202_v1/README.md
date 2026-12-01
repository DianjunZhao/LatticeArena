# D06 robust f0(t) box diagnostic

![Time-dependent f0 box sensitivity](d06_reference_f0_time_box.png)

This deterministic formula diagnostic extends the earlier common-scale
profile to a four-coordinate positive box. For each time `t=(2,3,4,5)`,
`f0_true(t)/f0_hat(t)` can vary independently within `[1-delta,1+delta]`.
Within a block-time pair, Trainable-W and a comparator use the same scale.
The exact piecewise-quadratic minimum preserves that shared reference; the
blockwise relaxation then allows each paired block to choose its own least
favorable vector, which can only lower the empirical contrast further.

The fixture has three synthetic paired blocks. At the largest tested box
(`delta=40%`), its joint lower-envelope margin is
`-0.062326`; its largest tested positive
box margin is `delta=25%`. These are fixture properties, not
statistical power or physical Optimize results. The common-scale curves are a
subset of the 4-D box and are shown to reveal the conservatism from allowing
time-dependent and block-dependent least-favorable choices.

## Inference contract enabled by this helper

If a candidate-blind independent E-chain supplies a genuinely joint outward
confidence set for the full positive `f0(t)` vector, its axis-aligned hull is
a conservative superset. The helper minimizes each block's Trainable-W risk
and both paired contrasts over that hull, retaining the same `f0(t)` in both
arms at a given time. Because each block's lower envelope is no larger than
the score/contrast at any one common reference vector, a positive denominator
witness and positive Markov lower bounds for both lower-envelope contrasts
are sufficient for a robust pass. Conditional on the E-chain, these are fixed
block functions; the independent score chain can use one IUT Markov alpha for
both fixed contrasts. The ledger is
`alpha_reference + alpha_Markov + TV <= alpha_total`; e.g. `0.010 + 0.038 +
0.002 = 0.050`. The helper's predeclared default is
`alpha_reference=0.010` (20% of the total family budget);
the remaining D06 stationary budget is `0.040 - TV`. There is no extra
division by the two IUT contrasts.

For a real use, `alpha_reference` must cover joint confidence-set miss
probability; model-discrepancy bounds must be inside that set; the E-chain and
score chain must be demonstrably independent; the paired macroblock gap and
path-level TV receipts must apply; and `epsilon_num` must hold uniformly over
all admitted `f0(t)` values. The helper checks receipt-hash format only. A
passing output would remain conditional until those source receipts and
independent review are valid.

## Diagram as text

`independent E-chain -> joint positive F0 -> conservative coordinate hull ->
exact per-block shared-f0 lower envelopes -> paired Markov/IUT + alpha_ref/TV
ledger -> separate uniform epsilon_num -> pass or ABSTAIN`

Profile rows `10/10/0/0` (planned/valid/failed/abstained).
Physical evidence `0/0/0/1`; `physical_score=null`; `certified=false`.
No production or sealed data, GPU, or QUDA was read.

Diagnostic source SHA-256 `5b2b492068cb1770a5f3790773660965b0d13499582b118cdc3e9c8f10aab12d`; reducer SHA-256 `0771f381982ad1e08835c2d252ae60d7a3c155ae6feb3c7804796140b2ff4f77`;
profile CSV SHA-256 `dd955b9327c4b5db5412b180eaa4f33ea1a438bde169f540dc7e37c524899da3`; figure SHA-256 `483c651599974f80ae80ed1d7a569230b03603ddf52d99a1286cf68aae0664f8`.
