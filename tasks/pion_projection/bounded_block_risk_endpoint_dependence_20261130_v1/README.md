# Pion endpoint LCB: dependent target-set screen

**Synthetic method screen only.** The interval coverage probability is known by construction, but the interval generator is not an anchor estimator and supplies no physical anchor receipt. No lattice, production, GPU/QUDA, or sealed input was accessed. The result stays `NOT_READY/UNCERTIFIED`, `physical_score=null`.

## Question and construction

The fixed-domain endpoint method does not require score data and a random target interval to be independent. It requires (i) one simultaneous score event over both endpoints for all three comparisons and (ii) a separately valid marginal coverage statement for the target interval. For `alpha_score=0.04` and `alpha_anchor=0.01`, the union bound gives joint coverage at least `1-0.04-0.01=0.95`, without an independence assumption.

Here each planned block is an IID `U~Uniform(0,1)` state (`gamma_ps=1`). Comparison `j` uses candidate center `c_j` and reference `3.0` when `U<q_j`, otherwise `0.1`; `q_j=((c_j-0.1)/2.9)^2+0.05`. Thus every true lower-domain risk contrast at `m*=0.1` equals the release boundary `0.05`. The random interval is `[0.1,0.11]` when it covers `m*`, or `[1.8,1.9]` when it misses. Its miss probability is 2% conditional on the first score state being high and 0.5714% otherwise, yielding exactly 1% marginal misses. An independent Bernoulli(1%) interval policy is included as a control.

## Findings

- Replicates: `10,000`; planned blocks per chain: `16,384`; family size: `6`; chain-state denominator planned/valid/failed/abstained: `163,840,000/163,840,000/0/0`; comparison-score evaluations: `491,520,000/491,520,000/0/0`.
- Simultaneous score-endpoint coverage: `10000/10000` = `1.0000`, Wilson 95% Monte Carlo interval `[0.9996160016293234, 1.0]`.
- Dependent target-set coverage: `9883/10000` = `0.9883`; joint score-plus-target coverage: `9883/10000` = `0.9883` with Wilson interval `[0.9859969856065695, 0.9902280015846275]`.
- Independent-target joint coverage: `9894/10000` = `0.9894` with Wilson interval `[0.9871964933876566, 0.9912276490071249]`.
- Boundary false-release rate: dependent `117/10000` and independent `106/10000`. These are Monte Carlo outcomes for this DGP, not a calibrated physical error rate.
- Target-set dependence check: miss rates conditional on the first score state were `0.0237` (high) and `0.0065` (low); designed rates are `0.0200` and `0.005714`. The exact marginal miss probability remains `0.0100`.
- Production helper parity: `3` short IID paths, max endpoint mean/LCB discrepancy `5.55e-17` (tolerance `2e-14`).

![Coverage and endpoint-bound diagnostic](coverage_and_dependence.png)

Text flow: `same score-chain path -> six fixed-domain endpoint LCB events -> data-dependent A formed from first score block -> check A's exact 99% marginal coverage -> combine the two events by union bound -> report conditional lower bounds or abstain`. The experiment illustrates that dependence is allowed when both marginal guarantees are valid. It does not validate an anchor CI procedure, Markov theorem assumptions for HMC, target correspondence, source authority, score support in production, or the Pion physical reference.

Open physical gates remain: same-snapshot open calibration source; anchor scalar map/support and actual marginal coverage evidence; score-chain pseudo-gap and initial-law receipts; target correspondence to candidate-blind E reference; common-bias `C/R` bound; and independent review. No synthetic result closes those gates.
