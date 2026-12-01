# Pion target-adaptive IUT one-sided Markov screen

![One-sided Markov sensitivity and two-state null DP](bounded_block_risk_iut_one_sided.png)

## Decision and derivation

For a lower confidence bound, a false release at a fixed null requires the
planned score mean to fluctuate upward. The historical helper used the
two-sided Eq. (3.26) tail factor `2`; the optional `deviation_tail=upper` path
uses the positive-`theta` MGF from the proof of Paulin's non-reversible
Bernstein inequality and removes only that factor. With
`a=2 V_sum/gamma_ps` and `b=10 C M/(k_ps gamma_ps)`, Chernoff's bound at
`theta=u/(2a+bu)` gives

```text
P(S - E[S] >= u) <= exp(-u^2 gamma_ps /
  (8 V_sum + 20 u C M/k_ps)).
```

Thus `log(2 F/alpha_stationary)` becomes `log(F/alpha_stationary)` for this
one-sided event. The two-sided path stays the default. For an IUT, each
component null is tested at the allocated pointwise alpha; if any component
null is true, joint release implies that component falsely released, so no
extra multiplicity factor is required across the IUT components. The adaptive
target interval still uses its separate marginal miss budget.

The frozen planning point is `N=4000`, `gamma_ps>=0.20`, `alpha_score=.04`,
`alpha_anchor=.01`, initial-law `TV=.001`, midpoint `m=1.55` in `[.1,3]`,
strict LCB gate `.05`, and target support `M=.25`, `lambda=.625`. The Markov
event spends stationary alpha `.039`; the finite-plan mean shift is still
`2*lambda*TV=.00125`, and anchor/common-bias terms remain in the original score
units. No input or gate value is changed by this diagnostic.

| Conditional scenario | Two-sided | Upper-tail one-sided |
|---|---:|---:|
| Unit-support radius at N=4000 | `0.3200231` | `0.2787216` |
| Best-case LCB ceiling; no failures, zero common-bias | `0.0487356` | `0.0745490` |
| Ceiling; 1% failures and common-bias shift `.002` | `0.0342356` | `0.0600490` |
| First N whose ideal ceiling strictly exceeds `.05` | `4036` | `3326` |

The plotted ceiling is `mean_ceiling - lambda*(radius+2*TV) - C`, with planned
failure score `-1`. A ceiling above `.05` only means this necessary feasibility
screen does not rule out a pass. The one-sided route reaches the gate more
comfortably in these declared assumptions, but this is not a coverage, power,
anchor or physical-result guarantee.

## Exact finite-state null check

As a numerical check, a two-state Markov chain has score `+0.25` in state 1 and
`-0.25` in state 0, stationary `P(state 1)=.60`, `P(0→1)=3/25`,
`P(1→1)=23/25`, and eigenvalue `.8`. The exact pseudo-gap is `.36`; planning
uses the conservative lower bound `.20`. Dynamic programming tracks the
positive-state count and terminal state for `N=4000`; this is not Monte Carlo.
The midpoint affine map has `lambda=.625`. To make the strict null gate, the
one-sided path needs at least 3804 positive blocks; the two-sided path would
need 4011, which is impossible. Initial probabilities `.599/.600/.601` probe
both sides of stationarity:

| Initial P(state 1) | Required positive blocks | DP false-release probability | Total probability mass |
|---:|---:|---:|---:|
| `0.599` | `3804` | `1.770312254e-78` | `1.0000000000000009` |
| `0.600` | `3804` | `1.772299760e-78` | `1.0000000000000016` |
| `0.601` | `3804` | `1.774287267e-78` | `1.0000000000000009` |

The tiny probabilities are deterministic DP values computed in `longdouble`
and should be read as a toy numerical verification of the threshold logic,
not as a coverage certificate for the lattice chain.

## Diagnostic flow and remaining evidence

```text
fixed-null IUT component -> upper-tail concentration event
  -> replace log(2/alpha) with log(1/alpha)
  -> retain score alpha .04 - one path TV .001
  -> keep 2*lambda*TV and anchor/common-bias shift in raw units
  -> compare ideal midpoint ceiling and exact two-state null tail
  -> optional CPU route only; production receipts still required
```

The source theorem states a two-sided bound in Eq. (3.26); its proof derives a
positive-parameter MGF and then applies Markov's inequality. The one-sided
formula above uses that proof step before the two-tail union. [Paulin v5,
Theorem 3.11 and proof](https://arxiv.org/html/1212.2015v5). The initial-law
TV still transfers event probability once per pointwise component, and the
finite-plan mean-shift penalty remains. This candidate does not prove the
production block-chain gap, TV, anchor coverage, `C/R`, or score-map receipt;
it does not enter the evidence adapter. The existing two-sided route remains
the replay baseline, while the one-sided tail choice must be included in a
reviewed immutable decision contract before any production use.

Scenario rows: `202` (`planned/valid/failed/abstained = 202/202/0/0`).
DP starting-law rows: `3` (`3/3/0/0`).
Physical score evidence: `0/0/0/0`; `physical_score=null`.

- Diagnostic source SHA-256: `22798c382a870ca859d8e17cdb8f183d29f377b39ff3d3abd81f7ead88069741`.
- Scenario CSV SHA-256: `5cbc0e230b55ae68e13b9bd80db13335fcbba1c0af90436d732e89bd56b734b8`.
- Two-state DP CSV SHA-256: `e249d917e4044fa70dcfbb7d7b31994bf1d309a917d4fb6c6b606453cf2e294a`.
- Figure SHA-256: `e2116d5948bf64629edcd8936a30df4f1e6db4fd9a65a1d3cbcf66a84c2a149f`.

Pion stays `NOT_READY/UNCERTIFIED`; sealed inputs remain closed.
