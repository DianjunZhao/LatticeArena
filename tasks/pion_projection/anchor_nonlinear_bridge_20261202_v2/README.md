# Pion anchor nonlinear bridge: synthetic formula diagnostic

**Classification:** two-state synthetic formula check only. No Pion configuration, anchor/reference bytes, sealed split, GPU or QUDA input was read. `physical_score=null`.

## Frozen map and decomposition

For each same-state folded PP row, define `u=C_fold(4)`, `v=(C_fold(3)+C_fold(5))/2`, and `r=v/u`. The ensemble-map ratio is `s=E[v]/E[u]`, while the scalar-map mean uses `E[acosh(r)]`. Positive `u` makes `s` a `u`-weighted mean of `r`.

With `g(r)=acosh(r)`, the local decomposition is `E[g(r)]-g(s)=h+remainder`, where `h=g'(s)(E[r]-s)` and the negative remainder is enclosed by `-J <= remainder <= 0`. This toy uses its declared `r` support `[1.2,2.0]` to bound curvature; the production default remains the much wider map support `[cosh(0.1),cosh(3)]`. A narrower interval is usable only if an external receipt covers all planned states; sample extrema do not establish it. Adding an assumed spectral interval `[0,S]` and symmetric target-alignment bound `[-D,D]` gives the displayed total interval.

![Denominator weighting, Jensen enclosure, and total conditional bias intervals](bias_decomposition.png)

## Numerical cases and denominator

The same two `r` values (1.2 and 2.0) are paired with equal, low-r-heavy and high-r-heavy positive denominators. The equal case has `h=0`; swapping denominator weights reverses the sign of `h`. In the left panel, the red marker is the exact nonlinear difference, the blue interval is the reducer's enclosure, and the green diamond marks `h`. In the right panel, the red marker is the total-bias center under `S=0.005,D=0`; the purple interval uses explicitly assumed `S=[0,0.01]` and `D=0.005` only to illustrate the `C/R=0.01` gate.

Each of the three toy scenarios has planned/valid/failed/abstained=`2/2/0/0`; total synthetic denominator=`6/6/0/0`. Physical anchor/reference denominator=`0/0/0/0`; the reference gate remains `1/0/0/1`.

## Data flow and limitations

```text
same captured PP state rows -> u,v -> r=v/u and r^2 -> simultaneous four-mean box
 -> weighted-ratio interval s -> h and Jensen remainder interval [-J,0]
 -> add separately covered spectral and target-alignment bounds -> C_U/R check
 -> retain planned/failed denominators; any unsupported row or receipt abstains
```

The synthetic cases check the algebra and weight-sign behavior. The bridge now propagates each supplied binary64 mean-box endpoint through 100-digit Decimal floor/ceiling operations, encloses square roots by adjacent Decimal values, and rounds the final binary64 endpoints outward. This does not verify that the upstream Markov mean box itself is a fully outward arithmetic certificate. It also does not verify finite support for `u,v`, a Markov pseudo-gap, burn-in/TV, joint coverage, positive-spectrum identification, spectral bias `S`, target alignment `D`, or independence from the score chain. The real snapshot wrapper therefore records support/chain authentication as false and cannot emit a certified score.

Current state remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Production closure still needs a permitted same-source anchor snapshot, independently justified `u,v` support or tail receipt, chain receipts, joint four-moment coverage, positive-spectrum/overlap evidence, and an independent E-reference/target-alignment bridge.

## Reproduction

```bash
python tasks/pion_projection/anchor_nonlinear_bridge_diagnostic.py
python -m pytest -q tests/test_pion_anchor_nonlinear_bridge.py --tb=short
```
