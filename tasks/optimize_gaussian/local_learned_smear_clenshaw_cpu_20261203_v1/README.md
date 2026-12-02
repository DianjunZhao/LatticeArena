# D11 Chebyshev-Clenshaw evaluator diagnostic

**Synthetic CPU mechanism evidence only. No production links, sealed inputs, GPU/QUDA, learned fit, or held-out physical objective were used. `physical_score=null`; D11 remains uncertified.**

The degree-`d` Bernstein polynomial uses rational downward-rounded controls
`floor(10^24 sqrt(k/d))/10^24`. Exact `Fraction` arithmetic converts that same
polynomial to the Chebyshev basis `sum c_k T_k(2x-1)`. Its exact polynomial still
satisfies `0 <= p(x) <= sqrt(x)` and preserves both endpoints. Chebyshev
Clenshaw evaluates one `p(B_i(Y)) v` in `d` applications of `B_i`; each block
application uses four `Y` actions. The ten root actions in one `P` vector
therefore cost `40 d` `Y` applications, compared with `20 d(d+1)` for de
Casteljau.

The figure and table compare both methods on the same deterministic synthetic
`2^3` SU(3) link fixture. The left panel reports measured operator error against
the dense exact-square-root target and the exact-polynomial bound; the right
panel shows the linear versus quadratic action count. At degree 64, Clenshaw
uses 2,560 versus 83,200 `Y` applications (32.5x fewer). The Chebyshev
coefficient L1 norm is recorded as a conditioning diagnostic.

![Clenshaw error and action-count diagnostic](clenshaw_error_cost.png)

This establishes an O(d) CPU evaluator candidate and an independent comparison
against the dense square-root target, not a production arithmetic certificate.
The exact rational polynomial has the Bernstein under-approximation proof, but the binary64
coefficient conversion and Clenshaw/Y recurrence have no outward runtime
enclosure; observed positivity and contraction on this toy do not prove them
for every input. The dense CPU timing is not a GPU/stencil benchmark. Full
planned/valid/failed/abstained denominator is recorded in `summary.json`;
production physical-evidence denominator remains `1/0/0/1`.

Text flow: `same synthetic links -> exact rational Bernstein controls -> exact
power/Chebyshev transform -> O(d) Clenshaw operator action -> compare dense
sqrt and de Casteljau outputs -> plot error and action count -> retain runtime
rounding, held-out learning, same-budget SLSQP/Chebyshev comparison, and
production authorization gates`.
