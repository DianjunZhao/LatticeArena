# Continuous-rho exact Bernstein bound

The dynamic program tracks the joint probability of the positive-state count and
the final Markov state. The transition is

`P(X[t+1]=y | X[t]=x) = rho * 1(x=y) + (1-rho) * pi_theta(y)`.

For fixed `theta`, each count-tail probability is a degree `n-1` polynomial in
`rho`. Its Bernstein coefficients are constructed with exact rational
arithmetic on the full interval `[0, 9/10]`. On every subdivision cell,
the polynomial lies between the smallest and largest Bernstein coefficients.
The largest exact midpoint evaluation is a lower bound on the supremum; the
largest leaf coefficient is an upper bound. The reported float endpoints are
rounded outward. A subdivision-budget stop preserves the outer bound and is
reported as `ABSTAIN_SUBDIVISION_BUDGET`.

The diagnostic uses fixed `theta=0.2` and upper-tail thresholds `ceil(n/2)`
for n=8,16,32,64. For n=64, the exact coefficient recursion took
2.306 s on this CPU run and used
10 subdivisions at tolerance `1e-4`. The
201-point scan is plotted only as a numeric cross-check; it is not the
continuum proof.

![Exact Bernstein bounds and dense rho scans](continuous_rho_supremum_bounds.png)

This supplies a continuous-rho supremum primitive for a fixed theta. It does
not yet integrate certified nuisance suprema into inversion of both theta
confidence endpoints, and it does not establish the physical chain's Markov
law or dependence interval. Pion remains `NOT_READY/UNCERTIFIED`,
`physical_score=null`, sealed inputs closed.
