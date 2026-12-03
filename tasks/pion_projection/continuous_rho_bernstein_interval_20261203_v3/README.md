# Continuous-rho Bernstein confidence interval

For a stationary refresh chain

P(X[t+1]=y | X[t]=x) = rho * 1(x=y) + (1-rho) * pi_theta(y),

the count K of positive blocks is stochastically increasing in theta. At each
candidate theta, the implementation computes certified bounds on both
inclusive tail suprema over the full rho interval (Fraction(0, 1), Fraction(9, 10)). The upper
tail gives the lower confidence endpoint and the lower tail gives the upper
endpoint. Exact rational theta bisection retains the below-target side of each
root bracket; conversion to floats is directed outward. If a rho sign or root
budget remains unresolved, the routine returns the full [-1,1] interval.

The exact-law diagnostic spans n=(6, 8, 12), true theta (Fraction(-1, 2), Fraction(0, 1), Fraction(1, 2)), and
true rho (Fraction(0, 1), Fraction(9, 20), Fraction(9, 10)), with alpha=1/5. All K values were
resolved across these scenarios.
Exact path enumeration coverage is compared with 1-alpha=0.80.

The right panel is a solver-budget selection negative control. It compares
unconditional coverage with coverage conditional on a non-abstain status in
an exact n=2 case. Full-domain abstentions preserve the unconditional
guarantee, while solver success depends on the observed count and can have
zero conditional coverage. This is a reporting boundary, not a failure of the
unconditional interval theorem.

The theorem covers the whole procedure, including full-domain abstention. It
does not imply nominal coverage conditional on the solver returning a
non-abstaining interval; abstentions remain in the denominator. It assumes the
true rho is in the declared interval and that blocks follow this stationary
two-state model. No PP/A4P blocks or sealed data are read; physical_score is
null and Pion remains NOT_READY/UNCERTIFIED.

![Exact finite-sample coverage and interval width](continuous_rho_interval_coverage.png)
