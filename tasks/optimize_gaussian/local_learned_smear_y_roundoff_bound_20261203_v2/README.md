# Conditional complex128 Y callback roundoff envelope

![Conditional Y roundoff envelope and falsification checks](roundoff_envelope.png)

This report turns the source-level Y action into an explicit operation-count model. For each real component of a 3-term complex 3×3 dot product, six real products and five add/subtract operations give a conservative `gamma_11` relative term plus eleven half-min-subnormal absolute terms. The SU(3) coefficients are bounded by `3/4`; stored link conversion error is included through the maximum per-site Frobenius distance from the exact rational link. Six stencil additions, coefficient products, `5I`, and division by 12 are propagated separately. The returned form is `||fl(Yx)-Yx||₂ <= alpha ||x||₂ + beta` for any input satisfying the finite-intermediate condition in `summary.json`.

For the fixed `4^3` volume and one RHS, `alpha=1.632208676950455473605919750165344242836254822073370207724841854398375649876833818412270093695970903E-15` and `beta=3.045691974903364899565123869003516923419827074213475581595884208520754719296119087086568657840416702E-322`. The exact-source spectral argument is `Y=(6I+Σ_d[A_dT_d+T_d†A_d])/12` with unitary links and `0<=A_d<=3/4`; hence `spec(Y) subset [1/8,7/8]`, `spec(U=4Y(I-Y)) subset [7/16,1]`, and `||G||<=29/20`. The algebraic operator bounds give `||K||<=49/32`, `||P||<=6305/2048`, and `||G²PG²||<=891881341/65536000`.

The same affine Y-callback error was propagated through the frozen degree-4 Bernstein `Q4`, local `P`, and `G²PG²` exact maps, yielding callback-only `alpha=5.328961677538085618077065805146591078964681087694925110284832863827341441953161036700510937760025934E-13`, `beta=5.815491298173375307013863790114031445862302026609693836651220346233943123149051449174481022969794564E-319`. This propagation isolates Y callback errors; the floating-point coefficient multiplies, Clenshaw axpys, P accumulation and G arithmetic are treated as exact. It therefore is not a total runtime error bound and is not compared directly with `r_star`.

The left panel plots exact-Fraction observed residual upper bounds divided by the conditional Y envelope for random and phase-aligned RHS vectors across five power-of-two scales. The right panel separates the linear norm term from the absolute underflow allowance. These are falsification checks; passing all cases does not prove the conditional operation model.

Falsification denominator: `25/25/0/0` planned/within-bound/failed/abstained; maximum observed/bound ratio `0.041846`. Full vectors, exponents, exact residual upper and conditional bound are in `checks.csv` and `summary.json`.

Text flow: `rational SU(3) source + dyadic coefficient range -> spectral [1/8,7/8] -> explicit gamma_11 complex dot bound -> link-storage perturbation + coefficient/stencil/5I/division propagation -> relative alpha and subnormal beta -> exact-map-only propagation through Q4/P/G²PG² -> random and worst-phase falsification -> runtime-contract ABSTAIN`.

The active NumPy/BLAS configuration is recorded but does not freeze a guaranteed dot reduction order, FMA policy, threading behavior, or deployed library. The CPU conditional envelope remains useful as a falsifiable model, while `runtime_uniform_receipt=false`, physical status stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and GPU/MPI plus risk-sensitivity certification remain open.
