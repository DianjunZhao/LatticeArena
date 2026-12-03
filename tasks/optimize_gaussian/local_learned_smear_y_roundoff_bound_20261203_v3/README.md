# Conditional complex128 Y callback roundoff envelope

![Conditional Y roundoff envelope and falsification checks](roundoff_envelope.png)

This report turns the source-level Y action into an explicit operation-count model. For each real component of a 3-term complex 3×3 dot product, six real products and five add/subtract operations give a conservative `gamma_11` relative term plus eleven half-min-subnormal absolute terms. The SU(3) coefficients are bounded by `3/4`; stored link conversion error is included through the maximum per-site Frobenius distance from the exact rational link. Six stencil additions, coefficient products, `5I`, and division by 12 are propagated separately. The returned form is `||fl(Yx)-Yx||₂ <= alpha ||x||₂ + beta` for any input satisfying the finite-intermediate condition in `summary.json`.

For the fixed `4^3` volume and one RHS, `alpha=1.729353191605156841319345246890721703529512240780937298234600195786579868477723852088030950513685975E-15` and `beta=3.529775467603237089300001753580959793684233760243841457191810200884242259246075771252554037975702542E-322`. The exact-source spectral argument is `Y=(6I+Σ_d[A_dT_d+T_d†A_d])/12` with unitary links and `0<=A_d<=3/4`; hence `spec(Y) subset [1/8,7/8]`, `spec(U=4Y(I-Y)) subset [7/16,1]`, and `||G||<=29/20`. The algebraic operator bounds give `||K||<=25/32`, `||P||<=1/1`, and `||G²PG²||<=707281/160000`.

The same affine Y-callback error was propagated through the frozen degree-4 Bernstein `Q4`, local `P`, and `G²PG²` exact maps, yielding callback-only `alpha=4.369046094364996478841844041343649313800873654988223723400656374845457755427086681686931345472600181E-13`, `beta=7.206528346548122048205021730654628285360000360606899053271508277176942080863025781676957759574499215E-319`. This propagation isolates Y callback errors; the floating-point coefficient multiplies, Clenshaw axpys, P accumulation and G arithmetic are treated as exact. It therefore is not a total runtime error bound and is not compared directly with `r_star`.

The left panel plots exact-Fraction observed residual upper bounds divided by the conditional Y envelope for random and phase-aligned RHS vectors across five power-of-two scales. The right panel separates the linear norm term from the absolute underflow allowance. These are falsification checks; passing all cases does not prove the conditional operation model.

Falsification denominator: `25/25/0/0` planned/within-bound/failed/abstained; maximum observed/bound ratio `0.0394953`. Full vectors, exponents, exact residual upper and conditional bound are in `checks.csv` and `summary.json`.

Text flow: `rational SU(3) source + dyadic coefficient range -> spectral [1/8,7/8] -> explicit gamma_11 complex dot bound -> link-storage perturbation + coefficient/stencil/5I and two-rounding /12 allowance -> exact outward square-root brackets -> relative alpha and subnormal beta -> exact-map-only propagation through the executed Y(Yx) Q4/P/G²PG² path -> random and worst-phase falsification -> runtime-contract ABSTAIN`.

A one-component native NumPy control shows why the /12 term is budgeted at two real roundings: `complex128 / 12.` differs from direct exact rational division by about `1.1373 u` for one normal input. The two-rounding allowance is still a conditional model; it does not certify another NumPy dispatch, BLAS, GPU, or compiler path.

The active NumPy/BLAS configuration is recorded but does not freeze a guaranteed dot reduction order, FMA policy, threading behavior, or deployed library. The CPU conditional envelope remains useful as a falsifiable model, while `runtime_uniform_receipt=false`, physical status stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and GPU/MPI plus risk-sensitivity certification remain open.
