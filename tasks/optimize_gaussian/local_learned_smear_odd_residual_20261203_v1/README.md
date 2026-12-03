# Odd-root Clenshaw residual composition

For the shared odd-root factorization, U=4Y(I-Y) and Z=2U-I. If a hashed
external receipt proves that Y is Hermitian with spectrum in [0,1], then U and
Z are Hermitian contractions. For a vector x, let the first computed Y action
have residual norm at most e1 and the second sequential Y action have residual
at most e2. Exact propagation through U and Z gives

||Zhat x - Zx|| <= 16 e1 + 8 e2 + 2 eU + eZ,

where eU and eZ are outward bounds on the arithmetic forming U and Z after
the Y actions. At each Clenshaw recurrence stage, this Z-action contribution
is multiplied by two and added to separate residuals for scaling, subtraction,
coefficient product, and addition. The final combination uses the Z-action
bound once. An input-vector error is separately multiplied by an exact upper
bound on the coefficient L1 norm.

This report uses an exact diagonal Y fixture with spectrum [1/4,1/2] and
synthetic rational residual bounds. The hashes bind fixture descriptions only.
The result is an arithmetic composition rule, not a runtime error measurement:
no canonical lattice stencil, GPU operation, source layout, or production
outward residual receipt is included. D11 remains NOT_READY/UNCERTIFIED.

![Composed odd-root Clenshaw residual bounds](odd_factorization_residual_composition.png)
