# D11 Clenshaw a posteriori residual envelope

This exact-rational CPU fixture derives and checks an a posteriori error bound for the Chebyshev-Clenshaw action. It reads no gauge links, sealed inputs, GPU data or QUDA output. The reported physical score is null.

## Identity

For an exact polynomial p(Z)=sum from k=0 to d of c_k T_k(Z), the recurrence is b_k=2 Z b_(k+1)-b_(k+2)+c_k v, with b_(d+1)=b_(d+2)=0; the output is Z b_1-b_2+c_0 v. Define each stage residual by bhat_k=2 Z bhat_(k+1)-bhat_(k+2)+c_k v+r_k. Recurrence expansion gives the exact error identity p_hat(Z)v-p(Z)v=sum from k=1 to d T_k(Z)r_k+r_out. If Z is Hermitian and ||Z||₂≤1, spectral calculus gives ||T_k(Z)||₂≤1, hence ||output error||₂≤sum_k ||r_k||₂+||r_out||₂.

The helper accepts only nonnegative exact rational upper bounds and sums them as Fractions. In the degree-5 fixture, the exact 2×2 operator has eigenvalues ['1/2', '1/6']. Deliberately injected recurrence residuals and a final output residual give observed exact error norm 0.00032564077; the sum of L1 residual bounds is 0.00137221, 4.21 times larger. The full rational vectors and squared norm are stored in protocol.json; the stage-by-stage transfer identity is checked with exact Fraction arithmetic. A missing stage residual returns abstention. Scenario denominator is 3/2/0/1.

![D11 Clenshaw stage residuals and certified envelope](clenshaw_residual_envelope.png)

The left panel shows the injected per-stage residual bounds. The middle panel compares the exact observed error with their sum. The right panel states the Hermitian-contraction assumption and the missing production receipt. Source hashes are 3/3 and artifact hashes are listed in artifact_hashes.json.

## What remains unproven

The theorem can support a production arithmetic certificate only if each stage supplies an outward upper bound on its Euclidean residual relative to the canonical exact operator and exact coefficients. A production residual must include matrix-free Y/application error, all recurrence additions and scalar coefficient conversion, and input-vector uncertainty. The selected Bernstein root maps Z=2B_i(Y)-I; its Hermitian contraction property depends on a source-bound proof that 0<=Y<=I and exact/equivalent Bernstein block construction. This report tests none of those hardware or source premises: its dimension-2 operator and vectors are rational fixtures, and its residual bounds are exact only for that fixture. D11 and D06 remain NOT_READY/UNCERTIFIED, physical_score=null, sealed inputs closed.
