# D11 degree-four root comparison on one canonical matrix-free Y

**Result:** under identical degree-4 root work (8 Y calls per RHS), the exact Bernstein lower polynomial has a strictly smaller continuous scalar gap than the fixed Neumann polynomial. This is a root-approximation result, not a learned-smear or physical-risk winner.

The CPU operator is the existing periodic stencil `tasks/optimize_gaussian/kernels.py::apply_kernel` with three identity-link directions and unit directional coefficients. Its output is `K=I+Σ(Tᵢ+Tᵢ†)`, and the tested operator is `Y=(K+5I)/12 = I/2+Σ(Tᵢ+Tᵢ†)/12`. For periodic identity links, the exact Fourier symbol is `Y(k)=1/2+[cos(k_z)+cos(k_y)+cos(k_x)]/6`; hence `spec(Y)⊂[0,1]` and `U=4Y(I−Y)∈[0,1]`. A 12³ volume includes a mode near the continuous worst-gap region. The RHS shape is `(12, 12, 12, 3, 2)` (`complex128`, batch 2).

The fixed Neumann polynomial is `Q₄(U)=UΣⱼ₌₀³[(I−U)/2]ʲ=(15U−11U²+5U³−U⁴)/8`. The competing Bernstein polynomial uses the repository's exact rational downward-rounded controls. Both are applied through the same `apply_y`; each root action uses exactly 8 Y applications. CPU walltimes and two-RHS FFT residuals are in `summary.json`; walltimes are a local microbenchmark only.

## Strict continuous-domain scalar comparison

For each exact rational polynomial `p`, this report evaluates `F(t)=t−p(t²)` on an exact `Fraction` grid with 1000 intervals. Bernstein controls also give exact bounds on `||p′||` and `||p″||`, and thus `|F″|≤28`; the chord interpolation remainder bounds the global maximum by `max_grid(F)+28/(8N²)`. Exact lower and upper endpoints are in `summary.json`. They are separated: Bernstein upper `0.133660579278` < Neumann lower `0.141984589501`. The chart plots the continuous gap functions and certified global-max enclosures.

![Same-stencil degree-four root comparison](same_y_root_comparison.png)

Text flow: `exact identity links -> canonical apply_kernel -> common Y callback -> Q4 Neumann and degree-4 Bernstein/Clenshaw with 8 Y calls each -> exact scalar global-gap enclosures + finite-volume Fourier spectrum -> two-RHS FFT residual and CPU timing -> stop before full-smear / physical inference`.

The gap enclosure only ranks the exact root polynomials. It does not imply `p(U) K p(U) ⪯ sqrt(U) K sqrt(U)` when local controls do not commute with Y; the appropriate error statement is a norm bound such as `||p K p − S K S||≤2||p−S||` under `0≤K≤I`. The FFT residual is measured for this batch and is not an all-RHS floating-point operator bound. Runtime positivity, the local `D_i` sandwich, accumulated `P`, the outer `G²`, GPU timing, trained-W/SLSQP comparison, and bounded block-risk remain open. Keep Optimize `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.
