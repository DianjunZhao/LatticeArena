# D11 exact-rational expanded-spectrum guard

This CPU diagnostic checks the scalar proof chain from an **assumed** worst-link residual cap to an outward enclosure for the spatial spectrum, degree-4 Bernstein response, and Gaussian sandwich norm. Each supplied epsilon is interpreted as its exact binary64 dyadic value; square roots are enclosed by integer-square-root bounds on a 192-bit dyadic grid, and all later arithmetic uses exact `Fraction` operations. Decimal endpoints in the report are rounded outward by exact comparison against their represented dyadic values.

For every spatial link assume `||U†U-I||₂ ≤ ε`. Then `||U||₂ ≤ s=sqrt(1+ε)`. With `d=(s-1)/2`, the three-direction hopping operator obeys `spec(H)⊂[-12(1+d),12d]`, hence `y=I+H/12∈[-d,1+d]`. For monotone degree-4 Bernstein controls `0≤b₀≤…≤b₄=1`,

```text
|P₄′(y)| ≤ 4(1-b₀)(1+2d)³
c = 4d(1+2d)³
b₀ ≥ c/(1+c)  =>  0 ≤ P₄(y) ≤ 1+c(1-b₀)
Gα(y)=1-6α+12αy
||Gα² P₄(H) Gα²|| ≤ max(|Gα(-d)|,|Gα(1+d)|)⁴ [1+c(1-b₀)]
```

The plot shows the expanded `y` interval, required `b₀` floor, and sandwich norm upper bound for six assumed epsilon values. The included code compares these rational enclosures with the existing float64 design helper. This certificate closes only the scalar arithmetic propagation under the stated epsilon assumption. It does **not** show that any production link satisfies epsilon, does not impose `det(U)=1`, and does not bound rounding in the applied `H` or Clenshaw recurrence. Physical evidence remains `1/0/0/1`, `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_spectral_fraction_diagnostic`.

![Expanded spectrum, coefficient floor, and sandwich bound](spectral_fraction_certificate.png)
