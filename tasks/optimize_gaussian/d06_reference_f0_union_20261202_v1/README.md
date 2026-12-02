# D06 periodic PP mass-subinterval union diagnostic

**Classification:** synthetic geometric outer-box diagnostic only. `physical_score=null`; no candidate-blind reference bytes, sealed data, GPU, or production score was read.

![Mass-union contrast and box-width diagnostics](mass_union_enclosure.png)

For positive mass `m` and `0<t<Nt`, the periodic PP shape `exp(-m t)+exp(-m(Nt-t))` decreases with `m`, so each mass subinterval maps to a per-time scale interval. Multiplying by the declared positive discrepancy intervals gives an outer product box for that subinterval. A finite union of these boxes covers the curve plus discrepancy. The reducer runs the existing exact shared-reference `Fraction` envelope in every box and takes the minimum across boxes. Since this union is a superset of the correlated curve, the minimum is a conservative lower bound. Refining the mass partition can shrink the box cover while keeping the union.

Text flow: `synthetic candidate-blind mass interval [0.1,0.3] -> PP profile and multiplicative discrepancy -> 1/2/4/8/16/32 subinterval boxes -> exact shared-f0 robust contrast per box -> minimum over union -> compare with one coarse product-hull box`.

The current plot uses six synthetic paired rows with `q` generated from seed 313. It shows how a mass-curve union cover can recover some of the conservatism of one four-time product hull. This is not empirical calibration. `math.exp` plus one `nextafter` step is not a rigorous libm enclosure; no coverage, model-validity, or independent-chain claim is made. The helper is not wired into the immutable source reader or D06 pass gate. Keep the task `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Reproduce with `python tasks/optimize_gaussian/d06_reference_f0_union_diagnostic.py`.
