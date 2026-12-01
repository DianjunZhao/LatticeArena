# D11 exact matrix-free Clenshaw audit on a Q0-derived patch

**CPU arithmetic development only.** The source is the pinned, allow-listed LATTICE2025 Q0 tensor (configuration 282, Q=0), not a task-authorized Optimize ensemble. The diagnostic takes the 2×2×2 spatial patch at source `(x,y,z,t)=(2, 13, 11, 10)` and uses it as its own periodic lattice. That local wrap means it is a real-byte arithmetic fixture, not the actual full-lattice operator restriction.

![Exact matrix-free Clenshaw error and bound](matrix_free_clenshaw_error.png)

The patch contains 24 stored spatial links. Their components are interpreted as exact binary64 dyadic values; the worst-link spectral residual upper bound is `3.113436260207e-08`. This is below the consumer cap `1.0e-07`, passed explicitly to the CPU link validator. A deterministic complex field (seed `20261202`) is filtered with degree-4 controls `[0.2, 0.4, 0.6, 0.8, 1.0]`. The exact rational matrix assembled from the same stored links is Hermitian; the instrumented CPU recurrence matches the existing helper output exactly, and its exact-dyadic error identity and propagated norm bound both verify. The exact output-difference norm upper is `4.532476e-16` and the recurrence-plus-coefficient bound is `1.672854e-15`.

Text flow: `pinned Q0 source hash -> select 24 link bytes around the known worst-link location -> exact stored-link residual receipt -> explicit CPU residual cap -> matrix-free NumPy Clenshaw -> exact Fraction error identity + norm enclosure -> stop before full-lattice/production claim`.

## Boundary and next work

This advances the matrix-free arithmetic exercise from hand-built SU(3) fixtures to a patch of actual public stored link values. It does **not** certify the original `16^3` operator: the selected patch uses local periodic wrapping, and its values are not an ordered sample. The source is topology-selected `Nt=32` gauge-only data, not a production D11 RunSpec. The diagnostic also excludes both outer `G^2` applications, GPU/MPI backend differences, independent SU(3)/source authorization review, and the same-budget trainable-W/SLSQP/degree-4 comparison. `physical_score=null`; Optimize remains `NOT_READY/UNCERTIFIED`; sealed inputs remain closed.

Next, bind the complete permitted source snapshot and ordered production link IDs; do not extrapolate this 24-link receipt to other sites. Then extend exact residual propagation to the full matrix-free source under its actual boundary contract and include pre/post `G^2` errors before any three-arm comparison. Reproduce with `python -m tasks.optimize_gaussian.d11_public_subset_matrix_free_diagnostic`; the output path is no-clobber.
