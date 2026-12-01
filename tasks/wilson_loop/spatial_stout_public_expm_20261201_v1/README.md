# Public Q0 spatial stout candidate/reference cross-check

**Classification: public selected-configuration CPU implementation check.** The allow-listed reader authenticated the pinned Q0 archive (`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`), then this diagnostic selected two adjacent source time slices `t=10,11`. For each slice it uses the complete `16³` volume and all three spatial directions: **24576 links per step**, not a local patch.

![Candidate/reference agreement on public Q0 bytes](public_q0_expm_crosscheck.png)

The existing `np.roll`/Hermitian-eigensolver candidate is compared after each of **5** full simultaneous stout steps (`rho=0.1`) against the independent nested-coordinate staple implementation using `scipy.linalg.expm`. The per-step maximum link Frobenius and matrix-entry differences remain below `5e-12`; temporal links are bytewise unchanged in both paths. Step planned/valid/failed/abstained=`5/5/0/0`; link-step comparison denominator=`122880/122880/0/0`. The stored input link residual certificate has epsilon upper `3.113436260207e-08`; this is not an exact SU(3) determinant certificate.

Text flow: `pinned public Q0 bytes -> select complete spatial t=10,11 slices -> exact stored-link residual receipt -> roll/eigh stout candidate || coordinate/expm reference -> five per-step comparisons -> stop before ensemble or production inference`.

## What this advances and what stays open

This binds the independent stout formula/exponential cross-check to real public stored links over full spatial volumes, complementing the existing Q0/Q2/Q8 candidate-only stout loop report and the earlier synthetic `2×3×2×2` expm screen. The two time slices are adjacent pieces of a single topology-selected gauge configuration; they are not independent chain samples. This result does not authenticate a production stout exporter/kernel, ordered `N_t=16` configuration IDs, finite-T Creutz coverage/precision, or Lane F's matched-geometry spectrum, thermal/mixed contamination, positive-force reference and force-unit budget. No training, GPU, QUDA, sealed data, or physical score is involved. Keep C/F `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, and `physical_score=null`.

Repository requirements pin SciPy `1.18.1`; this run records runtime `1.18.0`. Reproduce with `python -m tasks.wilson_loop.spatial_stout_public_expm_diagnostic`; output creation is no-clobber.
