# D11 full-slice Bernstein / Chebyshev cross-check

**Evidence class: public-data CPU arithmetic development.** The allow-listed reader authenticated LATTICE2025 Q0 bytes (`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`); this check uses every spatial link in the complete `16³` slice at `t=10`. The selected object is one topology-labelled quenched gauge-only configuration, not an Optimize RunSpec source.

![Direct Bernstein and Chebyshev cross-check](bernstein_crosscheck.png)

The exact sparse `X=Σ(Tᵢ+Tᵢ†)/6` has dimension `12288` and `221184` entries. With stored binary64 controls `[0.2, 0.4, 0.6, 0.8, 1.0]`, the direct Bernstein coordinate is `Y=(I+X)/2`; exact de Casteljau uses `pᵢ ← pᵢ + (I+X)(pᵢ₊₁−pᵢ)/2`. Its `10` exact sparse vector updates produce a filter output exactly equal, component by component, to the exact rational Chebyshev transform. Applying two exact `G=I+0.6X` steps on both sides preserves the equality.

The fresh binary64 `G²P₄G²` CPU result differs from the exact direct Bernstein target by norm at most `4.720540439162e-14`. This equals the earlier exact-dyadic squared-error receipt, and is below its propagated bound `2.367351575535e-13`. The figure places the exact zero on a plotting floor solely to display it beside nonzero quantities; `crosscheck.csv` and `summary.json` retain the exact fractions.

Text flow: `pinned Q0 bytes -> full-slice exact sparse X -> direct exact Bernstein de Casteljau -> exact Chebyshev coefficient path -> componentwise equality -> fresh CPU sandwich error checked against existing bound`.

## Limits

This check independently validates the control-point basis conversion and polynomial evaluation for one source slice and one deterministic RHS. It does not establish determinant-one SU(3), source authorization, GPU/MPI equivalence, a physical risk sample, trained-W performance, or solver/runtime cost. D04/D06 production gates remain open; Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data remain closed.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_fullslice_bernstein_diagnostic`; output creation is no-clobber.
