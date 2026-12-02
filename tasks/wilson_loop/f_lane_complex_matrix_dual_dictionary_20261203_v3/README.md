# F-lane finite complex-rational Gram dictionaries

**Synthetic exact CPU search only. No production Wilson matrices or sealed
inputs were read; `physical_score=null` and F remains
`GROUND_STATE_FORCE_UNCERTIFIED`.**

Integer profiles enumerate 66 support-2 directions (726 candidates) and 386
support-3 directions (4246 candidates). The new half-grid rational profile has
366 support-2 directions (4026 candidates after exact deduplication): each
non-first complex coordinate has real and imaginary parts in
`{-1,-1/2,0,1/2,1}`, while the first nonzero entry is fixed to `1`. Each
direction creates one rank-one `Z_C` and ten `Z_B` variants: zero lambda, or
one kernel-indexed lambda from `{1/4,49/100,4/5}`. Exact signatures remove
duplicates. These are bounded subsets of the complex rational PSD cone, not a
complete dual search.

On a synthetic pure-imaginary cross-channel box, compact, integer support-2/3,
and rational support-2 all find `Phi=-3/16` after two exact checks. The
remaining planned candidates are counted as early-stop unvisited. With cap
`1`, only one candidate is checked and the other `planned-1` are counted as
budget-unvisited; the whole parent cell remains retained.

![Complex rational dictionary margins and candidate denominators](dictionary_search.png)

Text flow: `finite exact Gaussian-rational Gram candidates -> complex
Hermitian/Re-Im parser -> full-cell q proof -> exact pairing upper bound ->
strict negative excludes; dictionary miss or budget stop retains`. All results
are method fixtures. The physical-evidence denominator remains `1/0/0/1`.

A separate exact denominator-5 rank-one witness checks the combined
Bernstein-subdivision path. Its kernel-0 q polynomial is
`4/5*(x-1/2)^2`; on `[1/5,4/5]` the parent minimum Bernstein coefficient is
`-9/125`, so the parent is retained despite `Phi=-3/5`. Exact midpoint children
`[1/5,1/2]` and `[1/2,4/5]` both have minimum coefficient zero and `Phi=-3/5`,
so both are excluded. With `max_cells=1`, both unvisited children remain in the
parent partition. This fixture uses denominator-five coordinates and is not
part of the denominator-two plotted candidate count.

The dictionaries only span the listed finite integer/half-grid rational
directions and sparse single-kernel multipliers. They do not establish completeness, useful
production exclusion power, simultaneous coverage, q/thermal/mixed contamination
bounds, matched `Nt=16/32` force, or a force error budget. The production reader
is unchanged.

For an externally bounded correlated complex entry, the CPU helper
`complex_entry_outer_box_from_vertices` computes the exact axis-aligned Re/Im
hull of rational vertices. The caller must already know that the entire joint
uncertainty set is contained in their convex hull; the helper does not infer
that premise or statistical coverage. Dropping Re/Im correlation widens the
set and can only make a later certificate more conservative.
