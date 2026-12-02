# F-lane finite complex-rational Gram dictionaries

**Synthetic exact CPU search only. No production Wilson matrices or sealed
inputs were read; `physical_score=null` and F remains
`GROUND_STATE_FORCE_UNCERTIFIED`.**

Two expanded profiles enumerate 66 directions with support at most two (726
candidates) and 386 directions with support at most three (4246 candidates).
Directions are six-dimensional Gaussian-integer vectors with entries in
`{0,1,-1,i,-i}`; the first nonzero component is fixed to `1`, removing the
global phase redundancy. Each direction creates one rank-one `Z_C` and ten
`Z_B` variants: zero lambda, or one kernel-indexed lambda from
`{1/4,49/100,4/5}`. Exact signatures remove duplicates. These are bounded
subsets of the complex rational PSD cone, not a complete dual search.

On a synthetic pure-imaginary cross-channel box, the compact, 726-candidate,
and 4246-candidate profiles all find `Phi=-3/16` after two exact checks. The
remaining planned candidates are counted as early-stop unvisited. With cap
`1`, only the first support-3 candidate is checked and the other 4245 are
counted as budget-unvisited; the whole parent cell remains retained.

![Complex rational dictionary margins and candidate denominators](dictionary_search.png)

Text flow: `finite exact Gaussian-rational Gram candidates -> complex
Hermitian/Re-Im parser -> full-cell q proof -> exact pairing upper bound ->
strict negative excludes; dictionary miss or budget stop retains`. All results
are method fixtures. The physical-evidence denominator remains `1/0/0/1`.

The dictionaries only span support-two or support-three Gaussian integer
vectors and sparse single-kernel multipliers. They do not establish completeness, useful
production exclusion power, simultaneous coverage, q/thermal/mixed contamination
bounds, matched `Nt=16/32` force, or a force error budget. The production reader
is unchanged.
