# F-lane complex q-PSD subdivision: synthetic CPU diagnostic

**Exact synthetic rational fixture only. No production Wilson data or sealed
inputs were read; `physical_score=null`, and F remains
`GROUND_STATE_FORCE_UNCERTIFIED`.**

The fixed witness has `V† Z_B V = (x-1/2)^2 E11` on `[1/5,4/5]`. The parent
Bernstein sufficient proof has minimum coefficient `-9/100`, so the unsplit
checker retains it even though the polynomial is nonnegative. Exact midpoint
subdivision creates `[1/5,1/2]` and `[1/2,4/5]`; each child has nonnegative
Bernstein coefficients. For the synthetic moment box the exact dual pairing is
`phi=-1` on both cells, so the subdivided checker excludes both. This shows the
subdivision can recover a proof missed by the parent Bernstein hull.

The cap control evaluates only the parent (`max_cells=1`), splits it, then
retains both unvisited children. The depth control (`max_depth=0`) retains the
whole parent. The routine requires a strict negative pairing on every excluded
cell; zero margins and cells with insufficient q-PSD proof remain retained.

![Exact midpoint subdivision cells and stopping counts](subdivision_cells.png)

Text flow: `parent Bernstein minimum < 0 -> exact midpoint split -> child q PSD
proof + strict phi < 0 -> exclude each child; any unvisited or unproved child
remains in the output partition`. Source/artifact hashes and exact cell bounds
are included in the report directory.

This prototype uses deterministic midpoint splitting only. It has not been
connected to the production reader and gives no evidence about the width or
coverage of real Wilson matrix boxes, omitted-spectrum/thermal/mixed bounds,
matched `Nt=16/32` force, or its error budget.
