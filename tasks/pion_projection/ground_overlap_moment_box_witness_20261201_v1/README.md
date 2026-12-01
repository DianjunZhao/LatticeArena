# Pion centered nonzero moment boxes retain a wide exact-spectrum alias

![Centered moment boxes retain the exact alias pair](centered_box_witness_screen.png)

The exact synthetic moment center is `m0..m3 = 1/1, 15/8, 115/32, 225/32`. For each overlap floor `η ∈ {1/32,17/512,83/1000,84/1000}`, the preceding global moment-cone diagnostic supplies two positive spectra inside the frozen `[0.1,3.0]` mass support: a base spectrum with ground node `3/2`, weight `1/4`, and a low-ground spectrum with node `101/100`, weight `η`. They match all four moments exactly.

This report tests centered closed boxes for six relative radii `0, 1e-12, 1e-8, 1e-4, 1e-2, 1`. The normalized `m0=1` is fixed; each `m1..m3` radius is `r*max(1,|m_j|)`. Since the common exact center is in every such box, both spectra remain feasible for all 24 `(η,r)` cases. This is a set-inclusion proof; increasing box radius cannot remove a point that was already in its center. The table records all cases as planned/valid/failed/abstained=`24/24/0/0`.

The energy separation does not rely on a rounded `acosh` subtraction. A rational Taylor upper bound proves `cosh(0.9)<3/2`, hence the base ground energy exceeds `0.9`; the positive Taylor terms give `cosh(0.15)>101/100`, hence the low witness energy is below `0.15`. Thus the identified-set diameter is **strictly greater than `0.75 a_t m_pi`**, while the selected common-bias width allowance is `2C=0.058 a_t m_pi`. The exact pair alone therefore forces abstention throughout this centered-box stress family.

This does not solve arbitrary off-center production moment boxes or their global endpoints. The radii are sensitivity scenarios, not measured errors or confidence intervals. If an authorized production box does not contain this synthetic center, this witness does not apply; use that actual immutable box in the global Hausdorff feasibility search. No physical anchor, chain dependence, coverage, E-reference bridge, or common-bias receipt is added. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Text flow: `exact shared moment center -> two in-support positive spectra at each η -> centered outward box contains center -> both witnesses remain feasible -> diameter > 0.75 > 2C=.058 -> retain score-set/abstain`.
