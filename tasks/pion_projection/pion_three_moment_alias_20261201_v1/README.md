# Exact positive-spectrum alias through the third moment

![Two different ground nodes with identical moments through degree three](three_moment_ground_alias.png)

The base spectrum has nodes `3/2, 7/4, 2/1, 9/4` with weights `1/4` each. The alternative adds a lower node `5/4` with weight `1/32` and changes the old weights to `1/8, 7/16, 1/8, 9/32`. Every weight remains strictly positive and both weight sums equal one.

For nodes `3/2, 7/4, 2, 9/4`, the Lagrange evaluation coefficients at `5/4` are `(4,-6,4,-1)`. Thus, for every polynomial `q` of degree at most three, `q(5/4)=4q(3/2)-6q(7/4)+4q(2)-q(9/4)`. Adding mass `e=1/32` at `5/4` and subtracting `e` times those coefficients from the old weights preserves `m0,m1,m2,m3` exactly.

|Moment|Base|Alternative|
|---|---:|---:|
|`m0`|`1/1`|`1/1`|
|`m1`|`15/8`|`15/8`|
|`m2`|`115/32`|`115/32`|
|`m3`|`225/32`|`225/32`|

Despite this exact equality, the smallest support node changes from `3/2` to `5/4`, so the ground energies differ by `0.269276469559`. This shows that adding only the symmetric third moment does not identify the ground node over arbitrary positive spectra. It does **not** prove an alias of every original folded-time feature; the full feature vector and its error boxes need a separate feasibility analysis.

Synthetic spectra P/V/F/A=`2/2/0/0`; physical anchor inputs=`1/0/0/1`. No raw Pion data were read. The report is a deterministic identifiability counterexample, not a statistical coverage or production result. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Next CPU method step: add an explicit lower bound on ground-state weight to the residual moment feasible set and compute which overlap floor excludes this witness. Compare the resulting identified mass set with the frozen `C/R` budget and the `N=4000` midpoint release threshold. Do not treat a toy overlap floor as a production receipt; real anchor coverage, positive-spectrum/tail assumptions and the independent E-reference bridge are still required.
