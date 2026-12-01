# Pion degree-three global moment cone with ground-overlap floor

![Global moment cone and physical-support alias witnesses](moment_cone_global.png)

## Exact point-moment cone

The target moments are `m0..m3 = 1/1, 15/8, 115/32, 225/32`. The frozen mass support is `[0.1,3.0]`; an exact Taylor enclosure proves its `x=cosh(E)` image lies inside the conservative rational envelope `[L,U]=[201/200,101/10]`. This relaxation keeps every physical spectrum and makes the resulting feasible set an outer set.

For candidate ground node `a` and ground atom `w`, subtract `w a^j` from each moment. The degree-three truncated Hausdorff theorem says a residual positive measure on `[a,U]` exists exactly when both localizing matrices are PSD:

```text
A(a) = [[r1-a*r0, r2-a*r1], [r2-a*r1, r3-a*r2]] >= 0
B(a,w) = [[U*r0-r1, U*r1-r2], [U*r1-r2, U*r2-r3]] >= 0
```

The first matrix is independent of `w`, since the removed atom is at `a`. Its determinant is `5a²/64 - 75a/256 + 275/1024`, with roots `(15±sqrt(5))/8`; diagonal constraints select the exact ground-node upper endpoint `a_max=(15-sqrt(5))/8` (outward interval in `summary.json`). For the second matrix,

```text
B(a,w) = B0 - w*(U-a)*(1,a)^T(1,a)
w_max(a) = det(B0) / ((U-a) * [B0_11 - 2a*B0_12 + a²*B0_00])
```

The exact derivative certificate proves `w_max(a)` increases throughout `[L,a_max]`; its minimum is `w_max(L)=1689312500/19593229351`. All tested floors `1/32,17/512,83/1000,84/1000` are below that value. Therefore the **entire relaxed point-moment ground-node interval** `[L,a_max]` is feasible for each tested eta by choosing `w=eta`. The true physical support feasible set is contained in this relaxed interval; the statement is not a claim that every relaxed residual measure obeys the tighter irrational physical upper endpoint.

## Physical-support counterexamples

To show the actual physical-support identified set is still too wide, for each eta we construct a positive spectrum with ground node `x0=101/100` and ground weight exactly eta. A two-node Gaussian quadrature realizes the residual moments. Exact rational square-root intervals enclose both residual nodes and their weights; every node is below `8`, while the lower mass endpoint has `cosh(0.1)>201/200` and `cosh(3)>791/80>8`. Thus these witnesses lie inside the frozen `[0.1,3.0]` mass support.

Each witness shares `m0..m3` exactly with the base spectrum, whose ground node is `3/2` and weight is `1/4`. The ground energies are `0.141303769486` and `0.962423650119 a_t m_pi`, gap `0.821119880634`. The frozen `2C` budget is `0.058`, so this single pair is `14.16` times the budget for every eta in the table. An outward moment box containing the exact center retains both witnesses.

![The lower spectral measure and global overlap-floor threshold](moment_cone_global.png)

Text flow: `exact m0..m3 -> Hausdorff A(a) PSD gives a_max -> B(a,w) rank-one downdate gives w_max(a) -> derivative proves monotonicity -> eta <= w_max(L) -> full relaxed cone interval remains -> in-support Gaussian quadrature witnesses -> diameter witness > 2C -> physical gate ABSTAIN`.

Four eta cases planned/valid/failed/abstained=`4/4/0/0`; physical anchor/score evidence=`1/0/0/1`. The diagnostic uses rational arithmetic and saved toy spectra only. It does not supply a physical eta, sampling coverage, chain-dependence receipt, anchor-to-E-reference bridge, common-bias receipt, or production measurement. Status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed data closed.
