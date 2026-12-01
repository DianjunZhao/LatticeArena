# Wilson C finite-precision support screen

![Conditional path-error sensitivity](c_lane_finite_precision_support.png)

## Purpose and evidence class

This is a conditional formula/CPU sensitivity screen. It reads no gauge files,
loop measurements, production manifests, or sealed inputs. The grid values are
assumed bounds, not measured residuals. The report demonstrates how a valid
uniform bound would propagate; it does not provide such a production bound.

For a nonsingular factor `M`, let `P` be its right polar unitary factor. If
`||M†M-I||₂ ≤ ε < 1`, and the principal phase satisfies
`|arg det(M)| ≤ θ ≤ π`, then

```text
Q = exp(-i arg(det M)/3) P ∈ SU(3)
d = ε/(1 + sqrt(1-ε)) + 2 sin(θ/6)
||M-Q||₂ ≤ d.
```

The first term bounds the singular-value displacement from the polar unitary;
the second corrects its determinant phase. The same bound holds for `M†`.
For a path with factor bounds `d_i`, sequential replacement gives

```text
|| product(M_i) - product(Q_i) ||₂
    ≤ product(1+d_i) - 1.
```

The selected Creutz corners have `(R,T)` path lengths
`W25:14, W26:16, W35:16, W36:18`. For each corner, the normalized real trace
of the comparison SU(3) product has sharp support `[-1/2, 1]`; therefore the
computed exact-arithmetic product has conditional support
`[-1/2-η, 1+η]`. Add a separately outward-bounded product/trace/normalization
arithmetic error to `η`. This is not a source-derived interval.

## Scenario values

The table shows the longest selected rectangle `W36` (18 factors). The
`θ=π` row is a phase-only negative control: a Gram-defect bound alone cannot
enforce SU(3) support. In particular, a unitary matrix can have zero Gram
defect while its determinant phase is nonzero.

| Assumed `ε` | Assumed `θ` (rad) | Per-factor `d` | `η` for W36 | Conditional support |
|---:|---:|---:|---:|---:|
| `0` | `0` | `0` | `0` | `[-0.5, 1]` |
| `1e-12` | `0` | `5e-13` | `9e-12` | `[-0.5, 1]` |
| `1e-06` | `1e-06` | `8.33333458e-07` | `1.50001085e-05` | `[-0.500015, 1.000015]` |
| `0.001` | `0.001` | `0.000833458394` | `0.0151090069` | `[-0.515109007, 1.01510901]` |
| `0` | `3.14159265` | `1` | `262143` | `[-262143.5, 262144]` |

The full grid contains 196 scenario/corner rows with
`planned/valid/failed/abstained = 196/196/0/0`.

## How this could attach to the C lane

```text
uniform per-factor Gram + determinant-phase receipts
  -> polar-to-SU(3) path bound for each of four rectangles
  -> add product/trace arithmetic bound
  -> either widen computed-loop support for an optional Markov route,
     or expand an already-covered computed-mean box by ±η for the canonical loop
  -> require every expanded lower mean > 0
  -> propagate the signed four-log Creutz ratio and check the frozen 0.02 target
```

Expanding a covered mean box by a deterministic `±η` preserves the same
coverage event and requires no new alpha or TV payment. The frozen paired MBB
remains the selected C route and still needs its independent coverage receipt.
Do not intersect or choose the narrower of independently generated intervals
without a prespecified joint coverage ledger.

The polar comparison is to the constructed `Q_i`, not automatically to the
canonical spatial-stout output. A wrong but exactly unitary kernel can have
`η=0` under this comparison and still compute the wrong observable. To target
the canonical estimator, bind a pointwise error certificate to the exact
source bytes and reviewed stout implementation, or prove a composed error from
the canonical factor to `Q_i`. Uniform bounds must cover the full production
measurement rule, including temporal and post-stout factors; the maximum seen
in a few public configurations is not a uniform bound.

## Denominators and hashes

- External measurements read: `0`.
- Physical link/loop receipts: `planned/valid/failed/abstained = 1/0/0/1`.
- Formula scenarios: `planned/valid/failed/abstained = 196/196/0/0`.
- Independent coverage or physical truth supplied: no.
- Source script SHA-256: `f6584ad35fe48d3f0d2911c92fad8f1fe92f60e763f8b20cf133e8a3663f77d9`.
- Scenario CSV SHA-256: `56ad184851bbbd912f701d1e194043a53f3677630589bd37c3709735f50e9738`.
- Figure SHA-256: `18960d5c060c6bb45933baedbe10874ff1831487ef5200c1d4d7c61949bd5dbd`.

This screen does not change Wilson C's frozen finite-`T` Creutz estimand,
MBB/precision rule, F ground-state-force lane, `NOT_READY/UNCERTIFIED`,
`physical_score=null`, or sealed-data boundary.
