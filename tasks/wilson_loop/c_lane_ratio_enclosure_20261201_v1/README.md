# Wilson C outward ratio and Taylor correction

CPU arithmetic diagnostic on synthetic stored binary64 inputs. The C observable is the finite-time Creutz ratio with corner order `(W25, W26, W35, W36)` and signs `(-,+,+,-)`.

\[
\chi=\log\frac{W_{26}W_{35}}{W_{25}W_{36}}.
\]

For a positive mean box, form the ratio before taking the outward interval log. For a positive pilot `p` and the actual stored signed reciprocal coefficient `g`, let `z=mu/p` and `kappa=|g|p`. The signed correction is

\[
c=s[\log z-\kappa(z-1)],\qquad
\chi=\chi(p)+g\cdot\mu-g\cdot p+\sum_i c_i.
\]

The bracket is strictly concave in `z`. Its minimum is at an endpoint and its maximum is at an endpoint or at `z=1/kappa`. Enclose those values with `mpmath.iv`, apply each corner sign, and add the four correction intervals. Keeping `kappa` and `g·p` accounts for the stored coefficients even when reciprocal rounding makes `kappa` differ from 1. The projection interval must cover the functional computed with those coefficients. The final result intersects the projection-plus-correction interval with the log-ratio box.

## Diagnostic cases

All projection intervals below are constructed inputs. `1f00131` is the earlier outward-log implementation, which evaluated the two terms of the correction on the full interval independently.

| Case | Previous result | Outward ratio and correction extrema |
| --- | --- | --- |
| Exact mean boxes at `p=(.8,nextafter(.8,+inf),.8,.8)`, projection `[-1,1]` | Before `1f00131`, the interval was `[1.1102230246251564e-16, 1.1102230246251568e-16]` and missed the 100-digit Decimal reference. | `[1.3877787807814452e-16, 1.3877787807814457e-16]` contains the reference `1.3877787807814455022e-16`. |
| `p=.5`, all boxes `[1e-100,.5]`, projection `[-1,1]` | Before `1f00131`, the relative deviation rounded to `-1` and the remainder raised a `ValueError`. | Finite interval `[-458.13072423768926, 458.13072423768926]` contains zero for the supplied symmetric case. |
| `p=.5`, all boxes `[.496,.504]`, projection `[0,0]` | At `1f00131`, the correction dependency widened the Taylor interval to width `0.12800136538576465`. | Width `0.0001286867890570364` with zero enclosed. |
| `p=.5`, all boxes `[.498,.502]`, projection `[0,0]` | At `1f00131`, Taylor width was `0.06400017066830514`. | Width `0.000032085590155273454`. The smaller box halves the input width and reduces the Taylor width by a factor of about four. |
| At least one mean-box lower endpoint is zero | Abstention before the logarithm. | `ABSTAIN_NONPOSITIVE_LOOP_LCB`. |
| Projected interval upper endpoint is `+inf` | Input validation error. | `ValueError` before interval propagation. |

Of the six diagnostic cases, four returned conditional intervals, one abstained, and one deliberately failed input validation. A separate focused test uses independently computed Decimal values to check the endpoint and interior-extremum corrections under nonidentical stored reciprocal coefficients. The test group also covers same-path `U2`, source snapshot and evidence adapter behavior, and the existing legacy and invalid-draw paths.

Runtime used for these observations is Python `3.13.12`, `mpmath 1.4.1`, and 100 decimal digits for the interval context. The C-focused suite plus lane contract, source snapshot, and evidence adapter tests passed **101 tests**. From the worktree root, run:

```sh
PYTHONDONTWRITEBYTECODE=1 python -B -m pytest -q -p no:cacheprovider \
  tests/test_wilson_c_lane_*.py tests/test_wilson_lane_contract.py \
  tests/test_wilson_source_snapshot_reader.py tests/test_wilson_evidence_adapter.py
```

Authorized same-path loop configuration bytes, an independent pilot, four positive simultaneous mean boxes, reviewed projection/second-moment derivation, dependency and post-burn-in TV receipts, and MBB coverage are still needed. Physical evidence `planned/valid/failed/abstained` remains `1/0/0/1`, C `NOT_READY/UNCERTIFIED`, and `physical_score=null`.
