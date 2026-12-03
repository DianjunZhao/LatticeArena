# D11 full G²PG² pointwise primitive-DAG ledger

**Evidence class:** one `complex128` RHS on the periodic 4³ identity-link CPU fixture. Runtime values are interpreted as exact dyadic inputs after execution; each node residual is propagated through exact rational maps.

![Full-path DAG residual contributions](full_primitive_dag.png)

The trace now covers both outer `G²` stages, all four `P` branches, and the sequential `P` branch accumulation. Both root methods make 36 Y callback calls and byte-match the existing full matrix-free path. For each method, exact propagated residual vectors grouped by stage sum componentwise to the exact end-to-end residual against that method's rational `G²PG²` target.

| Root method | Primitive records | Y callbacks | Traced Y nodes | End-to-end residual L2 upper | Exact closure remainder² |
|---|---:|---:|---:|---:|---:|
| `fixed_neumann` | 96 | 36 | 32 | `5.543213e-16` | `0/1` |
| `bernstein_clenshaw` | 128 | 36 | 32 | `5.254708e-16` | `0/1` |

Text flow: `same input/control/operator hashes -> left G stages -> R0/R2/R4/odd P branches -> explicit branch-sum nodes -> right G stages -> exact sparse G²PG² target -> exact vector residual propagation -> category closure + production byte replay`.

`R2 D2 R2` is recorded as one compound node because the production factor uses two irrational `sqrt(6)` scalars. Its four Y calls are counted and its total residual is measured against the exact rational `6 Y(I−Y) D2 Y(I−Y)Y` branch; individual internal roundoff sources are not separated. Each canonical Y callback is also still one node: periodic shifts, link matrix multiplication, stencil accumulation and normalization remain aggregated.

The exact Fraction ledger is a pointwise observation after one CPU run, not an outward bound over all RHS or a GPU/MPI error receipt. The fixed-Neumann and Bernstein polynomial targets differ, so residual magnitudes do not rank their approximation bias. No trainable-W, SLSQP, D06 bounded block-risk, production SU(3), or physical score was evaluated. Production remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data closed.

Reproduce with `PYTHONPATH=. python -m tasks.optimize_gaussian.local_learned_smear_full_primitive_dag` and `PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_full_primitive_dag.py`. The output directory is no-clobber.
