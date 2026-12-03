# Pion `n=64` continuous-rho all-count interval profile

**Synthetic model diagnostic only.** The protocol uses the stationary two-state refresh chain, `rho in [0, 0.9]`, `alpha=1/75`, and reads no gauge, propagator, PP/A4P, validation, or sealed bytes. `physical_score=null`.

## What was computed

The all-K inversion has the exact count/sign symmetry

```text
P_(−theta,rho)(K=k) = P_(theta,rho)(K=n−k)
C_(n−k) = [−upper(C_k), −lower(C_k)].
```

We therefore ran the full rational theta/rho root solver for `K=0..32` (4 parallel workers) and derived `K=33..64` by this exact reflection. The CSV records all 65 returned intervals, exact root brackets where available, per-root call/subdivision counts, and whether each row was directly solved or reflected. The summary keeps the planned/valid/failed/abstained denominators separate for direct inversions, symmetry rows, and the complete interval family. Budget abstentions retain `[-1,1]`.

This profile uses theta width `1/100`, rho-Bernstein width `1/10000`, at most `32` theta iterations, and at most `64` rho splits per tail evaluation. It is a resource and method result under the declared refresh model, not a physical dependence receipt. Coverage conditional on solver success is not claimed; the procedure includes abstention intervals.

The recorded `ru_maxrss` is for the parent process only. Spawned worker RSS is not aggregated, so this value is not the total job peak.

## Diagnostics

The left panel shows every K interval and visually marks budget abstentions. The right panel reports wall time for each directly inverted K; the other half is obtained by exact sign symmetry. Text flow: `freeze n/rho/alpha -> solve K<=n/2 with exact continuous-rho Bernstein tails -> reflect K>n/2 -> retain full interval on abstention -> report all 65 denominators`.

Source and artifact hashes are recorded in `summary.json` and `artifact_hashes.json`. This does not establish the physical chain's dependence, block independence, reference/anchor coverage, or permission to open sealed data.
