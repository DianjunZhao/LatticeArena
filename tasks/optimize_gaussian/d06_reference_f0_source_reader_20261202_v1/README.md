# D06 joint-reference F0 source-reader integration

This change connects the exact blockwise F0-box reducer to the immutable D06
three-route source transaction. It adds a separate `f0_box_iut` decision mode;
the existing `simultaneous` and point-reference `iut` contracts remain distinct.

```mermaid
flowchart TD
    A[Validated D04 reference stage hash] --> B[Captured f0 reference bytes]
    B --> C[Candidate-blind joint statistical bounds<br/>alpha miss upper bound <= 0.01]
    C --> D[Deterministic model-discrepancy scale box]
    D --> E[Positive outward combined F0 box]
    F[Reviewed reference and score chain identity receipt] --> G{Same immutable bytes<br/>on all three routes?}
    E --> G
    H[Captured calibration q matrix] --> I[Exact per-block infimum over F0 box]
    G --> I
    J[Uniform epsilon_num over combined box] --> I
    I --> K[Positive denominator witness + two fixed IUT contrasts]
    K --> L[alpha: 0.01 reference + (0.04 - TV) Markov + TV once]
    L --> M[Source-byte bundle gate]
    M --> N[Draft only, or ABSTAIN]
```

The confidence-set receipt must cover the four selected times jointly and link
to the raw reference snapshot plus the hash of the validated D04 stage. A
separate deterministic multiplicative discrepancy receipt is combined with
the statistical interval using outward-rounded endpoint products. The
reference/score independence receipt must declare distinct chain identities,
zero configuration overlap and independent review; those declarations and
their hashes are checked, but this reader cannot establish that the claims are
scientifically true.

The numerical receipt now has to bound every arm/block score uniformly over
the **combined** F0 box and bind the score matrix, all three score maps, the
confidence-set/discrepancy/independence receipts, the current reader and robust
reducer bytes, and the shared review receipt. A pointwise-at-`f0_hat` error
receipt is rejected. For each block and time, the robust reducer keeps the
same reference scale for Trainable-W and each comparator, then takes a
blockwise least-favourable value. Both lower contrasts must be positive after
the IUT Markov radius, `(1+r_star)*epsilon_num`, and floating-point margin; one
Trainable-W denominator witness must remain positive throughout the box.

The alpha ledger is fixed for this route at
`0.01 + (0.04 - TV) + TV = 0.05`. The reference miss event is paid once,
the full-path TV event is paid once, and the same stationary IUT alpha is used
for each fixed comparator without dividing by two. When `TV >= 0.04`, this
route has no stationary alpha budget and must abstain.

## CPU contract checks

The source-reader integration tests exercise a fully bound synthetic pass,
rejection for a reference miss bound above 0.01, same reference/scored-chain
identity, a point-only rather than box-uniform numerical receipt, an effect
that fails the robust contrasts, a large uniform numerical bound, and a
mismatch with the validated D04 stage hash. Existing point-IUT and simultaneous
reader paths are run alongside the new route.

Command:

```text
python -m pytest -q tests/test_optimize_evidence_adapter.py tests/test_optimize_d06_reference_f0_robust.py tests/test_optimize_d06_reference_f0_sensitivity.py tests/test_optimize_snapshot_reader.py
```

Observed scoped result: **47 passed in 6.07 s**. The complete Optimize test set
also passed: **323 passed in 119.11 s**. These are CPU-side software and synthetic
contract checks. No
candidate-blind E-chain bytes, real joint coverage receipt, discrepancy review,
independent-stream audit, production q matrix, or uniform production
`epsilon_num` receipt was available in this run. Therefore this work does not
certify the reference set or any physical comparison; it leaves Optimize
`NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.
