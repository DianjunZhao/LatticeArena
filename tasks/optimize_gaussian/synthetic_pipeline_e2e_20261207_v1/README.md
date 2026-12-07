# Optimize synthetic source-reader and three-arm rehearsal

**SYNTHETIC / NOT PRODUCTION.** No sealed, validation, or holdout data was read. All source/test receipts are generated fixtures and do not close the production dependence, coverage, numerical, or runtime gates.

## Text flow

```text
fixed-seed synthetic D04 PP/A4P package -> immutable D04 reader -> six fit variants
same planned IDs + fixed-seed q[b, arm, t] -> D06 NPZ source reader
  -> preserve failure mask -> bounded block-risk reducer (W vs SLSQP and degree-4 Chebyshev)
  -> shared positive f0 outer-box reducer -> paired cost ledger
existing D11 arithmetic fixture -> exact DAG replay -> malformed output-node abstention
existing 160-call operator-mimic diagnostic -> learned-W / same-budget SLSQP / fixed degree-4 comparison
```

D04 fitted `6` of `6` variants on `240` synthetic configurations. The D06 source reader retained all `240` shared block IDs and one assigned solver failure (SLSQP); the bounded block-risk estimand scores that failure as loss 1 and keeps it paired. The common-f0 union contains `2` declared boxes, but their coverage is a caller assumption. The paired cost ledger closes structurally with a synthetic CPU environment. The independent operator-mimic report includes all three selected arms and a shared callback budget; its teacher/operator loss is a distinct synthetic diagnostic and must not be read as D06 QCD risk.

D11 replay returns `RATIONAL_DAG_REPLAYED_NOT_RUNTIME_PROOF` and rejects the malformed DAG output node as `ABSTAIN_RUNTIME_CONTRACT`. This only replays rational arithmetic over synthetic declared proof bytes. It does not prove actual binary, dispatch, layout, floating-point state, node-local error, GPU or QUDA execution.

![Paired bounded risk and common-reference envelopes](paired_risk_and_f0.png)

See `summary.json`, `reader_results.json`, the raw source directories, `d11_exact_arithmetic/`, `same_budget_operator_mimic/`, `manifest.json`, and `artifact_hashes.json` for parameters, hashes and complete denominator accounting.
