# Exact finite-state path-block identity audit

This report checks the shared dependency theorem by exact finite-state enumeration. It reads no Pion, Optimize, or Wilson production data and does not create a physical chain receipt.

## Identities checked

For non-overlapping length-`L` path blocks `B_j=(X_(jL+1),...,X_((j+1)L))`, the induced path-block chain satisfies

```text
||K_L^k - Pi_B||_2 = ||P^((k-1)L+1) - Pi||_2.
```

For a source-audited contraction `||P^m-Pi||_2 <= beta < 1`, the report checks the candidate lower bound

```text
gamma_ps(K_L) >= (1-beta^2) / (1 + ceil((m-1)/L)).
```

It also checks that the TV distance between the distribution of a full path block and its stationary path law equals the TV distance of the block's first state. The calculation starts from a point mass, burns `2` full blocks, and evaluates both distributions directly.

![Operator norm, gap lower bound and TV checks](path_block_identities.png)

## Results and denominators

- Operator norm comparisons: `{'planned': 36, 'valid': 36, 'failed': 0, 'abstained': 0}`.
- m-step gap checks: `{'planned': 9, 'valid': 9, 'failed': 0, 'abstained': 0}`.
- Initial-law TV checks: `{'planned': 9, 'valid': 9, 'failed': 0, 'abstained': 0}`.
- Production receipts: `{'planned': 1, 'valid': 0, 'failed': 0, 'abstained': 1}`.
- Maximum operator-norm discrepancy: `1.110e-16`.
- Maximum path-TV discrepancy: `2.082e-17`.

The kernels are finite-state method fixtures, including nonreversible examples. Exact enumeration and floating-point SVD validate the algebraic mapping in this fixture class; they do not prove that any production updater is stationary, has the assumed contraction, or starts within the derived TV bound. The next physical step remains to obtain actual updater/stationary-law/contraction and initial-law receipts, then freeze the exact configuration-to-block mapping. Do not infer a gap from spacing, ESS, or these fixture kernels.

Text flow: `finite-state P/pi -> enumerate path law and K_L -> compare weighted L2 operator norms -> derive the m-step lower bound -> compare first-state/path TV -> production-receipt gate remains abstained`.
