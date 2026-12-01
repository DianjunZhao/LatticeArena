# D06 shared reference f0 sensitivity screen

![Shared f0 reference sensitivity](d06_reference_f0_sensitivity.png)

This deterministic screen uses the production bounded-score map
ell(q)=min((q-1)^2,1), four frozen times t=(2,3,4,5), the three contract arm
positions, and r_star=10/9. It defines a common multiplicative perturbation
f0_true(t)=s*f0_hat(t) for every time and arm, so q_true=q_snapshot/s. The
synthetic q snapshot contains three paired rows; it is a formula illustration,
not a physical sample or statistical interval.

At s=1, the bounded risks are trainable-W=0.020842,
SLSQP=0.242133, and
Chebyshev=0.170158. The smallest contrast
R_comparator-r_star*R_W over common f0 sets is:

| Common f0 relative half-width | SLSQP worst contrast | Chebyshev worst contrast | Joint robust margin |
|---:|---:|---:|---:|
| 0% | 0.218976 | 0.147001 | 0.147001 |
| 2% | 0.197244 | 0.131172 | 0.131172 |
| 5% | 0.167258 | 0.109306 | 0.109306 |
| 10% | 0.123365 | 0.077243 | 0.077243 |
| 15% | 0.085888 | 0.049801 | 0.049801 |
| 20% | 0.053713 | 0.026184 | 0.026184 |
| 25% | 0.025952 | 0.005755 | 0.005755 |
| 30% | 0.001892 | -0.011998 | -0.011998 |
| 35% | -0.019045 | -0.027490 | -0.027490 |
| 40% | -0.037333 | -0.041062 | -0.041062 |

For this chosen synthetic profile, the Chebyshev margin stays positive through
a ±25% common-scale envelope but becomes negative by ±30%; the joint robust
decision would then abstain even though the point reference s=1 passes. This
illustrates why f0 statistical uncertainty cannot be represented by the
deterministic epsilon_num. A real confidence set is a correlated vector set
over t, not necessarily a common scale; production inference must optimize the
two paired contrast lower bounds over the reviewed full set and account for
its miss probability in the alpha ledger.

Diagnostic flow:
  independent candidate-blind E-chain -> joint f0 confidence set F0
  -> shared reference propagated through all arms/times
  -> per-block bounded scores -> two paired contrasts
  -> worst contrast over F0 + alpha_ref / Markov / TV ledger
  -> separate epsilon_num and reduction margin -> pass or ABSTAIN

Rows: profile 1801/1801/0/0; robust envelopes 10/10/0/0.
Physical evidence 0/0/0/1; physical_score=null; certified=false.
The test snapshot and grid are declared in source SHA-256 e018198af4267206138bdbe8ee0e7a53ebcba312464307bbb1ce888bee65c7e0.
Profile CSV SHA-256 38585f6f6c0f61305b8df2e7b0d82df1d0bb194fbf2945a1d05e349808ffd2f3; robust-envelope CSV SHA-256 a5b5f5ed4834ad95baaa3562093cb32036964454ac093e9716aa6bd55124590a;
figure SHA-256 3d9eca160824ec4f9c954f483d36e2950f6ccc4948584cd54440a8e803de5a09. No production data, sealed data, GPU or QUDA was used.
