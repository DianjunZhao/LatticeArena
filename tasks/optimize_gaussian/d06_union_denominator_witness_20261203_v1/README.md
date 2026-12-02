# D06 F0-union denominator witnesses may differ by box

**Synthetic rule diagnostic only.** No source-authorized Optimize run, real D04 F0 bytes, production receipts or sealed inputs are used. `physical_score=null`.

For each F0 box `B_k`, the reducer computes a per-planned-block outward lower bound `w_b(B_k) = inf_(f0 in B_k) X_W,b(f0) − epsilon_num`. Require `w_b(B_k)>0` for at least one block in **each** box. The witness ID may differ across boxes. Conditional on the independent reference event, the true `f0` is fixed and belongs to at least one covered box, say `B_k*`; that box's uniform block lower then gives a positive observed bounded loss at the fixed true `f0`. Under the fixed null `E[X_W(f0)]=0` with `X_W≥0`, every stationary block loss is zero almost surely, so this observation is the required contradiction; the same fixed-null Markov radius and one path-TV event still apply. A common block across all boxes is a stronger sufficient condition, not necessary.

The left panel shows two boxes with disjoint witness block IDs: `crossed-a` is witnessed in the first half and `crossed-b` in the second. Both frozen IUT contrasts have positive lower bounds and the union passes conditionally. The middle panel shows a negative control where one box has no witness; the union abstains. The right panel diagrams the proof conditions. This is a deterministic reducer fixture; placeholder receipt hashes, `gamma_ps_lower=1`, and `TV=0` do not authenticate or calibrate a real chain.

![Boxwise positive-denominator witnesses with disjoint block IDs](boxwise_denominator_witnesses.png)

Normal case: status `CONDITIONAL_F0_ROBUST_IUT_PASS`, shared-budget SLSQP lower `0.473104`, fixed degree-4 lower `0.473104`. Witness counts: `crossed-a=1000`, `crossed-b=1000`; common witness count `0`. Negative control: `CONDITIONAL_F0_ROBUST_IUT_ABSTAIN` with per-box witness counts `{'crossed-a': 2000, 'crossed-b': 0}`.

Text flow: `independent covered F0 union -> every box has at least one uniform positive block lower -> true f0 lies in a box with a witness -> fixed-null zero-risk contradiction -> one Markov radius and one TV correction -> both IUT contrasts -> pass`; a missing box witness yields `ABSTAIN`.

The derivation is conditional on frozen candidate/score maps and a path-level gap/TV receipt. It does not establish D04 coverage, candidate/reference independence, source semantics, `epsilon_num`, or any physical risk. Planned/valid/failed/abstained: scenarios `2/2/0/0`; crossed-case boxes `2/2/0/0`; negative-control boxes `2/1/0/1`; each synthetic scenario includes 2,000 macroblocks; physical evidence `1/0/0/1`.
