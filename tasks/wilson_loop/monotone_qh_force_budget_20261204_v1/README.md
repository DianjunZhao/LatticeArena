# Wilson F-lane joint q/h monotonicity bound

This is a synthetic CPU diagnostic for one conditional algebraic bound. It
does not read Wilson measurements or establish the positive transfer-spectrum
premises, endpoint convention, same-snapshot simultaneous coverage, a bridge
from finite-T effective-energy corrections to the fitted ground-state force,
or independent review. `physical_score` remains null.

For ordered stout corners `R2/T5, R2/T6, R3/T5, R3/T6`, assume
`q(6)<=q(5)`, `h(5)<=h(6)`, and `x>=0` with no time monotonicity. Then

```text
D_R = log[(1+q5+h5+x5)/(1+q6+h6+x6)]
D_R in [-log1p(H6+X6), log1p(Q5+X5)]
force correction = D_3 - D_2
```

The separate screens remain q `[-log1p(Q2,5), log1p(Q3,5)]`, h
`[-log1p(H3,6), log1p(H2,6)]`, and x
`[-log1p(X3,6)-log1p(X2,5), log1p(X3,5)+log1p(X2,6)]`.
The new joint interval replaces their sum only for the total systematic
screen. The q-only comparison keeps h+x nonnegative without using h's
backward-thermal ordering.

For the fixed synthetic caps, the q-only interval width is
`3.35044780` and the joint
q/h interval width is `2.72510304`
(shrink factor `1.2295`).
The seeded stress draws were enclosed: `4096/4096`.
Both deliberately nonmonotone q and h controls fall outside their claimed
conditional intervals, showing that the ordering assumptions are operative.

![Joint q/h bound, synthetic stress draws, and data-flow gates](monotone_qh_joint_bound.png)

Text flow: `same-snapshot simultaneous Q/H/X -> independently reviewed
q-forward and h-backward ordering -> per-R D interval -> crossed R force
interval -> preserve component gates and use joint total bound -> source,
coverage, estimator-bridge, positive-force and reviewer gates`. The stress
denominator is `4096/4096/0/0`
for planned/valid/failed/abstained. Physical measurement rows accessed are
`0/0/0/0`; the F certification gate remains `1/0/0/1`. This method result is
conditional and diagnostic-only: C/F stay `NOT_READY/UNCERTIFIED`, F stays
`GROUND_STATE_FORCE_UNCERTIFIED`, and sealed inputs remain closed.
