# Wilson joint log contamination bound

Synthetic CPU diagnostic for the conditional F-lane force bound. It does not
read Wilson loop data or establish a spectral, coverage, source-matching or
review receipt. `physical_score` remains null.

For each separation R, put `u=q_R(5)`, `v=q_R(6)`, and `s_T=(h+x)_R(T)`.
Under `0 <= v <= u <= Q5` and `0 <= s_T <= S_T`,

`log((1+u+s5)/(1+v+s6))` lies in
`[-log1p(S6), log1p(Q5+S5)]`.

The total force interval is the R=3 interval minus the R=2 interval. This
removes the positive cross term `Q5*S5` present when separately adding
`log1p(Q5)` and `log1p(S5)`. The separate q and h+x component gates are kept.

For the declared synthetic caps, the factorized sum is
`1.24911346` and the joint interval gives
`1.09527339`. The positive-spectrum stress
contains `4096`/`4096` force draws. A deliberately nonmonotone
q negative control is outside the claimed interval.

![Joint log interval, stress draws, and conditional data flow](joint_log_bound.png)

Text flow: `simultaneous q/S caps -> positive-spectrum ordering -> per-R joint
log interval -> crossed R-force interval -> component and total budget checks
-> external receipt gates`. This is conditional algebra and synthetic
software validation only. Wilson C/F remain `NOT_READY/UNCERTIFIED`, F remains
`GROUND_STATE_FORCE_UNCERTIFIED`, and sealed inputs stay closed.
