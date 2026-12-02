# D11 shared odd-root factorization

The four-degree Bernstein root factors obey

`R0=(I-Y)^2`, `R1=(I-Y)sqrt(U)`, `R2=sqrt(6)Y(I-Y)`,
`R3=Y sqrt(U)`, `R4=Y^2`, `U=4Y(I-Y)`.

Because `Y` commutes with `sqrt(U)` but the local diagonal controls need not
commute with `Y`, combine the two odd terms without moving a control through a
matrix function:

`R1 D1 R1 + R3 D3 R3 = sqrt(U) K sqrt(U)`,
`K=(I-Y)D1(I-Y)+Y D3Y`.

For `0<=Y<=I` and `0<=D1,D3<=I`, `0<=K<=(I-Y)^2+Y^2<=I`. Replacing both
shared square roots by the same exact Bernstein lower polynomial `p_d(U)` has
operator error at most `2 epsilon`, where
`epsilon=||p_d-sqrt||_infinity`. Since `p_d(U)^2<=U`, the odd contribution
remains positive and no larger than the exact odd Bernstein contribution.
These are exact-arithmetic statements. The current helper converts the
Chebyshev coefficients and recurrence to binary64; no runtime residual receipt
is included.

The structural count falls from `40d` Y applications per smear vector to
`4d+16` (`+4` for the existing Gaussian `G^2` outer sandwich). At `d=64`
the fixture used `2560` vs
`272` calls, with measured
operator errors `0.0162552` vs
`0.00207141`. This 8x8 dense CPU fixture reports
call counts, not wall-clock performance.

![D11 factorized operator error and Y-call counts](factorized_error_cost.png)

Text flow: `R1/R3 share U -> exact odd factorization -> two p_d(U) applications
+ K -> compare against dense root target and existing Clenshaw -> runtime
residual, canonical stencil, GPU cost, D04 objective and paired risk remain
open`. This does not answer whether learned smearing beats same-budget SLSQP or
the fixed degree-4 Chebyshev baseline. Keep all three Optimize arms.
