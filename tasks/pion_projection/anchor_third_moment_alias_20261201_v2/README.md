# Pion anchor higher-moment alias screen

This synthetic diagnostic takes the existing positive periodic PP alias pair that matches normalized `C2,C3,C5,C6` and asks whether an additional `C1,C7` feature would distinguish it. With `X=cosh(E)` and positive weights normalized at `t=4`,

```text
m1=(C3+C5)/(2*C4)=E[X]
m2=(C2+2*C4+C6)/(4*C4)=E[X^2]
h3=(C1+C7)/(2*C4)=E[cosh(3E)]
m3=(h3+3*m1)/4=E[X^3].
```

For ground node `x0=cosh(m_ground)` and any fixed `z=(a,b)`, positivity gives
`E[(X-x0)(a+bX)^2] >= 0`, hence `x0 <= z^T M1 z/(z^T M0 z)` with `M0=[[1,m1],[m1,m2]]` and `M1=[[m1,m2],[m2,m3]]`. This is an upper ceiling on ground mass; the existing second-moment overlap route would still be needed for a lower endpoint.

![Added third-moment sensitivity for the known alias pair](third_moment_alias_sensitivity.png)

For the saved alias pair, `m1` and `m2` match to floating precision, while `m3` differs by `0.0039312691` and `h3` differs by `0.015725076`. Symmetric `m3` boxes remain disjoint only while each deterministic half-width is below `0.0019656346`. The float64 generalized-eigenvalue result is used only to propose a fixed vector `z`; its approximate eigenvalue is not itself an outward-certified bound. We convert the stored binary64 masses, weights and proposed vector to exact dyadic rationals, normalize the positive weights exactly, enclose each `cosh(m_i)` by the first 18 positive Taylor terms plus a geometric upper bound on the remaining tail, and use exact rational interval operations for the moments and `z^T M1 z / z^T M0 z`. The mass endpoint is rounded upward on a `10^-12` grid and accepted only after its rational `cosh` lower bound exceeds the quotient upper endpoint. This yields fixture-only certified mass ceilings `0.657605082253` and `0.689992932141`; compare them with the un-certified eigenvalue diagnostics `0.6576` and `0.6900` and actual ground masses `0.15` and `0.45`. These deterministic bounds certify only the saved synthetic spectra under the stated binary64-input interpretation; they do not include measurement error, thermal contamination, finite-sample coverage or any physical-source claim.

Text flow: `same positive PP spectrum -> candidate-independent C1..C7 mean box -> compute m1,m2,m3 -> test higher-moment alias separation and conditional mass ceiling -> propagate an identified set only if joint coverage and target bridge are separately certified`. `C1/C7` tail noise, thermal corrections and high-order moment coverage need their own budget. No production schema or score path is changed.

Synthetic spectra denominator is `2/2/0/0`; physical anchor denominator is `1/0/0/1`. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
