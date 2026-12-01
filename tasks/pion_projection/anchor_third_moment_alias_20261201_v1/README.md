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

For the saved alias pair, `m1` and `m2` match to floating precision, while `m3` differs by `0.0039312691` and `h3` differs by `0.015725076`. Symmetric `m3` boxes remain disjoint only while each deterministic half-width is below `0.0019656346`. The ordinary binary64 generalized-eigenvalue diagnostic maps to mass values `0.6576` and `0.6900`, far above the actual ground masses `0.15` and `0.45`. These values have no outward error enclosure and must not be read as certified ceilings. Thus the added moment can distinguish this constructed pair under a sufficiently narrow box, but this screen does not solve general ground-mass identification.

Text flow: `same positive PP spectrum -> candidate-independent C1..C7 mean box -> compute m1,m2,m3 -> test higher-moment alias separation and conditional mass ceiling -> propagate an identified set only if joint coverage and target bridge are separately certified`. `C1/C7` tail noise, thermal corrections and high-order moment coverage need their own budget. No production schema or score path is changed.

Synthetic spectra denominator is `2/2/0/0`; physical anchor denominator is `1/0/0/1`. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
