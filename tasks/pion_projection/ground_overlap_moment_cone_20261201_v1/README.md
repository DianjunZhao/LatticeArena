# Pion overlap-floor moment-cone counterexample

![Three positive spectra with identical moments and different ground energies](moment_cone_overlap_floor.png)

## Result

The exact synthetic moment vector is `m0..m3 = 1/1, 15/8, 115/32, 225/32`. The base spectrum and the saved Lagrange alias already share this vector. This report adds a third, strictly positive three-atom spectrum whose ground node is `x0=101/100` with ground weight `w0=83/1000`. It uses a two-node Gaussian quadrature for the residual moments after subtracting that atom.

For the residual probability measure, the exact central moments are `mean=179117/91700`, `variance=190759/16817780`, and `third central moment=42747159411/771095213000`. With these denoted by `μ`, `v`, and `κ`, set `d=sqrt(κ²+4v³)`, `y±=μ+(κ±d)/(2v)`, and `q−=(d+κ)/(2d)`, `q+=(d−κ)/(2d)`. These two positive quadrature weights reproduce centered moments `0`, `v`, and `κ`, so the residual raw moments through degree three are exact. The residual quadrature nodes are enclosed by:

|Residual node|Certified x interval|Certified absolute weight interval|
|---|---:|---:|
|lower|`37216578658932320601523409931989283/19075900000000000000000000000000000` to `9304144664733080150380852483207543/4768975000000000000000000000000000`|`85534895994759062008403033092365827489/93321126682135358796953180136021434000` to `7127907999563255167366919424299561023/7776760556844613233079431677861638000`|
|upper|`32634426335266919849619147516792457/4768975000000000000000000000000000` to `130537705341067679398476590068010717/19075900000000000000000000000000000`|`3381431063255167366919424299561023/7776760556844613233079431677861638000` to `40577172759062008403033092365827489/93321126682135358796953180136021434000`|

Both residual weights are positive, the lower node exceeds `1.01`, and the upper node is below `7`. Exact rational Taylor bounds give `cosh(0.1) < 10112351939/10062000000 < 1.01` and `cosh(3) > 791/80 > 7`. Thus the witness respects the contract's frozen mass support. By construction the residual quadrature reproduces residual moments through degree three exactly, so adding the ground atom returns the exact target `m0..m3`.

## What the overlap floor does

The saved alias has ground weight `1/32`. At `eta=17/512`, that particular alias is excluded. The new witness has weight `83/1000`, so it remains allowed at the same floor, as does the base spectrum with weight `1/4`. Their ground energies are approximately `0.141303769486` and `0.962423650119 a_t m_pi`, separated by `0.821119880634`. The frozen two-sided common-bias width is `2C=0.058`, so this pair alone spans `14.157` times the width budget.

This is a stronger counterexample to treating a slight increase above `1/32` as a complete overlap solution. A floor above `83/1000` removes this one newly constructed witness too, but the result does not establish that all other positive spectra are removed. The global moment-cone optimization remains open.

## Diagnostic flow and evidence boundary

```text
exact base m0..m3 -> subtract (x0=1.01, w0=0.083)
  -> exact residual moments -> two-node Gaussian quadrature
  -> rational sqrt/node/weight enclosures -> support and positivity pass
  -> eta=17/512 excludes saved alias but retains this witness and base
  -> identified-set diameter exceeds 2C -> physical gate remains ABSTAIN
```

Exact witness/floor pairs: `18` planned, `12` retained, 0 failed, 0 abstained. Physical anchor/score evidence: 1 planned, 0 valid, 0 failed, 1 abstained. All spectra are synthetic. No Pion measurement, sealed input, GPU or QUDA was read. The report is not a confidence interval, a physical overlap estimate, a full folded-time alias proof, or a global identified-set optimization. Status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`.
