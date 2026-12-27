# 596 · When can three synchronized waves keep time?

Take [590's triangle](../590-echo/)
with all three couplings constant
k=1/4 on a periodic line of length L.
No traveling source. Test a spatially
uniform synchronized positive orbit

    q = A dn(Bt|m),     0 < m < 1,
    A² = 2/(2−m),      B² = 1/[2(2−m)].

Use the elliptic parameter m, the
square of the modulus. Look for growth
of linear perturbations using the
[Lamé stability theorem](https://dlmf.nist.gov/29.9)
and [polynomial solutions](https://dlmf.nist.gov/29.12).
Check by integrating the original and
variational dynamics independently.

## Predictions

For spatial frequency κ=2πj/L, expect
Lamé orders n=2 longitudinal and n=3
transverse, the latter twice. For
exponential growth predict

* n=2, j>0 exactly when
  3m²>4(2−m)²κ²(1+κ²).
* n=3 exactly when
  12m−9>4(2−m)(5−4m)κ²+4(2−m)²κ⁴.

Predict no exponential modes for
m=.05 on L=8,96,192. At m=.10 only
the longest ring should have one
growing spatial index. Predict onset
of homogeneous desynchronization at
m=.75 regardless of length, and no
growing spatial mode on L=8 at any
m. Check that every growing nonzero
transverse index also grows in the
longitudinal branch. Challenge this
through the first spatial index
beyond the proposed κ<1/√2 cutoff.

Distinguish simple band edges, linear
phase drift and exponential growth.
Specify the implications for a clock,
including what energy can and cannot
protect and why repeated cycles alone
do not count. Limit any conclusions
to what follows from linearization
or a separate nonlinear argument.

## Tables

Use L=8,96,192 and respectively
j=0,…,2, 0,…,12 and 0,…,23. Classify
with exact rational bounds on π.

* tests.csv, 560 rows ordered by
  L,m100,n,j. Use m100=100m in
  5,10,20,50,75,80,95 and n in 2,3.
  Append kind,period,trace,determinant,
  giving bounded (0), exponential (1)
  or secular edge (2) classification
  and numerical one-period data rounded
  to 10⁻⁹. The last two entries refer
  to the mode's 2×2 fundamental matrix.
* controls.csv, 80 rows ordered by
  L,n,j. Append lower,upper for the
  onset in m bracketed to at most
  2·10⁻¹² using integers at scale
  10⁻¹². Use −1,−1 when there is
  no exponential interval.

Integrate the orbit and perturbations
in physical time. Replay by changing
to elliptic amplitude as the independent
variable and check the threshold bounds
directly against band edges. Aim at
2·10⁻⁷ absolute agreement on numerical
values. Report near-threshold ambiguity,
any missed forecasts and the limits
of the numerical checks.
