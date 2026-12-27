# 497 · Can two synchronized probes repair the five-turn count?

[493](../493-witness/) certified an early stop
on a particular five-turn wave. At the offending
peak subtracting the spatial mean from the signed
field would move the brightness above the marker.
But the **peaks of the changed signal can move**.
Do the new peaks actually give five?

Use the same selected example as 493 and the
measurements of [496](../496-subtract/). This
is a follow-up on that example. Its purpose
is to bound the errors for the full continuous
equation and to check all the extrema.

## Same launch, three measurements

Use the nonlinear equation, inward push, R=5/2,
θ=x/R, z=5θ=2x and δ=3/10⁶ of 493. At launch
the field is exp(i[z+δ sin z]). Use simultaneous
measurements with a common complex phase and
scale. Let f be the field at x=0 and g the
field at x=πR. Read the square of one of these
signed quantities.

| p | Field before squaring | Information needed |
| ---: | --- | --- |
| 0 | f | one site |
| 1 | f−a₀ | that site and the complex spatial mean |
| 2 | (f−g)/2 | both opposite sites |

Here aₘ is the coefficient of exp(imz). The
coefficients stay real and the launch repeats
after a full cell in z, as in 493. At the second
probe z=5π, so g=Σ(−1)ᵐaₘ. Signal 2 keeps
exactly the odd modes, while signal 1 removes
only the zero mode. Their signed difference
is the sum over nonzero even modes.

No probe changes the launch or the wave.
Subtract before squaring. Use calibrated raw
signals, allowing the mean-subtracted field
even to exceed unit magnitude. Time values
are diagnostic only. Observation is continuous
and exact. This opposite placement works as a
half-cell displacement for this five-turn example.
For a general count it would have to be checked,
as in 496.

Use the marker M=exp(−πR). Skip the launch,
stop at the first maximum at or below M and
give the ceiling of half the number of preceding
high returns. Also check [485](../485-lap/)
with the [.007 gate](../487-small/#post-plan-deduction-about-the-high-gate),
as in 493.

## Why the same error bound applies

Continue both [493 certifications](../493-witness/PLAN.md)
through 18. Evaluate residuals in the **full** wave equation,
including the terms outside the computed range. For measuring a projection
set the unused coefficients to zero only in a
copy passed to the peak checks.

The norm E of 493 bounds position error by E,
velocity error by 8E and acceleration error by
1100E+r₁ at the first camera. The proof bounds
the sum of absolute values of the mode errors.
It therefore holds verbatim for each subset
above. In particular, the force error entering
r₁ uses the original unfiltered field.

Use the same strict endpoint derivative and
step monotonicity checks for each projected
signal separately. Refine each bracket and
prove the field nonzero and the sign of the
second derivative there. Stationary points of
the signed field are the only candidates for
brightness maxima. A sign change in the field
between consecutive stationary points gives a
zero valley, enough for the earlier gate rule.

Also bound the difference between signals 1
and 2 at **matching times throughout [0,18]**.
On each step bound the polynomial sum over
nonzero even modes and add E. For the squared
signals multiply this bound by at most 2(A+ε),
where A bounds the position polynomial in the
full weighted norm and ε=10⁻⁶ as in 493.

## Checks before scoring

Check p=0 through time 16, p=1,2 through 18.
In `tests.csv` take p=0,1,2 in order and
every stationary point in time order

    p,j,time,field,peak,margin,high

Number from j=1. Give time in units of 10⁻⁵,
signed projected field in 10⁻⁷, brightness and
brightness minus M in 10⁻⁸. Round down throughout.
Give high=1 for a peak above M and zero for
a peak below. Use −1 for any other stationary
point. Use unrounded intervals for all decisions.

* Predict nine points at p=0 and ten each at
  p=1,2. Predict all are brightness maxima
  with the signed field alternating from negative.
* At p=0 predict the same eight high peaks then
  one low peak as in 493. At p=1,2 predict nine
  high peaks then one low peak, giving **five**.
  Predict each projected ninth peak at p=1,2 in
  (.00046,.00055), the tenth in (.00017,.00024).
* Predict the earlier .007 gate rule gives
  five throughout. Check the first five peaks
  above both .01 and exp(−πR/2−πR/(4j)), then
  the sixth above .007 but below both .01 and
  its threshold. Include the zero valleys via
  the sign tests.

In `controls.csv` give six rows at integer times
1,4,8,12,16,18 in order

    time,raw,mean,centered,odd,extra

Give time in whole units, the signed fields f,
a₀, f−a₀, (f−g)/2, then the nonzero even
contribution. Round down in units of 10⁻⁷.
Predict the mean at 18 is in (.05,.09).
Predict the signed difference between p=1 and
p=2 has magnitude below .0001 throughout [0,18],
and hence the brightness difference below .00041.

## Replay routes

Use standard Python. Reuse the independent
integrators of 493. The driver uses its direct
second-order recurrence at step 1/16, 19 modes,
degree 25, first-order derivative signs by
coefficient sums and bisection. The checker
uses its first-order system at step 1/20,
21 modes, degree 24, derivative signs by partial
sums and certified Newton brackets. For the
uniform difference use a sum of absolute
coefficient values in the driver and a convex
hull of partial sums in the checker. Use the
respective direct and reciprocal exponential
routes for the thresholds. The source files
are `../493-witness/witness.py` and
`../493-witness/check.py`, or their staged
copies `source493.py` and `replay493.py`.
Neither route reads 493's result tables.

If necessary refine only numerical parameters
and record the change. Keep missed predictions.
Leave disagreement or inadequate precision
open. Compare all rows by default and include
extra reporting with `--details`.
