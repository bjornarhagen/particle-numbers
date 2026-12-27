# 568 · Two roots on one release clock

**Each number can lose the sign record at
an instant when the other still carries
it.** In all six launch settings the
momentum readings agreed first and the
energy readings agreed later. The gap
between these two events was about .072
to .106 time units. We saw no simultaneous
collision on [14,16].

We compare two otherwise identical
launches. Each has one sign product,
and both release at the **same time** q.
[566](../566-invariants/) allowed the two
products to release at different times.
Here its collision does not settle the
question.

## What we measure

Use [566's quantities](../566-invariants/README.md#what-is-conserved)
A=E/|Q|, B=P/|Q| for detector energy E,
momentum P and phase charge Q. The two
cases have the same charge, including
during coupling. On release at q all
three quantities stay constant. A common
time of 16 therefore suffices for the
final comparison. For efficiency we
evaluate at release itself.

The first input sign is +1. The other
sign is +1 or −1. Reversing both signs
leaves the detector unchanged. Set

    D(q)=(A₊−A₋, B₊−B₋).

A zero of D at any one setting makes
both numbers identical for opposite
products there. Here n is the reciprocal
of the detector strength b. The shift
applied to the first pulse is a/8. We
use amplitudes (.68,.71), (.73,.66),
(.66,.73) respectively for a=−5,0,3.

## Measurements

The [estimates](tests.csv) use linear
interpolation near each sign change.
For the joint distance we used the
nearest point over all straight segments
joining samples at spacing 1/1024.
The column q_min gives the location of
that minimum on the polygon.

| n | a | q_A | q_B | q_A−q_B | q_min | min ‖D‖ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 30 | −5 | 14.90852 | 14.82285 | .08567 | 14.85236 | .0046687 |
| 30 | 0 | 14.52977 | 14.45733 | .07244 | 14.48261 | .0039281 |
| 30 | 3 | 14.45387 | 14.35798 | .09589 | 14.39118 | .0051610 |
| 54 | −5 | 14.92535 | 14.83045 | .09491 | 14.86354 | .0052283 |
| 54 | 0 | 14.54820 | 14.46508 | .08312 | 14.49433 | .0045493 |
| 54 | 3 | 14.47195 | 14.36634 | .10561 | 14.40341 | .0057490 |

For example, take n=30, a=0. First the
matching product has more energy and
more negative momentum. At q≈14.45733
only momentum loses the distinction.
Then the matching product has both
larger A and larger B. At q≈14.52977
the energy readings agree, and after
that the matching product has smaller A.
The nearest approach of the two vectors
is between these two crossings.

## What would certify the count of roots?

**Condition.** Suppose that at every
sample used below the computed (A,B)
vector has Euclidean error at most
ε=10⁻⁸ for each sign product. Neither
numerical refinement nor agreement
between solvers proves this hypothesis
for the continuous equation. The next
bounds are conditional on it.

All sampled A values were below 2.9.
From [566's curvature proof](../566-invariants/README.md#how-much-can-the-curves-bend),
for each vector |A′|≤9A and the second
derivative norm is at most 100A. Every
point is within 1/2048 of a sample.
Consequently

    ‖D″‖ ≤ 200(2.9+ε)exp(9/2048) < 620.

On an interval of width h, linear
interpolation between measured nodes
approximates D to Euclidean error

    C(h)=2ε+620 h²/8.

The first term allows one vector error
per product. The second follows by
applying the scalar interpolation
remainder to a projection along the
error. At h=1/1024 the total is below
.000074. Thus the distance minima in the
table each have error below .0000741,
including rounding. In particular the
smallest true minimum would exceed .00385.
The same argument does not locate the
exact minimizer to that accuracy.

### Checking the scalar zeros

If a coordinate stays strictly above
C(h) at both measured ends or strictly
below −C(h) there, it cannot vanish
inside. We refined every sign-changing
interval and any with an endpoint within
.0001 of zero in either coordinate.
This covers every possible zero because
C(1/1024)<.0001.

At h=1/32768 repeat the exclusion test.
For each coordinate just one interval
survived at each setting. The last
columns of tests.csv include those
intervals as ticks from time 14. For
example, at n=30 and a=0,

    14+14985/32768 ≤ q_B ≤ 14+14986/32768,
    14+17359/32768 ≤ q_A ≤ 14+17360/32768.

A sign reversal between times 14 and
16 guarantees at least one zero.
To check uniqueness, orient both
coordinates to increase at their roots,
negating the first. On the surviving
interval the oriented secant slope
is above

    4ε/h + 620 h/2.

The first term covers both endpoint
errors. The second bounds the change
from average to pointwise derivative by
integrating the derivative variation
from that point across the interval.
Thus the true derivative is positive
there. Each coordinate has precisely one
zero on [14,16] under the stated condition.

## Checks and limits

The [driver](shared.py) batches the two
launches for [566's Fourier calculation](../566-invariants/).
The [checker](check.py) uses the scaled
finite-difference equations with two
separate states. It finds the nearest
point by comparing vertex distances and
the perpendicular distances to open
segments. Both programs recompute the
full adaptive grid. The [774 controls](controls.csv)
are a subset of measured vectors at
1/64 spacing, including both endpoints.

Both grid levels in both solvers agreed
on the root counts, possible panels and
secant checks. All [predictions](PLAN.md#predictions)
held. The fitted decimal places illustrate
the estimates. The conditional bounds
above give coarser limits on the true
roots and joint distances.

The result concerns only six parameter
settings and a shared q between 14 and
16. The gap at a=0 shrank as the
detector strength rose. This suggests
varying that strength continuously to
try to make the two roots meet.

    python run.py 568
    python -B experiments/568-shared/check.py --details
