# 310 · Same starting picture, opposite final directions

**Both waves lose all their turns. One settles pointing right.
The other settles almost exactly left.** This holds for the
two launches of [307](../307-forcing/) at all sufficiently
large counts n. We prove zero winding from time 16 onward.
We have no numerical cutoff for how large n must be.

## What changes the direction?

The starting wave combines a fixed half-length arrow pointing
right with an arrow that turns n times. Release it from rest
and two half-sized ripples travel opposite ways. Give it
the other starting velocity and one full ripple travels alone.
The single ripple has twice the combined power of the two
smaller ones. It pushes the average arrow harder.

The [slow equation](PLAN.md#keep-the-short-waves-small-at-late-times)
predicts where the average arrow goes as n increases. Positive
means right and negative means left.

| Time | From rest | Traveling |
| ---: | ---: | ---: |
| 0 | 0.500 | 0.500 |
| 2 | 0.529 | 0.109 |
| 4 | 0.944 | −0.080 |
| 6 | 0.990 | −0.348 |
| 16 | 0.994 | −0.969 |

The slow prediction crosses zero for the traveling wave. At
finite n the average arrow can move around zero in the plane.
The table gives rounded values of the limiting prediction.

## How do we know the turns stay gone?

By time 16 the energy in the average motion has dropped too
low for the average arrow to shrink to half length again.
This takes account of what the remaining ripples could still
do to it. In the slow equation the energies are below 0.000043
and 0.0015 respectively. The barrier is 0.140625. The
[tail estimates](bounds.csv) leave room for the approximation
error at large n.

Every local arrow then stays within half a unit of the average
arrow. Draw that disk around the average. It misses zero, so
the curve made by all the tips cannot wrap around zero.
The same argument at time six would be premature. Even the
standing wave failed our test for small enough ripples there.

Separately we bound how far the mean can still rotate. For
the standing wave symmetry keeps it horizontal. For the
traveling wave the final direction is within a constant
times 1/n radians of left. The [proof](PLAN.md#direction-and-an-all-time-estimate)
also bounds the field error of 307 by a constant times 1/n
**for all time**. This allows the [noisy movies](../305-movies/)
to include averages over unlimited time and a terminal reading.
Even then they cannot reliably recognize all primes under
that observation budget. Measuring local rates of change
uses different information.

## Checks

Run `python run.py 310` and
`python -B experiments/310-settled/check.py --details`.
The [driver](settled.py) bounds the error by substituting
polynomials back into the equation. The [checker](check.py)
encloses successive Taylor coefficients directly. Both use
integer arithmetic to bound rounding. All 16 [enclosures](capture.csv)
and four tail checks passed. The endpoint columns for position,
velocity and energy use units of 10⁻⁸. These certificates
cover the slow equation. The link to the full wave and the
infinite future comes from the estimates above.
