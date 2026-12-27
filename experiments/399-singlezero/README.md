# 399 · Was there exactly one zero?

**Yes. The wave loses one turn at a single
point in space and time.** This holds for
the [two dips of 395](../395-oneleft/) and
for smooth errors small enough to pass the
test below. The winding is +2 before the
zero and +1 forever after it. At the zero
itself the winding is undefined.

| Quantity | Bound for every allowed launch |
| --- | ---: |
| Earliest possible time | ≥ 1.2519692168322172 |
| Latest possible time | ≤ 1.2519692168322238 |
| Distance from the first center | ≤ 1.392 · 10⁻¹⁶ |

The exact launch has its zero at x=0.
An error can break reflection symmetry,
so we bound the distance around the shorter
side of the ring. The time span before
rounding the two endpoints out for display
is below 6.432 · 10⁻¹⁵.

## What can change in the launch?

Use the [field and velocity of 395](../395-oneleft/PLAN.md#launch-and-predictions)
on the ring of length 16π with damping 1/2.
Add smooth periodic complex functions f
to the field and g to the velocity. Require

    max(‖f‖∞, ‖f_x‖∞, ‖g‖∞) ≤ 2⁻⁶⁰.

This is a sufficient tolerance. We do
not know how large it can be. In particular
the test needs a pointwise bound on the
change in slope. This finite launch leaves
the [small departures from a stationary dip](../392-crossover/)
open.

## Count all the zeros

At time 20 the [energy and winding tests](PLAN.md#why-a-zero-is-necessary)
still give one turn and energy below .939.
The change from two turns forces at least
one zero before time 20. The energy barrier
rules out every later zero.

To check the whole interval from 0 to 20
we reuse the polynomials of 395. The
[error bounds](PLAN.md#why-the-errors-control-the-derivatives)
control the field, the spatial derivative
and the velocity. Through time 20 the field
error stays below 4.334 · 10⁻⁹ and the
spatial derivative error below 3.901 · 10⁻⁸.

We covered half the ring with **2,277
rectangles** in space and time. A bound
on the variation from the center excludes
the whole rectangle when one component of
the wave stays away from zero. Reflecting
the reference polynomial extends these
tests to the other half of the ring, even
for asymmetric launch errors.

The 78 rectangles left over all lie in
step 11. Include their reflections and
take [one box](PLAN.md#use-one-box-around-all-remaining-possibilities)
around them. Throughout that box we get

| Derivative | Bound |
| --- | ---: |
| Real part with respect to time | < −.0714 |
| Imaginary part with respect to position | > .7395 |
| Real part with respect to position | magnitude < .000072 |
| Imaginary part with respect to time | magnitude < .000013 |

These bounds keep the determinant of the
derivative below −.0528. They also hold
for the average derivative along **any line
segment** in the box. Two different points
therefore cannot give the same value of
the wave. This proves uniqueness and shows
that the crossing is transverse.

## Locate it

The reference polynomial vanishes on the
axis at a time between 352398006150307 and
352398006150308 in units of 2⁻⁴⁸. The
field error in step 11 stays below
1.03 · 10⁻¹⁶. Applying the same segment
bounds to the reference zero and the true
zero limits the extra time error to
1.44 · 10⁻¹⁵ and gives the position bound
above. The [location calculation](PLAN.md#locate-the-zero-more-accurately)
uses the unrounded derivative and error
bounds.

## Reproduce

Run `python run.py 399` to rebuild the
[cover](boxes.csv) and [step bounds](errors.csv)
from the 395 inputs. The [driver](singlezero.py)
uses repeated half-angle formulas to bound
the trigonometric functions at the centers.

**Full verification requires both audits**
from the project root.

1. Run `python -B experiments/395-oneleft/check.py --details`
   to check the proposed polynomials and
   their residuals.
2. Run `python -B experiments/399-singlezero/check.py --details`
   to replay the polynomials and verify the
   derivative sums, all center values and
   the bracket. This [checker](check.py)
   uses the exponential series and successive
   multiplication for the spatial angles.
   It prints outward bounds in units of 10⁻²⁴.

Without `--details` the 399 checker audits
the tables, subdivision, inequalities and
location calculation assuming the recorded
center values and derivative data. Both
full audits passed. Every forecast passed.
