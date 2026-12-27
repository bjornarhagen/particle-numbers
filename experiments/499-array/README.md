# 499 · Three local readings at one fixed instant

**Three equally spaced probes recover every positive
starting count** in [457's family](../457-nodes/).
If zero is possible, four equally spaced probes
suffice. There is no upper count limit. Read each
probe just once at time .1.

## What each probe measures

Use the size of the change in the field along
a line moving at wave speed, after correcting
for damping. In symbols, with x physical distance,

    y = exp(t/4)u,      reading = |y_t + y_x|.

This combines the time derivative and the spatial
derivative **before** taking the length. The
combination follows one of the two traveling
parts of the wave. When they cancel in the
field, this derivative can still be large.

At launch the derivative has length √(1+q²),
where q is the local rate of change of phase
in space. A tenth of a time unit later it
carries that information from a point .1
farther along the ring. The nonlinear force
has changed it a little. We calculate a correction
using just the slope q. [The proof](PLAN.md#follow-one-traveling-derivative)
bounds the remaining error by .000345 for
every permitted ripple and every count.

## A five-turn example

Add .26 sin(2θ) to the starting angle. For one
[possible set of reports](tests.csv), inverting
the corrected formula gives the following
local estimates. The last column multiplies
the slope by the radius 2½.

| Site | Report | Estimated turns |
| ---: | ---: | ---: |
| 1 | 2.414383253 | 5.5199975 |
| 2 | 2.133580579 | 4.7399975 |
| 3 | 2.133580579 | 4.7399975 |

Using the first estimate alone gives six.
The mean is 4.9999975 and rounds to five.
The positions cancel the two-cycle ripple
in this example. Other ripples can survive,
but the derivative bounds limit their average
enough for rounding. The four-site variant
checks for a mean slope below .256 first.
That means zero.

## What it costs

The [earlier impossibility for brightness](../474-aliases/)
still holds. This measurement needs local
derivatives of a complex field, with an exact
clock. A fixed set of ordinary photographs
at nearby places and times does not supply
these derivatives with uniform accuracy.

We allow .01 of position error in physical
distance and .0005 of absolute error in each
reading. The readings grow roughly as .4 times
the count. So a sensor covering larger counts
needs more range and better relative accuracy.
The sites need no shared phase reference.

## Checks

Both programs checked possible reports by
integrating a correction formula, one with
complex exponentials and one with real
trigonometric products. The tables use the
analytic error bound on the full wave. They
are synthetic examples within the specified
measurement tolerance.

All 150 three-site tests and 24 four-site
[controls](controls.csv) recovered the count,
from zero through 10¹⁸ across the two groups.
Using just the first site missed 60 of 150.

Eleven further controls test ambiguity. In
each of ten opposite pairs the same reports
fit neighboring counts. Rounding gave the
smaller count every time. At three equally
spaced sites, the same reports fit zero and
one, and rounding gave one. These controls
include measurement error and establish the
limits for the stated uniform arrangements.

    python run.py 499
    python -B experiments/499-array/check.py --details
