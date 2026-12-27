# 313 · Where the missing motion went

**The average arrow moves sideways.** This accounts for
about 93% of the leading squared error in the traveling wave
at time 2π. The [earlier test](../307-forcing/) expected
the full error below 4/n. The actual leading term at this
time is about **6.4116/n**.

## Predict before looking again

At launch, add an arrow pointing half a unit to the right to
a unit arrow that turns n times around a ring. Start the
turning part traveling as in 307. The model predicted that
the average arrow moves left along a horizontal line.
In fact its tip moves above that line.

Compare the original forecast with two corrections. First
change the phase of the original traveling ripple to first
order. Then include the motion of the average and two smaller
ripples. Here are [new tests](fields.csv) at time 2π. Each
number is the root mean square error across the ring.

| Turns | Original | Original ripple corrected | Full correction |
| ---: | ---: | ---: | ---: |
| 47 | 0.135785 | 0.131066 | 0.010277 |
| 98 | 0.065354 | 0.063076 | 0.002349 |
| 194 | 0.033040 | 0.031888 | 0.000600 |

At 194 turns the predicted upward offset is 0.031884.
We measured 0.031870. The [calculation](PLAN.md#traveling)
explains why the extra ripples matter. The nonlinear equation
creates a wave with the opposite turn count and one with twice
the original count. Their interaction with the first wave
pushes the average arrow up. The original ripple's phase
change makes no such contribution at this order.

The [coefficient bounds](phase.csv) put the limiting value
of n times the upward offset between 6.185564 and 6.185567.
For the full error the corresponding interval is 6.411623
to 6.411626. Square their ratio to get the share above.

## What remains after the ripples fade?

The [final arrow](../310-settled/) points almost left for large
n. Measure its angle from left, positive counterclockwise.
After multiplying by n, this final angle tends to a number
between −13.469454 and −12.309545 radians. The negative sign
places the arrow **above** the horizontal. Reverse the direction
of travel and it ends below. Indeed reflecting the ring and
conjugating all the arrows leaves the starting picture unchanged,
reverses the travel and preserves mean brightness at every time.
Distinguishing the two final angles needs increasing precision.

The wave released from rest behaves differently. Symmetry
keeps the average horizontal. At 2π for even counts the
two fast ripples line up and their entire first correction
vanishes. The errors for 50, 98 and 194 turns were 0.004826,
0.001270 and 0.000325. Doubling n roughly quarters the
error. At 191 turns the original error was still 0.009680
and the correction brought it down to 0.000063.

## Checks and scope

Both corrected fields have error O(1/n²) uniformly over
time by the [estimates](PLAN.md). These depend on the
particular launches and give no explicit cutoff in n.
The angle bounds concern the limit after settling.
The finite simulations end at 2π.

Run `python run.py 313` and
`python -B experiments/313-correction/check.py --details`.
The [driver](correction.py) uses integer intervals for the
coefficient bounds and a numerical grid for the full equation.
The [checker](check.py) independently integrates the slow
equations and uses a different wave integrator and grid.
All ten bounds and 36 field checks passed. The grid results
agreed within 0.00000011. The earlier six misses helped
choose the target range and were excluded from the new tests.
