# 315 · The starting push that sends the arrow up

**At one special push the final arrow tends to point up.**
Keep the push fixed a little below that value and it tends
to point right. Keep it fixed a little above and it tends to
point left. These are limits as the starting turn count grows.

Use the same starting picture as [307](../307-forcing/).
Add half an arrow pointing right to every arrow in a ring
with n turns. The push is a fraction s of the initial velocity
of the traveling wave in that test. Releasing from rest gives
s=0 and the full push gives s=1.

The [critical fraction](bracket.csv) is strictly between
**0.954301673056 and 0.954301673111**. This locates it.
Any fixed rounding error, however small, eventually puts
you outside the narrow range of intermediate directions.

## Why up?

Track the average arrow. There is a slow prediction for
its horizontal motion. A single choice of push brings this
prediction closer and closer to zero. Near zero a tiny change
can grow. Two effects compete.

* Adjust the push slightly and the horizontal change grows
  toward the right or left.
* Even exactly at the critical push the fast ripples generate
  an upward change, as in [313](../313-correction/). At first
  its size is of order 1/n. Near zero it grows at the same
  rate as the horizontal change.

The direction they produce together survives after all the
ripples have faded. To see the scale of adjustment, set
c=1+s² and use c equal to its critical value plus 4k/n.

| k | Limiting direction of the final arrow |
| ---: | --- |
| −1/4 | Up and right, about 38° from up |
| 0 | Up |
| +1/4 | Up and left, about 38° from up |

The [calculation](PLAN.md#two-growing-components) bounds
the horizontal component divided by the upward one between
−3.1068k and −3.1031k for positive k. Reverse the endpoints
for negative k. Take the final state of each wave first,
then increase n. If we let n grow at fixed time first,
the critical average follows the slow motion straight
toward zero. This loses the upward change entirely.

## What happens to the turns?

Near this critical setting, count the turns as time passes.
For a fixed k and sufficiently large n the count starts at
n and ends at zero. In between it **switches back and forth
repeatedly**. At a zero of the wave the count is undefined.

Imagine the tips of the arrows tracing a loop around the
average. The loop shrinks, but also gets a little wider
and narrower in rapid succession. The average moves out
from the origin. For a short time the loop can surround
zero when wide and miss it when narrow. The ring contains
n identical copies, so all n turns come and go together.

The [switching interval](PLAN.md#what-the-winding-actually-does)
moves later by about 0.67 time units each time n doubles.
Its limiting duration is about 0.045. The times of widest
and narrowest leading ripples alternate just 2π/n apart.
This is a prediction of the proof. We give no starting n and
have not counted those switches in a simulation in this study.

## Checks and misses

The [strip tests](strip.csv) cover the full range of pushes.
They establish uniqueness for the slow equation. A pilot
helped choose the close values c=1.9106916832 and
c=1.9106916833. At time 8 both slow predictions are still
positive and heading left. By time 16 the first is positive
and heading right, the second negative and heading left.
The argument bounds their later motion.

The [driver](tipping.py) tracks upper and lower endpoints.
The [checker](check.py) uses centers and radii. Its original
bounds for position and speed at time 8 and the direction
scale extended outside the saved intervals. **Three
containment checks missed.** All signs and the width target
agreed. After the miss we repeated the check on four equal
pieces of the same narrow range. All three new enclosures
fit. For example the first direction bound was approximately
−3.1082 to −3.1017 and the refined one −3.10582 to −3.10414.
The original tables remain unchanged.

Run `python run.py 315` and
`python -B experiments/315-tipping/check.py --details`.
The numerical certificates concern the slow trajectory
and its sensitivity to the push. The extension to the
full wave and its final direction requires the [proof](PLAN.md).
