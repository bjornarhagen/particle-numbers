# 476 · A small error in doubling reveals the count

**A very fast wave can look slow if it completes
several swings between readings.** We can detect
that mistake by comparing two times. A small shift
from the initial inward push tells us whether the
wave is still near its first swing.

This reads the whole starting count from brightness
with **no upper count**. We assume at least a million
turns and keep [457's ring, push and smoothness bounds](../457-nodes/).
The starting angles may contain many ripple frequencies.
We need an exact clock, the ability to replay the
same launch, and increasingly precise measurements.

## An example with 32,155,555 turns

Start with two readings at the same site, at times
2⁻¹⁹ and 2⁻²⁰. Undo the damping by multiplying the
raw squared length by exp(time/2). Clip the result
to [0,1] and take the arccosine of its square root.
This gives an angle in radians between 0 and π/2.

Call the earlier time t, the earlier angle a and
the later angle b. The [example](tests.csv) with
no added ripple or synthetic angle error gives

| Earlier time | Both angles look plausible? | Absolute difference between 2a and b, divided by t |
| --- | --- | ---: |
| 2⁻²⁰ | Yes | .08152 |
| 2⁻²⁵ | Yes | 2.60876 |

We accept when a is between .19 and .41, b is
between .39 and .81, and the last column exceeds
two. The first pair misses that last condition.
Halve t and compare again, reusing one reading
each time. In this example it takes five halvings.

Now read the same early time at two further sites
a third of a lap apart. For each of the three
early angles calculate

    2.5 × (a/t − 1/a).

Average the three answers and round. This gives
**32,155,555** after nine readings. Leaving out the
subtraction gives 32,155,562.

## Why the difference matters

Write k for the count divided by 2½. Early in
the motion the angle before folding is close to
kt plus a term of size 1/k from the initial push.
The ripple also affects the rate. Compare twice
the early angle with the angle at twice the time.
Nearly everything proportional to time cancels.
The 1/k term remains.

Brightness loses both the sign of the angle and
how many half turns have elapsed. But within the
two angle windows the [sign calculation](PLAN.md#the-sign-and-whole-turns)
excludes opposite signs. The remaining difference
is close to 1/k even after taking the absolute
value. If k were enormous compared to 1/t, it
would be too small to pass. This is how we rule
out those extra swings.

In the count formula, a/t estimates the local
rate. Subtracting 1/a removes the effect of the
push. [Averaging over three sites](../471-early/PLAN.md#why-averaging-three-works)
keeps the remaining ripple contribution small
enough to round correctly.

## What it costs

* The error in each normalized brightness can
  be at most .0001 times its observation time.
  At 2⁻²⁵ that is about 3 × 10⁻¹².
* The [controls](controls.csv) from a million
  through 4,294,967,296,000,000 turns needed
  four to 36 readings. Every input finishes,
  but there is no single cap. This is consistent
  with the [limit for a fixed cap](../474-aliases/).
* We work backwards through the observation
  times. This requires identical replays or
  access to a stored trajectory with the stated
  accuracy. Independent time errors, however
  small, can let much higher counts imitate the
  first two readings. The [clock argument](PLAN.md#conditions-that-matter)
  uses different time shifts for the two frames.

## Checks

All 150 examples passed both angle windows at
the very first test. All would have stopped too
early without the doubling check. The complete
rule recovered all counts. Dropping the 1/a
correction caused 150 errors.

We also weakened the launch velocity from −5/4
to −1/4 times the field. Now the motion after
removing damping starts from rest. There is a
legal sequence of reports with **no stop at all**.

The [driver](triangle.py) and [checker](check.py)
agreed on all cases and seven controls. They use
synthetic readings within the proven bounds on
the real motion. Every forecast passed.

    python run.py 476
    python -B experiments/476-triangle/check.py --details
