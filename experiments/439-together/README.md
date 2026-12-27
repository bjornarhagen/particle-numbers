# 439 · Follow the bright part of the ring

**Keeping both averages still lets
three turns look exactly like four.**
On the same 400 noisy samples, we
can recover the count through 100
by following a long bright stretch.

## Try the 400-site rule

Take one frozen wave. Read 400
equally spaced arrows around the
ring. Speed is measured in turns
per lap of position. It stays
positive and within one of the
true count. The mean squared length
around the ring is one. Allow a
root mean square rate of change of
length up to K=200π/199.

Each measured arrow can have any
absolute error up to .00335. The
errors can act together.

1. Keep sites whose measured arrow
   length is at least 65/796, about
   .082. Take the longest consecutive
   run around the ring.
2. Add the signed angle changes
   along the run in turns, using
   the shorter way between each
   pair of neighbors. If every site
   qualifies include the final step
   back to the first.
3. Divide by the fraction of the
   lap covered, then round to the
   nearest integer.

The [bound](arcs.csv) gives at
least **363 of the 400 steps**.
Errors at each interior arrow
cancel when we add the two adjacent
angle changes. Only the end errors
remain. The missing stretch is
too short to hide a whole turn.
This works for every wave within
the stated limits and assumes
exact processing after sampling.

## How two averages can both miss

Compare each arrow to the next
one by multiplying its complex
conjugate by that neighbor. Average
the 400 products. Also do this
after giving each measured arrow
length one. Both averages use the
same perturbed samples.

* The [raw average](../433-amplitudes/)
  gives bright steps more weight.
  Speed up three turns on the
  bright half and slow down on the
  dim half. Reverse those changes
  at four turns.
* The [second average](../436-noisy/)
  gives each step the same weight.
  Rotate three short neighbors by
  a common fraction of 90°, 180°
  and 270° respectively. Apply the
  opposite rotations at four turns.

In the [first example](means.csv)
the three arrows each have length
just below .001. Even reversing
them costs less than .002 per site.
Both waves fit the limits of the
400-site rule above.

For the first average alone, a
speed adjustment of about .779217
turns per lap suffices to match
the waves. Rotating the short arrows
affects that match slightly. We
adjust the speed as we turn them,
keeping the first average matched
until the second one agrees too.
This happens with a speed change
of about **.779213** and a rotation
fraction of about **.736**. These
are rounded descriptions of an
[exact crossing](PLAN.md#match-two-reports-with-the-same-waves).
The two complex numbers sent to
the decoder now agree across the
waves, so even the prime label
is lost.

## Where every method fails

How large can the length budget K
be before arbitrarily small errors
can hide a turn? The [two cutoffs](PLAN.md#predictions)
are exact.

| What we keep | At 400 sites | Limit as the grid gets finer |
| --- | ---: | ---: |
| Both averages | 200π/199 | π |
| Every measured arrow | 100π/67 | 3π/2 |

Below each cutoff some positive
error allowance works for every
input. At or above it, for each
positive allowance we can construct
a pair that defeats the measurement.
The pair can depend on the allowance.
With zero error either measurement
still works.

Why 100π/67? Two waves with three
and four turns can differ in speed
by at most three turns per lap.
They can fit a turn of difference
in a gap of one third of a lap.
At 400 sites that takes 134 steps.
The 133 interior arrows can all
be almost dark. Their first and
last sites span 132 steps, leaving
268 for a bright arch. The [construction](PLAN.md#identical-original-readings)
allows the lengths and speeds to
change smoothly. Even keeping every
sample can then give identical lists.

## Checks

The [driver](together.py) and
[checker](check.py) agreed on 12
pairs of means and 42 cases for
the bright stretch, including
grids divisible by three. All
forecasts passed.

From the project root use standard Python.

```sh
python run.py 439
python -B experiments/439-together/check.py --details
```
