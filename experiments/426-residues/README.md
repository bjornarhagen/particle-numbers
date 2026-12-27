# 426 · What is the remainder after dividing by three?

**Six relative angles suffice** if
the local speed differs from the
turn count by at most one turn per
lap. Each angle can be off by any
amount below 30°. At 30° two
different remainders can give
identical reports.

The count can be any positive
integer. The starting direction
is unknown. As in [423](../423-diameters/),
take one frozen wave. Here we read the
signed angle from each of six equally
spaced arrows to the one **two sites
ahead**, reducing it to the range
from 0° up to but excluding 360°.

## Try the six readings

Suppose the reports are

    300°   330°    10°    30°    50°     0°

1. Start at 300°. Move by the
   shorter angular step from each
   report to the next. From 330° to
   10° go forward 40°. On this
   running scale the readings are

       300°   330°   370°   390°   410°   360°

2. Add the first, third and fifth
   running angles. Their sum is
   1,080°, or three full turns.
3. Round the sum in turns to the
   nearest integer. Divide by three
   and keep the remainder. Here
   the answer is **zero**.

The three chosen comparisons form
a closed trip around the ring.
Their true angles add to the turn
count. The running scale may add or
subtract a whole turn from **each**
of the three, preserving the remainder.
The total error is below 90°.

Why use the other three? They keep
the true changes between successive
reports within 120°. Including the
errors the changes stay below 180°.
We always know which way to step.
With only three equally spaced sites
even exact reports can mislead us.
And adding the three displayed angles
in the example gives 360°, which
would give the wrong remainder.

## What if two readings use the same arrow?

Suppose each arrow has one fixed
angle error. It contributes twice,
once at the start of a comparison
and once at the end of another.
These errors cancel on a closed trip.
They can still spoil our choice of
which way to step.

For example, use ten equally spaced
sites and steady speed. Compare
each arrow to the next. The two
ways of assigning errors give these
sharp limits.

| Error allowance | Certainty requires |
| --- | ---: |
| Per comparison | Below 18° |
| Per arrow, reused | Below 45° |

The [full result](PLAN.md#predictions)
covers every divisor q≥3 for errors
per comparison, and every **even** q
for shared errors. With qk sites
compare each arrow to the one k
sites ahead. For a single cycle
with odd q the [candidate test](PLAN.md#how-to-read-the-remainder)
can work beyond the range of shorter
steps. Some exact endpoints depend
on the wave having continuous speed.
For shared errors at odd q we give
a sufficient bound and leave its
sharpness open here.

In each proved sharp case, asking
just **is the count divisible by q?**
gives the same limit. The examples
with identical reports always include
one divisible count.

## Checks

The [driver](residues.py) and
[independent replay](check.py) agreed
on all 360 [thresholds](thresholds.csv).
They checked 1,872 possible arrangements
of whole turns on small grids. In each
one, trying to make different remainders
agree below the limit leads to
contradictory bounds on the angles.

The [decoder table](decoders.csv)
has 250 rows. All recoveries passed.
Adding the displayed numbers without
tracking whole turns failed at least
once in every row. For example,
at q=3, k=3, speed variation up to
1.5 turns per lap and comparison
errors of 21/256 turn, this shortcut
got **zero of nine** right. These
are constructed tests, with no
assumed probability law for the errors.
All forecasts passed.

From the project root use standard Python.

```sh
python run.py 426
python -B experiments/426-residues/check.py --details
```
