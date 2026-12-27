# 449 · The second arrow passes through zero once

**The complete equal-weight wave
loses one turn in a single crossing.**
The zero occurs at the second dip,
x=8π, in the time interval

    30.4623770181 < t < 30.4623775002.

This uses [440's clock](../440-midpoint/).
The winding is +2 before that
instant and +1 ever after it.

For the finite launches below,
every zero lies in the same interval
and within 3.561·10⁻⁸ of the same
position. A separate check on
the launch slopes proves there
is only one, even for errors that
break reflection.

The full independent replay
confirmed all predictions.

## What a short time interval can hide

[446](../446-maximum/) found the
early maximum of the second arrow
near time 3.80014. It regained its
original **positive** length near
5.94397. At the much later event
here the arrow passes through zero.
The [opposite signs and windings
at 28 and 32](../443-equal/) forced
some loss, but could have hidden
other zeros.

We covered space and time up to
time 40, using the reference wave
from 443 and the same bound on its
error. A rectangle is safe if at
least one component is far enough
from zero at its center to cover
all possible changes inside.
[Earlier estimates](PLAN.md#when-and-where-to-look)
exclude zeros before the start of
this calculation. At 40 the energy
and winding tests in 443 rule out
all later zeros.

Of 5,590 final rectangles on the
half-ring, 49 remained in step 244
near the second site. We used two
facts throughout the box enclosing
them.

1. A change in time mainly changes
   the real component of the reference.
   A change in position mainly
   changes the imaginary component.
   [A lower bound](PLAN.md#a-lower-bound-between-any-two-points)
   on how much the reference changes
   between any two points confines
   every zero of the true wave.
2. For the complete motion and the
   launches with the additional
   slope limit below, the derivative
   error is smaller than this lower
   bound. This prevents two distinct
   points in the box from both
   giving zero. The real derivative
   matrix from time and position to
   the two components has negative
   determinant at the zero. This
   makes the crossing transverse.

## Errors at a finite launch

Use preparation time T≥120,
weight within 2⁻⁷² of .5 and
field and velocity errors f,g with

    Y(f,g) ≤ 2⁻⁶⁴ exp(−ΛT).

The [norm Y](PLAN.md#classes-and-predictions)
measures the integrated error,
including the spatial derivative.
At T=120 the right side is already
below 2⁻¹⁴³. Under these assumptions
there is at least one zero. The
bounds above confine **every**
zero even if the errors break
reflection symmetry. They do not
give the number for general errors
in this norm.

For uniqueness require in addition
that f is continuously differentiable
and g continuous, with both signs
satisfying

    max over x of |g+f/4±f_x| ≤ R exp((T−120)/4).

Both tested values R=10¹² and
R=10¹⁴ passed. Within the box the
reference changes by at least .103 times
the larger of the time and position
differences. In those same units
the derivative error costs less
than .046 even at R=10¹⁴. This
leaves a strict gap for the
[uniqueness test](PLAN.md#bound-the-derivative-error-for-every-segment).

The two combinations travel in
opposite directions. Each incoming
term decays for more than 142
time units before a zero can occur.
This explains why the limit on
the peaks can be so large. At
the same time the tiny Y bound
requires large peaks to be
extremely narrow. These sufficient
limits are mathematical guarantees.
We have not determined the largest
safe peak.

When reflection with conjugation
is preserved, the unique zero is
at 8π exactly. Without reflection
the position can shift within the
stated bound.

## Verify the calculation

Use [440's cut](../440-midpoint/handoff.csv)
and [443's errors](../443-equal/steps.csv).
Both earlier full checks are needed.
[boxes.csv](boxes.csv) records the
final rectangles and [errors.csv](errors.csv)
the bounds for all 320 steps.

The [checker](check.py) verifies the
cover, error transfers and margins
from saved readings by default.
From the repository root run

    python3 -B experiments/449-latezero/check.py --details

for the full independent audit,
including the center values of
all final rectangles, derivatives,
root signs and joins.
