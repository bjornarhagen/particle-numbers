# 265 · Three axes in a plane can miss a phase turn

**Four fixed directions are necessary and sufficient** for the
five angular momentum probabilities per direction to determine
whether a pure d orbital winds on a chosen great circle. Assume
exact probabilities and a wave that never vanishes on that circle.
Four also determine the sign when it turns.

The construction in [255](../255-seven/) needs only two moments
from each distribution. For the lower bound, [261](../261-outcomes/)
handles any three directions that include the target normal.
[264](../264-offaxis/) treats three directions spanning space with
a different target. Here we handle the remaining case of three
directions in a plane. Any repeated axes can be completed to a triple.

## A concrete ambiguity

Take measurement axes in the xy plane at angles 0, π/3 and −π/3.
Ask about winding on the equator, with normal z. Use the basis

    x²−y²,  2xy,  x²+y²−2z²,  2ixz,  2iyz.

The following two lists of coefficients give the same probability
for each of the five outcomes on each axis. They have the same
norm, so divide both waves by that norm.

    (−5/4, i,   1, −2+i√2, i),
    (−3/4, i√2, 1, −2+i,   i√2).

Only the first three coefficients appear on the equator. The real
part there is 1−(5/4)cos(2θ) for the first wave and 1−(3/4)cos(2θ)
for the second, up to the common factor. The imaginary parts are
positive multiples of sin(2θ). Both traces are ellipses drawn twice.
Only the first encloses zero. Their winding magnitudes are **two
and zero**.

## Why this works for every triple in the plane

For any target normal at an intermediate angle to the plane,
reflection across the plane followed by conjugation preserves all
the measurements and can change whether the target ellipse encloses
zero. This argument alone fails when the target normal lies in the
plane or is perpendicular to it. In either position the reflection
preserves the target circle.

For these two cases, view each complex coefficient as a real vector
of length two. The difference L of the two matrices of dot products
is enough to test equality of the measurements. The
[construction](PLAN.md#probability-contrasts-in-the-plane) chooses
L to pass every test at the three measured directions while leaving
freedom to split it into two states with different windings.

* With the target normal in the plane, L can separate the first
  three and last two coordinates into independent blocks. The
  target uses rows from both. Adjust the split to put the two
  winding tests on opposite sides of zero.
* With the target normal perpendicular to the plane, the same block
  choice loses a required independent row. The
  [mixed block](PLAN.md#choose-the-mixed-block) restores it.
  Vary the other blocks continuously until L is singular with two
  positive and two negative eigenvalues. This supplies two pairs
  of real and imaginary parts. One exceptional geometry needs its
  own matrix and has an explicit pair in the plan.

This conclusion concerns three directions fixed before seeing the
probabilities. It gives no lower bound for adaptive choices.

## Tests

All [35 rational triples](cases.csv) passed both constructions.
In the plane, three symmetric triples had to exclude the choice
of zero as the distinguished cotangent. They were (−a,0,a) for
a equal to 1/2, 1 or 2. Another choice worked for each. The
powers of two in both searches never exceeded 8. In the
perpendicular case the computation certifies the sign reversal
or a zero of the determinant, without approximating a root.

All [13 controls](controls.csv) passed. The equatorial winding
tests for the pair above gave 9/16 and −7/8. At the exceptional
triple they gave −4 and 16/5. The four intermediate-angle tests
each found a strict pair. The two deliberately excluded frames
gave none with that recipe.

The two explicit pairs guided the plan. The rational grid had no
scoring pilot. The tests check the algebra of the examples and
constructions. The universal result uses the proof in [the
plan](PLAN.md).

Run `python run.py 265` and
`python -B experiments/265-coplanar/check.py --replay --details`.
Both implementations used exact arithmetic and agreed on all rows.
