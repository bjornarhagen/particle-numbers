# 423 · Is the count even or odd?

**Three diameters suffice** if we
measure the direction of one arrow
relative to its opposite. Each report
can be off by almost 30°. If we keep
only how closely the arrows line up,
even a thousand diameters can fail.

Here a frozen wave makes a positive
integer number of turns in one lap.
Its speed can vary continuously by
up to one turn per lap from its mean
but must stay positive. We know
neither the starting direction nor
an upper bound on the count. We can
choose exact positions in advance.

## A recipe with six arrows

1. Mark six equally spaced places.
   Number them 0 through 5 in order.
2. Read the signed angle from arrow
   0 to arrow 3, from 1 to 4, then
   from 2 to 5. Use a common sense
   of positive rotation.
3. Add a fourth angle by reversing
   the first reading. **Reuse** that
   reading so its error reverses too.
4. Starting with the first angle,
   go the shorter way at each step.
   Keep the running angle, including
   complete turns.
5. Add the first and last running
   angles. The sum is a whole number
   of turns. Use its parity.

For example, suppose the three
readings are 330°, 90° and 150°.
The reversed first angle is 30°.

| Pair | Reading | Running angle |
| --- | ---: | ---: |
| 0 to 3 | 330° | 330° |
| 1 to 4 | 90° | 450° |
| 2 to 5 | 150° | 510° |
| 3 to 0 | 30° | 390° |

The sum is 720°, so the count is
**even**. Dropping the extra 360°
at the end would give the wrong answer.

Why does this work? The relative
angle over half a lap is half the
total winding plus a correction.
Moving each end by 1/6 lap changes
that correction by at most 1/3 turn
or 120°. With a common error bound
below 30° per comparison, the change
including both errors stays below
180°. That makes the shorter step
unambiguous. Reversing the first
pair cancels the correction and the
measurement error in the sum. Choosing
another whole turn at the start
changes the sum by two turns.

The bound is sharp. At **exactly**
30° opposite parities can give all
the same reports. Two diameters
cannot guarantee parity even with
exact relative angles. With four
equally spaced diameters any error
bound below 45° works. The [general
test](PLAN.md#keeping-the-relative-directions)
depends on the largest gap.

## Why a dot product loses information

For unit arrows the dot product is
the cosine of their relative angle.
It cannot tell +60° from −60°. An
even wave can give a correction of
60° and an odd wave a correction
of 120°. The odd wave already has
an extra 180° from the half lap.
The two readings match in cosine.

The [counterexample](PLAN.md#even-all-the-real-readings-can-fail)
makes this happen simultaneously at
any finite set of diameters. As the
diameter moves, let the size of one
correction rise and fall in a triangle
between 0° and 180°. Shift the second
triangle so the sizes always add to
180°. Round the corners between
samples. This gives two waves with
continuous speeds and opposite
parities whose dot products match
at **every chosen site**.

An exact average over all diameters
still works. Rounding the corners
makes a difference to that average,
however small. A positive result
means even and a negative result odd.
There is no uniform margin for error.

## What if the speed varies less?

At a maximum speed error δ strictly
below one turn per lap, two perpendicular
diameters suffice even with dot
products. Average them. The guaranteed
distance from zero is cos²(πδ/2).
At δ=2/3 this gives **1/4**.
At δ=.99 it falls to about .000247.

For 0<δ<1 and any fixed number of
diameters above one, [equal spacing
and equal weights](PLAN.md#which-diameters-and-weights)
give the best possible margin among
positive weighted averages. At δ=.99
ten diameters still deliver less
than 99% of the continuous margin.
Twenty-one clear that mark.

We also tried [all 6,435 ways](designs.csv)
to put eight units of weight on eight
possible diameters. Of the 1,176
assignments using exactly three
diameters, 424 had positive margin at
δ=2/3. Another 72 had zero margin but
still gave certainty with exact
measurements. For those designs the
worst triangle needs a sharp corner
at a sampled site. No allowed wave
reaches that limit.

The [driver](diameters.py) and
[independent checker](check.py)
agreed on these designs, the 64
[regular-grid tests](margins.csv),
and the common reports and recovery
examples. All predictions passed.
From the project root run
`python run.py 423` for a fresh
calculation or
`python -B experiments/423-diameters/check.py --details`
to verify the saved results.
