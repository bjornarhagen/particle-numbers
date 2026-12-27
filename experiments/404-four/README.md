# 404 · Can four readings give 90% accuracy?

**Yes. The best rule gets about 90.02%
right. Its first three answers look exactly
like three fair coin tosses, whichever
sign is true.** They help aim the fourth
reading, which gives the decision.

Take a wave making one turn. We want
to tell +1 from −1. As in [394](../394-shared/),
compare the wave with a rotated copy.
The center is exact. The rotation is
off by an unknown angle, uniform over
one full turn. That error stays the
same for all four readings. There is
no extra angle error on each reading.

## Try it on paper

Each comparison has two settings, a
rotation x and a reference phase t.
Think of choosing two headings on a
compass. The unknown rotation error
determines a hidden arrow. A reading
gives + or −. Its mean is the cosine
of the angle between the arrow and
the heading for the true sign.

Both headings are under our control.
To use α for +1 and β for −1, set
x=(α+β)/2 and t=(β−α)/2. We use
0° for east and 90° for north.

1. Point east for both signs.
2. Point north for both signs. Draw
   a diagonal using the two answers.
   The first chooses east (+) or west
   (−), the second north (+) or south
   (−).
3. Turn that diagonal 90° counterclockwise
   for both signs. If the answer is +,
   turn the original diagonal partway
   toward this new heading. If it is −,
   turn it the same amount clockwise.
   The ideal turn is arctan(3√2/8),
   about 28°.
4. Use the adjusted diagonal for +1
   and its opposite for −1. Report
   the fourth answer as the sign.

For example, suppose the answers are
**+, −, +**. Start from southeast,
45° below east. The third comparison
points northeast. Its positive answer
moves the diagonal up to about 17°
below east. Now compare that heading
against its opposite. A fourth answer
of − means we pick −1.

## Why does this work?

The first three comparisons use the same
heading for both signs. Their answers
can tell us about the hidden arrow even
though they give no clue to the sign.
After the first two the average possible
arrow points along the diagonal and has
length 1/√2. The third answer adds
a perpendicular component of length
3/8. The resulting average has length
√41/8. Pointing along it for +1 and
against it for −1 gives success

    1/2 + √41/16 ≈ 90.01953%.

The [proof](PLAN.md) also rules out a
better use of the readings. It works
backward from the last question. After
any three answers we can either stick
with the sign that already looks more
likely or use our best aim for each
sign on the last reading. Comparing
all ways of making that choice reduces
to six functions of one variable. Every
best strategy needs feedback and leaves
the sign completely unknown until the
fourth answer.

The score is the same for both signs.
It even works for every fixed initial
offset if we add the same random rotation
to all four settings x. Choose from
0°, 72°, 144°, 216°, 288° with equal
probability. These five shifts give
exactly the same chances for all answer
sequences as the uniform error.

## How close is a simpler rule?

Use one unit along the diagonal and
add a fraction of a unit sideways,
in the direction chosen by answer three.
Call the fraction the slope.

| Slope | Success |
| ---: | ---: |
| 0 | 85.35534% |
| 1/2 | 90.00803% |
| 17/32 | 90.01952% |
| 543/1024 | 90.01953% |

At slope zero the third answer goes
unused. That reproduces the [best score
for three readings](../394-shared/README.md#best-possible-with-three-looks).
Even 1/2 clears 90%. With 17/32 we
lose less than one correct answer per
million in expectation compared with
the ideal slope.

The [slope comparisons](angles.csv)
give the best and second best numerator
at each denominator tested. The
[branch bounds](branches.csv) check
the six functions on successively finer
grids. Both tables use outward rounding
in trillionths for scores or bounds.
The branch bounds are intermediate
quantities in the proof, so they can
exceed one.

## Reproduce

From the project root run `python run.py 404`
or independently check the saved tables
with `python -B experiments/404-four/check.py --details`.
Both use standard Python. The two methods
agreed on all 60 branch bounds and 13
slope comparisons. All forecasts passed.
