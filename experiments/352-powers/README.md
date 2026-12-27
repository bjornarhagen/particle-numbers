# 352 · Can a few lights recognize squares?

**No fixed number of simple brightness comparisons in
this movie can recognize all squares** as the range
grows. The camera can wait any fixed power of the
range. It can detect arbitrarily small differences
and exact ties. It can choose its next settings after
each answer. The same limit holds for cubes and all
other fixed integer powers from two up.

The camera knows the range N through 2N−1. It gets
no narrower location for free. This matters because
over a [short enough interval](../353-root/PLAN.md)
a suitably chosen movie can track a root much more closely.

## Which two lists should we compare?

At a quarter lap the launch arrow points right for
every multiple of four. Half the squares do that in
the long run. None of the counts one higher do.
With a fair choice between a square and its neighbor,
this one clue scores **75%** in the limit.

To make a harder pair, pick a root k. Use k² on one
list and k²+M on the other. Keep both counts in the
range. Choose k uniformly from the eligible roots and
pick the list by tossing a fair coin. For example
with N=16,777,216 take M=24. There are 1,697 pairs,
starting with 4,096² and 4,096²+24. Every pair has
identical arrows at a quarter lap.

For r-th powers put K=N^(1/r). Take the largest
factorial M with M²≤K. This stays below the gap to
the next power. Eventually each fixed denominator
divides M, so at any fixed rational fraction of a lap
the two starting arrows eventually coincide.

The [proof](PLAN.md#when-can-an-average-arrow-stay-long)
shows the **best score on these lists tends to 50%**,
even with positions, radii and times chosen anew for
each range. Thus a rule that gets every count right
cannot work within the stated budget. Comparing powers
against all nonpowers chosen uniformly is a different
test. The quarter-lap clue illustrates why the choice
of lists matters.

## How much can one bright region tell us?

We tested launch positions 1/q of a lap for q=2
through 31. The possible directions form q equally
spaced marks. Mixing with a reference arrow and taking
a brightness threshold lets us select any one arc.
Compare that with allowing a separate yes or no at
each mark. On this finite menu those decisions fit
in one trigonometric comparison of degree at most 15.
Both rules may use both lists in choosing their settings.

Here are the [best scores](best.csv) in the two menus.
Each entry gives accuracy followed by the smallest
winning denominator. The [position table](positions.csv)
also includes full-period predictions.

| K | M | Power | Best arc | Separate decisions |
| ---: | ---: | :--- | ---: | ---: |
| 256 | 6 | Square | 100% at 4 | 100% at 4 |
| 256 | 6 | Cube | 100% at 9 | 100% at 9 |
| 256 | 6 | Fourth | 100% at 4 | 100% at 4 |
| 4,096 | 24 | Square | 78.58% at 7 | 92.02% at 25 |
| 4,096 | 24 | Cube | 100% at 7 | 100% at 7 |
| 4,096 | 24 | Fourth | 100% at 16 | 100% at 16 |
| 65,536 | 120 | Square | 75.00% at 16 | 78.57% at 21 |
| 65,536 | 120 | Cube | 100% at 9 | 100% at 9 |
| 65,536 | 120 | Fourth | 100% at 16 | 100% at 16 |
| 1,048,576 | 720 | Square | 77.27% at 11 | 78.57% at 21 |
| 1,048,576 | 720 | Cube | 71.43% at 7 | 92.31% at 13 |
| 1,048,576 | 720 | Fourth | 88.24% at 17 | 100% at 17 |

### Why ten predictions missed

We guessed the first q that does not divide M would
give the best arc. **That missed in nine of twelve
cases.** Here is an explanation found after scoring.
Take cubes with K=4,096 and M=24. At 1/5 lap every
pair of arrows differs. Yet as k runs through five
consecutive integers, the cubes visit all five marks
once. So do their shifts. The 1,065 pairs give
exactly 213 such groups, leaving a score of 50%.

At 1/7 lap the cubes land only at marks 6, 0 and 1.
Adding 24 moves them to marks 2, 3 and 4. A single
arc around zero separates the two lists perfectly.

We also guessed one arc could capture at least two
thirds of the best advantage above 50%. **The largest
cube test missed.** Its best arc captured only 50.65%
of that advantage. At 1/13 lap, over thirteen consecutive
roots, the mark counts are

| Mark | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cubes | 1 | 3 | 0 | 0 | 0 | 3 | 0 | 0 | 3 | 0 | 0 | 0 | 3 |
| Cubes plus 720 | 3 | 0 | 0 | 0 | 3 | 1 | 3 | 0 | 0 | 0 | 3 | 0 | 0 |

Call marks 1, 5, 8 and 12 cubes. Only two of the 26
answers are wrong, giving 12/13. Those marks are
scattered. The best single arc at this position gets
17/26 over a period. Even after moving to 1/7 lap
it reaches only 5/7 over a period. The partial last
period changes the scores by less than 0.01 percentage
point here.

## What about the whole movie?

Use a bounded number of [the exact comparisons of
350](../350-signs/PLAN.md#what-comes-back-from-the-camera).
Each can use a polynomial of fixed bounded degree in
the components of a bounded number of unit arrows, with
arbitrary coefficients. Any positive radii are allowed.
The number of comparisons can even be bounded on
average under each list.

The difficulty is that cameras at almost the same
radius can give nearly identical angles. Subtracting
them can reveal a much smaller pattern. The [proof](PLAN.md#a-useful-basis-for-all-radii)
keeps track of those differences as the radii approach
one another. It separates parts that can stay close
to rational patterns from parts that spread around
the circle. The close parts use the same exact
functions of position in the range on both lists.
The spreading parts have the same limiting distribution.
The exact sign argument in 350 then handles small
brightness differences and ties. There is no estimate
here of when scores must fall below any given target.

[297](../297-square/) uses a growing collection of
reference waves. [345](../345-unitclock/) permits
unlimited waiting. Each relaxes a different restriction.

Run `python run.py 352` or
`python -B experiments/352-powers/check.py --details`.
The [driver](powers.py) counts full periods and their
remaining parts. The [checker](check.py) counts marks
directly and uses running totals to find the best arc.
They agreed on all 360 positions and 12 summaries.
Of the checks, 1,949 passed and ten predictions missed.
None were unresolved.
