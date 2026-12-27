# 433 · Three turns can look exactly like four

**A dim half of the ring can hide
a whole turn from the average step.**
At 400 sites we found two waves,
one making three turns and one
making four, with identical complex
averages. Every arrow has positive
length. The measurement can be exact.

## One picture, one average

Look at one frozen wave. Read the
arrow at each of 400 equally spaced
places. These are positions in the
picture. There is no waiting time
between observations.

Each neighboring pair defines a
cell. Multiply the next arrow by
the complex conjugate of this one.
The resulting arrow has

* the change in angle across the cell,
* the product of the two lengths.

Average the 400 resulting arrows,
including the step back to the first
site. Only this average goes to the
decision rule. The individual arrow
angles and the separate products
are unavailable.

## How three and four come together

Take a wave with one long bright
stretch and one dip. Use the
[length profile](profiles.csv)
with `y8=10`. The shortest arrow
has length about .484 and the
longest about 1.432. The mean
squared length over the lap is one.

At 400 sites the bright half contributes
about 80% of the weight in the
[average step](limits.csv). Use the
same lengths on both waves. Change
the speed on each cell as follows.
Speed here means turns per lap of
position around the ring.

| True count | Average speed on each bright cell | Average speed on each dim cell |
| ---: | ---: | ---: |
| 3 | 3 + c | 3 − c |
| 4 | 4 − c | 4 + c |

Use c about **.834**. Each half
has 200 cells, so the total counts
remain three and four. The speed can
vary continuously within each cell
to give these averages while never
departing from the count by more
than one turn per lap.

At steady speed, one whole turn
gives .90° per step. Three turns give
2.70° and four give 3.60°.
With the right c both averages
point at **3.15°**. They have the
same length because the two sets
of weighted steps are mirror images
across that direction. Even a rule
asking only for the prime label
cannot separate them.

To get c exactly, take a=2π/400
in radians. Let D_J be the difference
between bright and dim weights divided
by their sum. Here D_J is about .599399.
Set c=atan(tan(a/2)/D_J)/a. This
is the crossing certified by the
[mirrored pair test](PLAN.md#finite-tests-before-scoring).

## How much length change is safe?

Let K bound the root mean square
rate of change of length with
position. This allows at most K²/2
in the part of the spatial energy
that comes from changing length.
The example uses K about 2.208.

The [proof](PLAN.md#why-one-dip-suffices)
finds how far the powers of the
brightest and dimmest halves can
differ at each K. Call the limiting
difference D. One dip suffices
to approach the worst case.
With many sites, the count inferred
from the average step can shift
by up to D times the allowed change
in speed. Half a count brings two
neighbors together.

The table gives the limiting speed
allowance in turns per lap with
an exact average. Entries are
rounded. Strictly below the limit
the count is certain on large enough
grids. Strictly above it, different
labels can give identical results.

| Length budget K | Power difference D | Speed allowance 1/(2D) |
| ---: | ---: | ---: |
| .531 | .153 | 3.27 |
| 1.076 | .306 | 1.63 |
| 1.663 | .464 | 1.08 |
| 2.208 | .599 | .83 |
| 2π or more | 1 | .50 |

At a finite grid size we give two
bounds. For example, use the budget
from `y8=8` and allow a speed change
of one. At 400 sites the exact
average always works. Allowing
complex error up to 1/400 in that
average lets three turns and four
coincide. At 64 sites the bounds
leave even the exact case open.

## A repair for exact samples

Divide **each site arrow** by its
length before forming any products.
Then every step counts equally.
At 400 sites we recover the speed
limit of about 35.754 in
[428](../428-neighbors/) for an
exact average and counts up to 100.
Dividing the final average by its
length cannot separate the identical
answers in the example.

This repair uses the individual
arrows at full precision. An error
as small as a dim arrow's length
can erase it. At K≥π the budget
alone gives no positive lower bound
on that length.

## Checks

The [driver](amplitudes.py) and
[checker](check.py) agreed on all
16 profiles and 64 grid cases.
One used closed formulas for sums
on a quarter of the ring. The other
computed each product directly.
All forecasts passed.

In [limits.csv](limits.csv) the
last two columns give the results
with an exact average and with
error up to 1/J on J sites.
A 1 means certainty, −1 means a
collision is possible, and 0 leaves
a gap between bounds.

From the project root use standard Python.

```sh
python run.py 433
python -B experiments/433-amplitudes/check.py --details
```
