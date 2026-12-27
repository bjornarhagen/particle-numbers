# 350 · Can perfect brightness comparisons see primes?

**Even with no measurement error, the best score tends
to 50%** if we use a bounded number of simple comparisons
and wait at most a fixed power of the range. A comparison
can tell which light is brighter, even by an arbitrarily
small amount. It can report an exact tie too.

The test is balanced. Toss a fair coin to pick one of
two lists, then draw a count uniformly from that list.
Use counts from N through 2N−1. One list contains primes.
The other contains composites left after crossing out
multiples of all primes through ⌊√(10 log₂ N)⌋.
This removes easy clues such as being even.

## What does a perfect comparison buy?

Take N=524,288. The screen stops at 13. Look at 1/17
of a lap when the wave starts. Mix its unit arrow
with another unit arrow pointing right. The brightness,
the squared length of the sum, reaches four exactly
when the wave arrow also points right.

This happens for **5,918 of the 61,928 screened
composites** and none of the 38,635 primes. Say
composite at full brightness and prime otherwise.
The balanced score is **54.78%**. This is the
exact version of [the noisy test in 334](../334-rate/).

Now compare the first light with one made half a
cycle later at radius one. Move the second camera
a little farther around the ring to cancel the
rotation for one chosen count c. Allow every half
step from N through 2N, including the integers.
The camera may see both lists to choose c. It gets
only the brightness comparison on the hidden count.

Here are the [best scores](gates.csv). In the last
two columns we also give away which of ⌊N^(1/4)⌋
equal or nearly equal blocks contains the count.
Both the setting and the decision can change from
block to block.

| N | Full brightness at launch | Best comparison | Full brightness with block | Best comparison with block |
| ---: | ---: | ---: | ---: | ---: |
| 1,024 | 60.82% | 58.45% | 61.71% | 64.44% |
| 8,192 | 57.83% | 54.97% | 57.83% | 58.55% |
| 65,536 | 56.62% | 53.85% | 56.62% | 55.52% |
| 524,288 | 54.78% | 52.65% | 54.78% | 53.51% |

Each row uses one lap divided by the first prime
above the screen. Retuning by block helped the
comparison at all four ranges. Full brightness alone
still won at the larger two.

### What changes if we can report a tie?

At count n the arrow half a cycle later lags by

    v(n) = √(n²+1) − n  turns

up to whole turns. Moving forward by v(c)/c laps adds
n v(c)/c turns. This exactly cancels the lag when n=c.
If n<c the arrow still lags. If n>c it leads. A
shift this small can make the light brighter on one
half of the circle and dimmer on the other. Which
half matters, as does the side of c the count falls on.

Try only noninteger half steps first. This rules out
ties. Adding the integer settings helped in **one
of the 56 [blocks](blocks.csv)**. In the third block
at N=1,024 the best two-answer comparison tied simply
saying prime throughout the block. We can select
one of its 14 composites for c. Say composite at a
tie and prime otherwise. This gains exactly one
composite, enough to reach the three-answer optimum
there. The overall score with blocks rises from
63.93% to 64.44%. In this example the choice of c
already uses the answer for one count.

## Why perfect comparisons have a limit

On the [movie of 331](../331-waits/) allow any positions
and positive radii. Allow the camera to choose again
after each sign. It can compare real polynomials of
fixed bounded degree in the horizontal and vertical
components of a bounded number of arrows, with
arbitrary coefficients. This also covers mixtures
of brightnesses like the [two-look Fibonacci test](../348-golden/).
The comparison count can even be bounded on average
under each list. A wait up to N⁶, or any other fixed
power, still gives the same 50% limit.

Why is this harder to prove than the noisy case?
In the example above, the brightness difference is
always smaller than 4π/N. Approximating both lights
to within a tiny error could turn every comparison
into a tie. The [proof](PLAN.md#separate-the-angles-that-can-stay-close)
keeps exact track of combinations of angles that can
stay close to one another. Within each relevant
residue class, the other angles fill out their circles
the same way on the two lists. We then bound how often
the exact coefficients in a comparison can cross a
given ratio. This controls how often an approximation
can give a wrong sign even when the difference between
the two lights shrinks to zero.

The limit leaves room for different ways of reading a
wave. One exact angle at an irrational launch position
already distinguishes every count if we can use an
arbitrary lookup table. With unlimited waiting even
a single left-or-right test can [store the answers](../345-unitclock/).
The proof here gives no starting N or rate of decay.

Run `python run.py 350` or
`python -B experiments/350-signs/check.py --details`.
The [driver](signs.py) moves the calibration through
the lists, updating the counts for each sign.
The [checker](check.py) uses square-root bounds and
independent sums of the excess probability on each
half circle. All 132 checks passed.
