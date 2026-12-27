# 356 · How much does the block tell the camera?

**The same hint can be worth nothing by itself and
make one light completely reliable.** Take N=2⁴⁰,
just over a trillion. Our first list contains 434,335
squares in the range from N through 2N−1. The second
list adds 720 to each of them. Choose a list by tossing
a fair coin, then draw a uniform count from it.

Split the range into equal or nearly equal blocks.
Give the camera the block containing the count.
Compare the hint alone with using it to set the
[one light in 353](../353-root/).

| Blocks | Best score from block alone | Squares detected with the light | Score with the light |
| ---: | ---: | ---: | ---: |
| 32 | 50% | 30,306 | 53.49% |
| 40 | 50% | 37,907 | 54.36% |
| 1,024 | 50% | 434,335 | 100% |

In all three tests **every pair stayed together** in
one block. The block could never tell the camera which
member of the pair it saw. But it did tell the camera
how to set its radius, position, time and reference.
With 1,024 blocks the relative angle stayed close to
the square root throughout each block. With 40 blocks
it drifted too far. The camera rejected every shifted
count in all three tests.

## Is there a minimum number of blocks?

The number needed depends on how many arrows we can
use. Here is the boundary for [the paired test](../352-powers/).
As N grows, shift each square by the largest factorial
whose square is at most √N. Keep pairs with both
counts in the range. For other r-th powers replace
√N by the r-th root of N.

* If the number of blocks grows more slowly than
  every positive power of N, the best accuracy with
  a bounded number of simple comparisons tends to
  50%. Even choosing log₂ N blocks, as in the
  40-block example, falls on this side.
* Pick **any** fixed positive exponent below one.
  Raise N to that power and round up for the number
  of equal or nearly equal blocks. With enough
  arrows in [one comparison](../354-quadrature/),
  the camera recognizes every power of the chosen
  kind throughout the range for all sufficiently
  large N. The number of arrows stays fixed as N
  grows. It can depend on the exponent.

The 1,024-block setting uses N^(1/4) blocks.
With N^(1/8) blocks, 32 at this range, **the same
one-light design** misses most squares. Combining
more arrows can help on that schedule.

## Can the camera choose the cuts?

Yes. The [lower bound](PLAN.md#let-the-camera-ask-where-to-look)
even allows new partitions after earlier answers.
A location question with B intervals costs log₂ B
bits. Count the full menu on the path taken. Thus
a choice among 1,024 blocks costs ten bits, even
if some answers occur much more often than others.

The camera can use [exact comparisons](../350-signs/)
with arbitrary coefficients, positive radii and
waiting times up to any fixed power of N. Each
comparison can mix a bounded number of arrows with
a polynomial of bounded degree in their components.
If the average number of comparisons stays bounded
on each list, a sustained advantage requires at
least a positive fraction of log₂ N location bits
on average on each list. The fraction may depend
on the camera and the advantage.

The camera could learn the block itself with extra
comparisons. Look at 1/(4N) of a lap at launch.
The angle increases from a quarter turn to just
under half a turn across the range. Brightness
against a right-pointing arrow decreases strictly.
Ten yes-or-no comparisons can find one of 1,024
blocks by halving the possibilities each time.
The lower bound above assumes a bounded average
number of comparisons. It leaves open how many
extra comparisons are really needed without a hint.

## What if we only see the block?

With H pairs and B≤2H blocks, even choosing the
boundaries after seeing both lists gives at most

    1/2 + ⌊B/2⌋/(2H)

accuracy from the hint alone. The labels alternate
in order of count. Any interval can favor one list
by at most one count, and the total excesses must
cancel. Isolating the first B−1 counts in separate
intervals attains this bound.

At N=2⁴⁰ we could separate every pair with 868,670
chosen blocks. Using the same number of equal or
nearly equal blocks split only **245 pairs**. This
gave just 50.03% accuracy.

Run `python run.py 356` or
`python -B experiments/356-blocks/check.py --details`.
The [driver](blocks.py) places pairs into blocks and
compares angles by squaring. The [checker](check.py)
counts up to each cut and finds how far into each
block the movie still works. The two agreed on
[20 partitions](split.csv) and [12 movie tests](scales.csv).
All 120 checks passed.
