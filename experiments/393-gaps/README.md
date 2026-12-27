# 393 · How many sites does one perfect prime answer cost?

**At N=65,536 a perfect sorter needs
65,534 sites for the full interval, or
32,761 with the screen.** Both are exact
minima, even allowing arbitrary positions,
unequal weights and a device built with
all the labels already known.

## What the sorter does

Take one pure wave with count n in [N,2N).
At y laps its phase advances by ny turns.
Collect the wave at several sites, with
positive weights adding to one. A fixed
orthogonal projection sends the collected
state to two ports. As in [311](../311-sorter/)
require **all** the power at the prime port
for every allowed prime and none there for
every allowed composite. A single random
port reading would then always be right.

This counts sites only. Preparation, setting
precision and routing are free. Reading a
fractional power exactly and applying a
threshold would be a different experiment.
The bounds also leave open what happens
if some answers may be wrong.

The full promise allows every count. The
screen removes multiples of primes through
⌊√(10 log₂ N)⌋. At N=65,536 these primes
are 2, 3, 5, 7 and 11. The screen keeps
5,709 primes and 7,911 composites. Even
though that leaves just 13,620 possible
inputs, the sorter needs 32,761 sites.

## Why so many?

States sent to different ports must be
orthogonal. Their inner product depends
only on the difference of their counts.
Write down every positive distance between
a prime and a composite. After screening,
divide all distances by two, since all
survivors are odd. Call the resulting set
D, and let m be its first missing positive
integer.

Because 1 through m−1 all occur, we can
form **m mutually orthogonal vectors** by
taking consecutive phase steps, even if
the corresponding counts never appear
on the promised lists. The space needs
at least m dimensions, one per site.

At exactly m sites the [orthogonality
argument](PLAN.md#every-missing-gap-gives-a-candidate)
forces equal weights and equally spaced
marks, doubling the positions first in
the screened version. This works if and
only if D contains no multiple of m. At
N=65,536 the first missing values are
65,534 and 32,761, respectively. In each
case twice that value already exceeds
every gap.

For large N this always happens. The
[proof using primes in short intervals](PLAN.md#a-gap-near-the-width-of-the-interval)
shows the minimum is within O(N^(7/12+ε))
of N on the full interval and of ⌈N/2⌉
after screening, for every fixed ε>0.
It uses [Thorner and Zaman, Theorem 1.1
and Remark 1.2](https://arxiv.org/pdf/2108.10878v2#page=1).
It needs no recent real-zero gap assumption.

## Three minima left open

The [60 results](sites.csv) determine
57 exact minima. The remaining three
are all screened.

| N | First missing m | Lower bound | Smallest working regular grid |
| ---: | ---: | ---: | ---: |
| 127 | 17 | 18 | 22 |
| 128 | 17 | 18 | 22 |
| 129 | 17 | 18 | 38 |

Each contains the scaled gap 34, ruling
out 17 sites. At N=128 this gap comes
for example from the prime 211 and the
composite 143. They differ by 68. The
full list there needs exactly 120 sites.

The [two small examples](cases.csv) show
why the upper bound needs care. With just
7, 9 and 10, two sites cannot cancel both
gaps 2 and 3. The smallest working regular
grid has four sites. Yet three sites at
0 and ±1/5 with weights proportional to
(1+√5)/2, 1 and 1 cancel both gaps
exactly. Restricting the search to regular
grids can miss a smaller design.

**Later result.** [Study 398](../398-sorter/)
settled all three open rows. The minima
are 22, 22 and 38 respectively, even
allowing arbitrary positions and weights.

## Reproduce the checks

Run `python run.py 393` and
`python -B experiments/393-gaps/check.py --details`.
The [driver](gaps.py) shifts bit sets.
The [checker](check.py) multiplies two
integers whose digits represent the lists
and reads off the pair counts by distance.
All 354 checks passed. These verify the
finite examples. The general bounds need
separate proof review.
