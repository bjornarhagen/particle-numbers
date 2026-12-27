# 387 · How far can three signs take us?

**Three signs with feedback scored 86.71%
on the smallest list and 58.57% on the
largest.** At N=8,192 the exact mark on
the same three grids identifies every count
that passed the screen. Getting a sign at a
known position leaves much more uncertainty.

## Read one arrow at a time

Draw n in [N,2N) from one of two lists,
each chosen half the time. One contains
primes. The other contains composites after
crossing out multiples of primes through
⌊√(10 log₂ N)⌋. Choose uniformly within
the selected list. Keep n for the whole test.

At x laps around the ring the arrow points
at nx turns. Pick a reference direction t.
The detector returns a plus sign with chance

    [1+v cos(2π(nx−t))]/2.

Each answer uses fresh randomness. At full
visibility v=1, an arrow along the reference
always gives plus, an opposite one gives
minus, and a perpendicular one gives a fair
coin toss. In [385](../385-counts/) the site
was hidden. Here we choose the site ourselves.

## What feedback bought

Use the first three primes p beyond the
screen. Take x=1/p or 2/p, t=0 or 1/4,
and v=1. There are 12 settings. Optimize
using both lists, including the decision
after the last sign. The scores below apply
to those same lists.

| N | One sign | Repeat to three | Three chosen in advance | Three with feedback | Exact mark |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 73.79% | 76.79% | 80.67% | 86.71% | 100% |
| 256 | 59.96% | 61.23% | 67.13% | 73.38% | 100% |
| 1,024 | 58.83% | 60.66% | 61.74% | 63.68% | 100% |
| 8,192 | 54.33% | 55.75% | 56.73% | 58.57% | 100% |

With feedback the second and third settings
can change after previous answers. Two
signs at N=256 already reached 67.13%
with feedback. At N=8,192 the two-sign
scores with and without feedback agreed
at 56.15% to the precision shown.

The exact mark is the residue of n modulo
the product of the three primes. We grant
this reading for free as an upper bound.
At N=8,192 the product is 13·17·19=4,199.
The screen leaves only odd counts. Two
different survivors with the same residue
would differ by at least 2·4,199=8,398,
more than the whole range. Thus each of
the 872 primes and 830 composites has its
own mark. Three signs give only eight
answer sequences, with probabilities that
often overlap across the two lists.

## How many signs do growing lists need?

Use L=log N with natural logs. Allow any
reference direction and any fixed visibility
0<v≤1. Take at most L^α signs with 0<α<1,
including settings chosen after earlier
answers. Allow a common grid of b sites on
each path where log b=o(L) uniformly. When
we can choose the grid under that condition,
the predicted best limiting scores are

    50% for α≤1/2,     1−1/(4α) for α>1/2.

This uses the [real-zero gap (G)](PLAN.md#external-input)
from two October 2026 preprints. We have
not independently verified those proofs.
Without that gap, [older estimates](PLAN.md#what-follows-using-only-older-estimates)
give 50% for O(log L) signs even at arbitrary
positions. They also isolate a possible
source of bias for larger budgets.

For arbitrary positions this study gives
the 50% upper bound below α=1/2 with (G).
It leaves the unrestricted upper bound at
and above 1/2 open. The achievable scores
need no assumption on zeros. For example
at α=3/4 one can approach 2/3 with settings
chosen in advance. Random grid positions
and two reference phases separate any
two marks often enough for a [likelihood
comparison](PLAN.md#read-a-mark-with-many-binary-answers).
This assumes exact positions and unrestricted
computation. A direct comparison uses b
likelihoods, each with one factor per sign.

## Checks

All **259 checks passed**. In the [score
table](scores.csv) we rounded each plus
probability down to a multiple of 2^(−60).
This changes a three-sign optimum by at most
3·2^(−60). The [frequency table](support.csv)
checks how different frequencies combine
when restricting residues to units. For
example, at position 1/121 the nonconstant
character still averages to zero on the
units. Both the full sum and the sum over
multiples of 11 vanish.

Run `python run.py 387` and
`python -B experiments/387-arrows/check.py --details`.
The [driver](arrows.py) uses cosines and
absolute differences between the two laws.
The [checker](check.py) uses sines and counts
the smaller probability as an error. Both
enclose the trigonometric values with rational
bounds. These finite checks do not establish
the limiting estimates.
