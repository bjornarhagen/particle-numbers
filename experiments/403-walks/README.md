# 403 · Can irregular sites beat an equal grid?

**There is a condition under which the
answer is no in the large-list limit.**
Even if you can place the sites anywhere,
an equally spaced grid can get within
a vanishing error of the best balanced
accuracy. The condition concerns how
close certain real zeros of Dirichlet
L-functions can get to one.

This extends [400](../400-ports/) to
arbitrary positions throughout the
range log s=o(log N), where s is the
number of sites allowed. This means
s eventually grows more slowly than
every positive power of N. It allows
fixed s too. The result leaves room
for a benefit from moving sites on
a particular finite list.

## What the sorter can do

Take primes and screened composites in
[N,2N). The screen excludes multiples
of primes through ⌊√(10 log₂ N)⌋.
Choose either list with equal chances,
then a count n uniformly in that list.

A wave turns n times at a steady rate
around the ring. Take a single pure
state across up to s sites. The fraction
of power assigned to each site is up
to us. One projection routes the wave
to two ports. The probability of each
answer equals the power in that port.
We know both lists when we choose the
equipment. Settings, computation and
precision are free. We count only sites.

For example put L=log N and allow
s=⌊exp(L^α)⌋ sites. Here are the
[limiting scores and bounds](PLAN.md#instrument-and-prediction)
for fixed α. The grid scores are reachable
using older results alone.

| α | Grid score and best score with (G) | Upper bound using older estimates alone |
| ---: | ---: | ---: |
| 1/3 | 50% | 75% |
| 1/2 | 50% | 75% |
| 3/4 | 66⅔% | 83⅓% |

The grid identifies a remainder of n.
That lets it exclude more small prime
multiples beyond the original screen.
If the extra screen keeps fraction ρ
of the survivors, accepting all remaining
counts as prime gives 1−ρ/2 up to an
error tending to zero. The fraction
depends on the site budget and can vary
along the sequence of intervals.

## What could change that answer?

[Condition (G)](PLAN.md#external-input)
asks for a uniform lower bound greater
than zero on (1−β) log f for the indicated
real zeros β of conductor f. Recent
preprints by [Banks](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr](https://arxiv.org/pdf/2610.21099#page=1)
state this gap. They use related arguments.
We have not independently verified those
proofs.

Older estimates allow one possible extra
bias on each list. If the conductor is
small enough, an equal grid could also
read that bias. In particular, if (G)
fails, there are sequences of intervals
and budgets on which the best accuracy
would exceed 1−ρ/2 by a positive amount.
So the formula for **all** these sequences
is [equivalent to (G)](PLAN.md#when-would-the-extra-term-matter).
This converse allows varying growth rates.
It gives no such equivalence for any one
fixed row in the table.

## Why a walk helps

Every pair of sites contributes a phase
difference. Some gaps between sites are
very close to fractions of a lap. These
are the pairs that might add extra
information. To bound their joint effect,
[the proof](PLAN.md#which-pairs-of-sites-can-interact)
groups the sites into short arcs and
joins groups with such gaps by edges.

We want to direct the edges so the sum
of **squared** weights leaving each group
is small. This works because the parts
of the state on different groups are
orthogonal. Together they share just
one unit of power.

If no group had a small sum, we could
walk along many edges, with a substantial
total weight left even after excluding
steps that reuse too many primes. Adding
the fractions along a walk then leaves
a large denominator. A given endpoint
allows just one such sum, with too little
weight to account for all those walks.
So we can find a group with a small sum,
point its remaining edges outward and
remove it. Repeat until none are left.

## What the small graphs verified

The [four graphs](PLAN.md#finite-checks-before-scoring)
use fractions built from 7, 11, 13 and
17. The table shows maximum sums around
a vertex and counts of walks from cell
zero. A walk completes when the product
of its edge denominators reaches 256.
It ends early if no next step passes
the test for repeated primes.

| Graph | Raw | Squared | Squared outward | Completed | Dead ends |
| --- | ---: | ---: | ---: | ---: | ---: |
| Single-prime fractions | 4 | .413 | .167 | 0 | 44 |
| Subset sums | .477 | .049 | .049 | 77 | 0 |
| Partial sums with offsets | 2.480 | .341 | .139 | 1,120 | 0 |
| All multiples of 1/77 | 3 | .283 | .283 | 0 | 180 |

On the first graph the maximum drops
from 4 to 1/6. On the last graph every
vertex starts with the same sum. All
the first vertex's edges point outward,
so directing edges gives no further
saving there. See [exact sums](weights.csv).

Two examples explain why counting walks
needs care.

* In the second graph step from zero to
  1/7, then to 1/11+1/13+1/17. The second
  step uses 7 again and cancels it in
  the total. The final denominator is
  still 2,431. Two completed walks lost
  a prime this way.
* In the third graph one list of three
  shifts reaches cell 236,416 by **61
  routes**. The two intermediate offsets
  can each run from −4 to 4, provided
  their difference has magnitude at most
  four. The proof counts this multiplicity.

[All 549 totals by endpoint and length](paths.csv)
agreed in two calculations. The 587 checks
and predictions had no misses or unresolved
cases. These finite tests exercise the
counting argument. They examine no
L-function zeros and cannot decide (G).

## How to check

From the project root run

```sh
python run.py 403
python -B experiments/403-walks/check.py --details
```

The [driver](walks.py) follows every
permitted walk. The [checker](check.py)
uses separate residues for each prime
and enumerates routes by endpoint. Both
use only the Python standard library.
