# 400 · What can one imperfect sorter learn?

**With 22 evenly spaced sites on half
a lap, one sorter gets 47/48 right at
N=129.** It always misses the prime 257.
Getting every allowed count right takes
at least 38 sites by [398](../398-sorter/).

## One reading, one possible mistake

Choose a prime or a screened composite
with equal chances. Then choose uniformly
from that list in [N,2N). The screen
removes multiples of primes through
⌊√(10 log₂ N)⌋. Collect one pure wave
of that count at the chosen sites. A
fixed orthogonal projection sends some
of its power to the prime port. Read
that port with probability equal to its
share of power. Both lists are known
when designing the sorter.

The score is **balanced accuracy**, the
mean of the two class success rates. It
can hide a 100% error rate on one count.
A guarantee on every count separately
would be stronger.

At N=129 the 24 primes and seven screened
composites are all odd. With q equally
weighted sites at j/(2q) laps, the state
identifies (n−1)/2 modulo q. At q=22,
257 and 169 coincide because their
difference is 88. Routing that mode to
the composite port costs one of 24 prime
answers. The other option costs one of
seven composite answers. The first choice
is cheaper, giving 97.92% overall.

## What an extra site buys

We searched all these regular grids up to
the first perfect one. For the 872 primes
and 830 screened composites at N=8,192,
the [least grid sizes](grids.csv) were

| Target | Sites | Missed primes | Missed composites | Score |
| ---: | ---: | ---: | ---: | ---: |
| 75% | 494 | 233 | 176 | 76.04% |
| 90% | 1,612 | 172 | 0 | 90.14% |
| 95% | 2,108 | 87 | 0 | 95.01% |
| 99% | 3,743 | 17 | 0 | 99.03% |
| 100% | 4,070 | 0 | 0 | 100% |

These minima apply to that family of
grids. The perfect minimum also holds
for arbitrary positions by [393](../393-gaps/).
We count sites, allowing free preparation,
arbitrary precision and routing.

### The one missed forecast

We expected the 99% target to take fewer
than 90% of the perfect grid's sites.
It took 91.97%. Once q exceeds 2,048,
each mode contains at most two counts.
Every mode containing both labels then
costs exactly one prime error, since the
prime list is slightly longer. To reach
99% we can afford at most 17 such pairs.

A further count after scoring explains
the miss. For each q from 2,049 through
3,662, count pairs n and n+2q on opposite
lists. The smallest total is 23, still
too many. Even at q=3,663 there are 59.
At q=3,743 just 17 pairs remain, including
the prime 8,221 with the composite 15,707.
The grid sizes that work need not be
consecutive.

### Can we move just two sites?

With two sites, the [best weights](PLAN.md#where-to-put-just-two-sites)
are equal. Optimizing their separation
over the 128 marks of a lap, with free
choice of projection, improves the
regular two-site score in all nine tests.
At N=129, moving from 1/4 lap to 23/128
raises success from 55.65% to 73.07%.
At N=8,192 the best tested separation
is 17/128, giving only 51.68% versus
50.53%. See the [complete menu](pairs.csv).

## What holds as the interval grows?

Use L=log N and let s be the site budget.
Two results here use [the real-zero
gap (G)](PLAN.md#what-could-depend-on-zeros)
stated in recent preprints. We have not
independently verified those proofs.

**Positions on a common grid.** Suppose
the available grid has b marks, possibly
many more than s, with log b=o(L). We
may choose any such grid and any weights.
At s=⌊exp(L^α)⌋ for fixed 0<α<1, the
sharp limiting score with (G) is 50%
through α=1/2 and 1−1/(4α) above it.
At α=3/4 this gives 66⅔%. The construction
reaching these scores needs no recent
preprint. It uses a grid sized by a product
of small primes beyond the screen.

**Arbitrary positions.** For log s=o(√L)
the best score tends to 50% with (G).
Here we leave the upper bound open from
the square root scale onward. Without
(G) we obtain 75% as a limiting upper
bound for log s=o(√L), and the 50% result
still holds for s bounded by a fixed
power of L.

The [proof](PLAN.md#what-can-the-large-primes-change)
tracks how much information about the
chosen site is available in its separate
prime residues. All these contributions
share a budget of log s. For arbitrary
positions we first divide the sites into
groups where the important phase differences
can all be assigned consistent fractions.

## Reproduce the finite comparisons

Run `python run.py 400` and
`python -B experiments/400-ports/check.py --details`.
The [driver](ports.py) counts residue
errors and uses half angles. The
[checker](check.py) sums maximum masses
and independently encloses the required
cosines using Chebyshev polynomials.
There were 496 hits, one miss and no
unresolved checks. The limiting results
require separate mathematical review.
