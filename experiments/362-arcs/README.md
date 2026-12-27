# 362 · Can a better position beat the marked circle?

**On the smaller list, one look with eleven bins
separated every prime from every screened composite.**
On the larger list the best possible score with
eleven bins was 89.53%. We checked every real
position and every rotation of the bins.

We optimized the camera and the decisions with
both lists in hand each time. These are scores
on the lists used for the optimization. We did
no test on held-out counts.

## What one look tells us

Choose one of two lists by a fair coin and draw
a count n uniformly there. In the range from N
through 2N−1 compare the primes with the composites
left after crossing out all multiples of primes
through ⌊√(10 log₂ N)⌋. At x laps from the start
the launch arrow points along nx turns, ignoring
whole turns. Make just one observation.

Take N=128. Crossing out multiples of 2, 3, 5
and 7 leaves 23 primes and seven composites.
Place eleven equal bins around the circle. At
x=1/11 the bin tells us the remainder on division
by eleven. Even choosing the best label for each
remainder gives only 91.30%. Change where we
look and rotate the bins and we can reach 100%.

At N=256 the same screen leaves 43 primes and
15 composites. With eleven bins the improvement
is from 73.88% to 89.53%. A third camera reports
the whole angle with an independent uniform error
of up to half a bin either way. Even with the
best position and any decision rule, it reaches
92.03% at N=128 and 79.12% at N=256.

| N | Bins M | At x=1/M | Best with noise | Best rotated grid |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 2 | 50.00% | 71.85% | 86.96% |
| 128 | 4 | 56.83% | 78.09% | 86.96% |
| 128 | 8 | 58.07% | 87.71% | 97.83% |
| 128 | 11 | 91.30% | 92.03% | 100.00% |
| 256 | 2 | 50.00% | 63.63% | 78.22% |
| 256 | 4 | 52.25% | 69.79% | 78.22% |
| 256 | 8 | 56.74% | 75.90% | 85.19% |
| 256 | 11 | 73.88% | 79.12% | 89.53% |

## How can a noisy angle lose to a grid?

Imagine rotating a grid randomly and telling the
observer the rotation as well as the bin. This
gives [exactly the information in the noisy
angle](PLAN.md#why-a-rotation-average-gives-the-noise-score).
The position has to be chosen first. The best
noisy score there averages over all rotations.
An observer who can choose the rotation can
take the best one.

There are only finitely many changes in the
order in which counts cross bin edges as we
vary the position. Two crossings coincide only
when M times the position times the difference
of the two counts is an integer. Between successive
possible coincidences, the best rotated grid
score is constant and the noisy score is linear
in the position. This [reduces the whole search](PLAN.md#search-the-continuum-without-angle-rounding)
to rational arithmetic.

At N=256 with eleven bins there were 218,020
open intervals to test for the [grid](grid.csv).
The best score occurred on 26 of them. For the
[noisy camera](noise.csv) we tested their left
endpoints, with four reaching the maximum.
All 72 checks passed, including every planned
strict improvement at four and eight bins.

## What happens as the lists grow?

The [lamp in 360](../360-marks/) lights marks
at selected prime spacings. It can approach 75%
when the number of bits in the index is a vanishing
fraction of the count's binary length. Its design
and precision costs grow. Does the extra freedom
to move and label every arc help in the limit?

The [proof](PLAN.md#allow-any-real-position)
gives the same **75% ceiling** using the external
gap estimate below. It allows any position and
any labeling, even unequal arcs and separate
answers on the cuts. The log of the number of
cuts must be o(log N). The same ceiling holds
with uniform noise of half-width ε and any
decision rule if log(1/ε)=o(log N).

More precisely set T=(log N)^α with fixed 0<α<1
and natural logs. Allow up to exp(T) cuts or a
noise half-width down to exp(−T) turns. The
limiting best accuracy is 50% for α≤1/2 and
1−1/(4α) for α>1/2. For example α=3/4 gives
two thirds. These limits give no starting N.

At positions very close to a suitable fraction
the observer effectively sees a remainder and
some coarse information about the count. We can
bound what this buys by counting primes in long
arithmetic progressions. At other positions,
averages of the turning arrows show the two lists
fill out the arcs almost equally.

### Which part depends on recent work?

The sharp upper bounds use a gap between one
and the real zeros of certain Dirichlet L-functions.
We use the qualitative estimate in the October
2026 preprints of [Banks](https://arxiv.org/pdf/2610.15483v1#page=2)
and [Kerr](https://arxiv.org/pdf/2610.21099v1#page=1).
The [plan](PLAN.md#two-versions-of-the-prime-estimate)
states the precise dependency. We have not checked
the proofs of the preprints independently.

Using only the [older progression estimate](https://arxiv.org/pdf/2108.10878v2#page=1)
with the other classical inputs, we get a weaker
general ceiling of 87.5%. That estimate allows a
possible bias between two halves of the reduced
residues. We give [both implications](PLAN.md#what-survives-without-the-recent-preprints)
between an advantage at low resolution and a
family of zeros very close to one. The finite
scores and the lamp construction use no zero gap.

Run `python run.py 362` and
`python -B experiments/362-arcs/check.py --details`
from the project root. The [driver](arcs.py)
sweeps the grid rotation. The [checker](check.py)
computes the grid overlaps in a different order
and integrates the noisy densities directly.
