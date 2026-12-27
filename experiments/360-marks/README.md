# 360 · Which bits help with the prime test?

**An interval containing the count and a mark on a
circle can give very different scores.** Even spending
any fixed fraction below two thirds of the count's
binary length on interval questions leaves the best
accuracy tending to 50% with a bounded expected number
of simple brightness comparisons. A prepared pattern
on a circle can approach 75% with one precise reading.
The mark index then uses a vanishing fraction of the
binary length. The precision and preparation costs grow.

As in [350](../350-signs/), choose one of two lists by
a fair coin and draw a count n uniformly from that list
in [N,2N). Use the primes and the composites left after
crossing out multiples of all primes through
z=⌊√(10 log₂ N)⌋. Give the observer both lists.

## Three ways to spend 13 bits

Take N=524,288. The screen stops at 13. At launch
look at 1/7429 of a lap, where 7429=17·19·23.
The arrow points to mark n modulo 7429. Starting at
zero, light every 17th, 19th and 23rd mark. Say
composite if the mark is lit and prime otherwise.

This catches **14,800 of 61,928** screened composites
and lights up for none of the 38,635 primes. That gives
61.95% balanced accuracy. With the same number of marks
we can do better by deciding separately at every mark.
Some unlit marks favor composites on these lists.

Here are the [scores](readings.csv) using the first
one, two or three primes above the screen. For the block
column, split the range into as many nearly equal
intervals as there are marks. For both best scores
we choose the decisions on the very lists being scored.

| N | Marks | Index bits | Best by block | Prepared lamp | Best by mark |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 65,536 | 13 | 4 | 50.80% | 56.62% | 56.62% |
| 65,536 | 221 | 8 | 54.16% | 61.29% | 61.84% |
| 65,536 | 4,199 | 13 | 72.44% | 65.23% | 77.34% |
| 524,288 | 17 | 5 | 50.55% | 54.78% | 54.78% |
| 524,288 | 323 | 9 | 51.82% | 58.80% | 58.82% |
| 524,288 | 7,429 | 13 | 60.56% | 61.95% | 66.61% |

The lamp beat the block in five of the six planned
comparisons. We missed the third row. Those blocks
hold just 15 or 16 counts apiece, so even a few
observations of one label can strongly favor it.
The best mark decisions beat the lamp on both
three-spacing tests as predicted.

## Where the 75% comes from

For a set of prime spacings above z let Q be their
product. In one full period the fraction of unlit
marks is

    ρ = ∏ (1−1/p).

When log Q=o(log N) the [period argument](PLAN.md#an-angle-with-many-marks)
gives the same fraction up to o(1) on the screened
composite list. The lamp succeeds on every prime
and a fraction 1−ρ+o(1) of composites. Its score
is therefore 1−ρ/2+o(1).

In finite ranges the primes themselves can still be
a large part of the survivors. All lit survivors are
composites, so we can multiply the estimated lit
fraction by the ratio of all survivors to composites.
This adjustment improved the estimate in all six
planned comparisons. On the last row it changed
57.36% to 61.95%.

For any fixed 1/2<β<1, the [best limiting lamp
score](PLAN.md#how-to-spend-the-marks) under
log Q≤(log N)^β is **1−1/(4β)**. Small spacings
above the screen cover the most marks for the
budget. The prime number theorem gives ρ approaching
1/(2β) by using every prime above z through
(log N)^β/2. Larger primes cannot improve that
limit. Here log means the natural logarithm.

Allowing log Q=o(log N), the corresponding ceiling
for this lamp is **75%**. Using every prime above
z through log N/log log N attains it in the limit.
This argument leaves open what arbitrary decisions
at individual marks can achieve.

### How quickly does the formula settle?

We tested [complete periods](ideal.csv) separately,
using every prime above an artificial cutoff Z
through the indicated endpoint. The scores exclude
finite list effects.

| Z | Through Z^(3/2) | Through Z² |
| ---: | ---: | ---: |
| 4 | 65.7143% | 71.2288% |
| 16 | 65.6982% | 73.8402% |
| 64 | 66.0849% | 74.4061% |
| 256 | 66.4402% | 74.7825% |
| 1,024 | 66.5328% | 74.8915% |
| Limit | 66⅔% | 75% |

Five more predictions missed. In the first column
the error **grew** from Z=4 to 16. At Z=256 and
1,024 all four errors exceeded 0.1 percentage point.
Even the closest score was about 0.109 percentage
point short. The limiting argument gives no such
finite accuracy guarantee.

## What the observer pays

* With Q marks, rounding is safe for an angular
  error below 1/(2Q) turn. A position error below
  1/(4NQ) lap suffices by itself. The index uses
  ⌈log₂ Q⌉ bits. A separate flag at every mark
  costs Q bits, though the lamp can instead use
  the list of spacings.
* The same lamp decision can use one full-brightness
  test per spacing, stopping on the first hit. In
  the last complete period these are up to 81,853
  tests, compared with 1,509,508 bits for the index.
  Both costs grow in the construction approaching 75%.
* An interval question partitions the range into B
  contiguous pieces and costs log₂ B bits. We allow
  feedback from previous questions and exact signs,
  including ties. The [sign rules](PLAN.md#predictions-and-budgets)
  fix the size and degree of each comparison and
  allow waits through any fixed power of N.

Why do interval questions have so little effect in
the limit? [Matomäki and coauthors, Theorem 1.1(ii)](https://link.springer.com/article/10.1007/s00222-026-01408-6)
control prime averages on almost all intervals of
length just above N^(1/3). The [proof](PLAN.md#which-short-intervals-work)
transfers that estimate to the two lists and to
exact sign comparisons. We can place a grid of these
intervals so the exceptions and the intervals split
by any question on a capped decision tree have
vanishing probability. On each remaining interval
the location answers are already fixed. The signs
alone give a vanishing advantage there.

Even if the budget is unrestricted, achieving
1/2+δ accuracy for fixed δ>0 with bounded expected
sign count requires exceeding (2/3−ε) log₂ N
location bits with probability at least 2δ−o(1)
on **each** list, for every fixed 0<ε<2/3.
We have no matching strategy at two thirds.

## Verification

Run `python run.py 360` and
`python -B experiments/360-marks/check.py --details`.
The [driver](marks.py) crosses out multiples, counts
the two labels and uses exact products. The independent
[checker](check.py) counts overlap, checks the lamp
with separate single-position answers and bounds the
period scores and bit counts by outward rounding.
Across 12 list comparisons and 10 complete periods,
110 checks passed, six predictions missed and none
remained unresolved.
