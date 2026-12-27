# 380 · Can one average replace a precise angle?

**One noisy reading scored 100% on both
smallest lists.** It used 57 positions at
once. On the largest list, splitting eight
grids into two readings beat reading the
combined average twice. The split scored
75.83% with 204 position uses. Repeating
the full average scored 70.40% with 406.

## Why the first four grids work

At launch, imagine an arrow turning n times
around a ring. Stand at zero and use that
arrow as a reference. At q equally spaced
sites starting at zero, project each arrow
onto the reference, keeping the sign. Take
the mean. The projections cancel unless n
is a multiple of q. In that case all the
arrows align and the mean is one.

For counts from 128 through 511 cross out
multiples of 2, 3, 5 and 7. Combine grids of
sizes **11, 13, 17 and 19** with weight 1/4
each. They share the origin, so the number
of distinct positions is 11+13+17+19−3=57.
Add a single uniform error between −1/8 and
1/8 after combining. Say composite if the
reading exceeds 1/8.

* Every prime in this range gives zero
  before noise. For example 263 passes.
* Any surviving composite must have a prime
  divisor below 23 because 23²=529 exceeds
  the whole range. It therefore gives at
  least 1/4 before noise. The square 289
  lights up grid 17. After noise the reading
  exceeds 1/8 with probability one. Exact
  contact at the endpoint has probability zero.

This explains perfect scores on both lists.
On the second list the [frozen movie frame
of 377](../377-clockfit/) misread both 263
and 289, scoring 36.05%. That camera took
one angle at one site after a long wait.
Here all readings use the launch field, with
many sites contributing to each answer.

## What did two readings buy?

In [N,2N) cross out multiples of primes
through ⌊√(10 log₂ N)⌋. Use the next eight
primes as grid sizes. Give primes and
surviving composites equal weight in the
score. These are percentages on the given
lists, with labels known during optimization.

| N | One point* | First four | All eight | Repeat eight | Split 4 + 4 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 91.30 | 100.00 | 96.43 | 98.21 | 100.00 |
| 256 | 73.88 | 100.00 | 93.33 | 96.67 | 100.00 |
| 1024 | 63.99 | 81.96 | 74.74 | 86.08 | 97.42 |
| 8192 | 57.83 | 71.45 | 67.20 | 74.02 | 80.84 |
| 65536 | 56.62 | 68.32 | 64.97 | 70.40 | 75.83 |

\* The separate point observer gets the
**noiseless** angle at 1/p lap, with p the
first grid size. We grant the full remainder
modulo p and its best table of decisions,
free of charge. Other columns use the same
noise as above, independent on each reading.

One hit among eight gives just 1/8 before
noise. Half of these hits exceed the decision
threshold. Two independent readings catch
three quarters. A split into two groups of
four catches all of them because a hit now
contributes 1/4. With two or more hits, even
one reading of all eight suffices.

At N=65536 the [table](batches.csv) shows
3,824 composites with no hit, 3,436 with one
and 651 with more than one. The split catches
all 4,087 with any hit. The repeated average
misses an additional 859 in expectation.
Both require two readings of the same launch
or a second preparation of that launch.
The position counts charge once per distinct
site in each reading.

## Do unequal weights help?

**Sometimes.** At N=256 increase the noise
half-width to 1/3. Among the first five
grids the best equal subset uses 11 and 13.
Nine of the 15 composites hit one of them.
Each signal of 1/2 is detected three quarters
of the time. The balanced score is 72.50%.

Put weight 2/3 on grid 11 and 1/3 on grid
17. Now five composites give certain hits
and four more give half a chance each. This
raises the score to **73.33%** and increases
the site count from 23 to 27. We optimized
score alone. Tied choices can have different
costs.

At noise half-width 1/4, 1/6 or 1/8 the
best equal subset matched the best real
weights on all five lists. The [full weight
table](weights.csv) also covers 1/3 and 1/5.
One hit of weight s is detected with
probability min(1,s/(2η)) for noise
half-width η. The [optimization](PLAN.md#can-unequal-weights-help)
tests the corners where such probabilities
reach one or weights reach zero.

Of 153 checks, 152 passed. The single miss
was expecting that choosing the best four
of eight would sometimes beat the first
four with equal weights and noise 1/8.
They tied on every list. The two methods
agreed on all fields.

## How the costs change with the list

Write L=log N using natural logs. Allow one
reading with error uniform on ±1/(4L^α).
With no cap on sites or grids the limiting
best score is 50% for α≤1/2 and 1−1/(4α)
for α>1/2. For example α=1 gives 75%.
That is the one-reading limit in this model.
The finite table uses fixed error 1/8 and
a short list of grids.

For at most L^γ readings, at most L^κ grids
and L^β positions per reading, replace α
in that formula with

    min(α+γ, κ+γ, β, (β+γ)/2).

Drop the terms for absent caps. The same
limit holds with a fixed multiple of L^γ
as the expected reading budget under each
label, for any fixed multiplier at least one.
The camera may select later grids from all
earlier answers. The [proof](PLAN.md#why-the-remaining-grids-reveal-little)
compares the actual answers with a common
noise process and counts only the first
difference. It needs elementary prime count
estimates and no assumption on real zeros.

The [construction](PLAN.md#attain-the-bound-in-batches)
uses exact rational positions. With one look
and a target exponent a just below α it can
use up to L^(2a) site readings. The grid sizes
and rational weights have short descriptions.
An error in position multiplies by n in the
angle, so physical accuracy can still be costly.
For example a position tolerance below
η/(4πN) suffices with the extra separation
in the construction.

[371](../371-frames/) charges for the accuracy
of an individual angle. Here the signal is a
single average across whole grids with no
separate site errors. Any blur, gain mismatch,
noise before mixing or time spent collecting
the light calls for a separate model.

Run `python run.py 380` and
`python -B experiments/380-grids/check.py --details`
from the project root. The [driver](grids.py)
uses determinants. The [checker](check.py)
uses row elimination and interval overlaps.
