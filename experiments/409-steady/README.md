# 409 · How steady must the turning be?

**A tiny change in turning speed erased
all 25 exact prime zeros from the lamp
for 1 through 100.** The arrows still
turned forward and made exactly the same
number of turns. A positive threshold
kept all the answers correct at first.

The [four-square lamp](../406-shells/)
compares a frozen ring with a prepared
reference. It averages the comparisons
around one lap, then measures brightness.
Here the only imperfection is the shape
of the input ring. We allow the speed
in turns per lap to vary with position.

## Exact darkness and reported darkness

At steady speed the amplitude at prime
19 is exactly zero. At 49 the amplitude
is 56 in our units. Divide by 234,505
and square to get the actual brightness.

We [changed one turn](PLAN.md#a-small-change-that-spoils-exact-darkness)
of the wave, speeding it up on part of
the ring and slowing it elsewhere. We
used the same change on every count.
The largest speed error is 2a/(1−a)
turns per lap. For example, at a=2⁻²⁰
it is less than two millionths of a
turn per lap.

The [two scans](distortions.csv) gave
identical decisions in these tests. One
averaged continuously. The other used
400 equally spaced sites. The positive
threshold calls any amplitude of at most
four dark.

| Change a | Primes with exact zero | Mistakes with threshold |
| ---: | ---: | ---: |
| 0 | 25 | 0 |
| 2⁻²⁰ | 0 | 0 |
| 2⁻¹⁴ | 0 | 0 |
| 2⁻¹⁰ | 0 | 0 |
| 2⁻⁷ | 0 | 9 |
| 2⁻⁵ | 0 | 19 |

At a=2⁻⁷ the amplitude at 19 was about
1.31. Prime 89 already gave about 12.38.
At a=2⁻⁵ even 19 gave about 5.17 and
was reported as lit. All the mistakes
with the threshold were missed primes.

Any fixed linear comparison that gives
zero for every sufficiently small smooth
distortion of even a single prime must
give zero everywhere. A small local
change tests the reference at that part
of the ring. If no such change can affect
the answer, the reference must vanish.

## Two forecasts missed a change between the tested speeds

We also tested speed budgets that must
work for **every** allowed shape. A
peak limit bounds the error at every
point. A root mean square (RMS) limit
bounds it on average after squaring.
The latter allows a larger peak in a
small part of the ring.

We expected the RMS limit to give at
least one strictly smaller speed for
our failure examples at every size.
The prediction failed at M=7 and M=8.
Every reported upper bound tied there
for the two limits. We tested speeds
a factor of two apart.

**After scoring** we checked one middle
speed, δ=3/512 turns per lap. This lies
between 1/256 and 1/128. With the fixed
threshold use a cosine change in angle.
Its peak speed error g can equal δ under
the peak limit and √2 δ under the RMS
limit. The [bound (11)](PLAN.md#certify-both-sides-of-a-speed-limit)
proves a failure if it exceeds four.
Here is its largest value over the
primes, rounded down to three decimals.

| M | Prime giving largest bound | Peak limit | RMS limit |
| ---: | ---: | ---: | ---: |
| 7 | 43 | 3.091 | 4.369 |
| 8 | 61 | 3.934 | 5.558 |

The largest sums of the adjacent
coefficients were 1,056 and 1,344.
With sum S the bound is gS/2−Cg³/6.
Use C=60,649 and 99,929 respectively.
Both RMS examples now prove failure
at the middle speed. The peak examples
give no such proof there. A lower bound
below four leaves the answer open.

## What can we guarantee through 100?

For the 400-site scan and the fixed
threshold, the [speed comparisons](margins.csv)
give these limits. The left column of
numbers guarantees success on all counts.
At the right a smooth distortion of the
named prime proves failure.

| Speed budget | Safe | Fails by | Example |
| --- | ---: | ---: | ---: |
| Peak in turns per lap | 1/1,024 | 1/256 | 89 |
| RMS in turns per lap | 1/1,024 | 1/256 | 67 |
| Peak fraction of the count | 1/131,072 | 1/16,384 | 83 |
| RMS fraction of the count | 1/131,072 | 1/32,768 | 89 |

The exact finite limits are open.

## What happens as we extend the range?

For counts one through N=M² let P be
the product of p/(p−1) over odd primes
p up through log N, using natural logs.
The [largest safe speed budgets](PLAN.md#predictions-for-a-positive-threshold)
for the fixed threshold approach these
expressions in ratio.

| Error in turns per lap | Leading size |
| --- | ---: |
| Peak | π/(6 N P) |
| RMS | √2/(3 N P) |

For relative errors divide each by N.
These results hold for the continuous
scan and for 4N equally spaced sites.
P grows like a constant times log log N.

Why does the allowed error shrink? Even
a small speed change lets a neighboring
frequency into the average. A prime near
the top of the range can sit beside an
[exceptionally large shell](PLAN.md#a-peak-next-to-a-prime).
One such neighbor accounts for the leading
effect. The proof uses [Thorner and Zaman's
prime estimate](https://arxiv.org/pdf/2108.10878v2#page=1)
to show these neighbors occur.

Allowing the designer to choose the
threshold **doubles** both limits to
leading order. Count one explains the
factor. Its amplitude stays close to
eight, twice the original cutoff. Every
composite starts at 24 or more. At
slightly more than double the original
speed budget a prime can match the
brightness at one exactly. No decision
using that brightness alone can then
always be right. The conclusion concerns
this reference and this reading.

## How to check

The [driver](steady.py) adds the
contributions directly. The [checker](check.py)
rebuilds the amplitudes by a recurrence
and bounds the speed comparisons with
rational intervals. Across 600 shape
tests and 64 speed comparisons, 6,702
checks and predictions passed. The two
misses above were the only misses and
none remained unresolved.

From the project root use standard Python.

```sh
python run.py 409
python -B experiments/409-steady/check.py --details
```
