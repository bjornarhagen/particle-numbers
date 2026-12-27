# 375 · How much does a little more room cost?

**The worst photon cost grows like √X times
exp(2X) at fixed accuracy.** This settles
the missing power of the size in [367](../367-extent/).
We can also bound the extra cost of asking
for a smaller error probability.

A camera must tell three turns from four for
every allowed [steady cloud](../361-disks/).
It knows the axis, the bound K on the wave
equation's coefficient and a radius H holding
at least half the light in the image. Measure
this size as X=H√K. Each photon lands
independently with probability proportional
to brightness.

Let T be the fewest photons that allow a
single rule to keep the chance of a wrong
answer at most ε for every such cloud.
For X≥64 and 0<ε≤1/4, divide T by

    √X × exp(2X) × log(1/ε).

The result stays between [two fixed positive
constants](PLAN.md#predictions), even if X
and the accuracy both increase. The same
bounds hold for a flat image and for a camera
that also records the height of every photon.
We do not know the exact minimum or whether
the quotient approaches a single constant.

## What does a small increase in radius cost?

Keep the same instrument, K and accuracy.
Adding **104** to X guarantees more than
**eight times** the photon cost. At X=524,288
that is a radius increase of less than 0.02%.
The actual cost could rise much faster.

For an increase s in X, the cost multiplier
is within fixed factors of

    exp(2s) × √(1+s/X).

For example, an increase of (log X)/2 gives
a multiplier of order X. If s itself grows,
the logarithm of the multiplier divided by
s approaches two. For a fixed increase the
uncertainty in the constant factors remains.
We cannot infer an exact price per extra unit.
All logarithms here are natural.

## Bounds at 99% accuracy

| Size X | More photons than this are necessary | This many suffice |
| ---: | ---: | ---: |
| 64 | 2^84 | 2^379 |
| 1,024 | 2^2,856 | 2^3,150 |
| 131,072 | 2^378,099 | 2^378,393 |
| 524,288 | 2^1,512,682 | 2^1,512,976 |

The numbers are powers of two. At X=1,024
the earlier bounds in 367 used exponents
1,092 and 3,185. The gap has dropped from
2,093 to 294. The remaining uncertainty is
still enormous. What matters for the growth
law is that this gap stays bounded as X grows.

## Where the square root comes from

Count photons inside two disks of radii
1/(2√K) and 1/√K. The [ratio rule of 361](../361-disks/)
works if both counts stay within 10% of their
means. The hard part is getting enough light
near the axis. We used two arguments.

1. [Every cloud sends some light to the
   center.](PLAN.md#enough-photons-for-every-cloud)
   The wave equation lets us write the amplitude
   after removing its radial power as a sum of
   positive contributions. Group these by
   distance from the axis and height. A group
   at distance X can influence a height range
   of order √X near the axis. Integrating that
   contribution gives a sharper lower bound on
   the fraction of light in the small disk.
2. [Two bright rings can nearly hide their
   cores.](PLAN.md#a-pair-that-hides-its-turns)
   Make the two brightness profiles proportional
   everywhere except near the axis. Concentrate
   the light near a ring in both radius and
   height. In the center the brightness falls
   on the scale exp(−2X)/X and spreads across
   a height range of order √X. The resulting
   fraction there is at most a constant times
   exp(−2X)/√X. If every photon misses that
   region, the two sets of observations have
   identical conditional laws.

As in 367 the backgrounds for these rings are
prescribed separately. We only require the
rotating field to solve its equation.

## Why one forecast missed

At each size we changed the error allowance
from 1/4 to 2⁻¹⁰²⁴. We expected the gap
between the two integer exponents to shrink
by two. It did at 18 of 19 sizes. Here is
the exception at X=2¹⁹=524,288.

| Error allowance | Lower exponent | Upper exponent | Gap |
| ---: | ---: | ---: | ---: |
| 1/4 | 1,512,679 | 1,512,974 | 295 |
| 2⁻¹⁰²⁴ | 1,512,689 | 1,512,983 | 294 |

The [budget formulas](PLAN.md#accuracy-and-photon-budgets)
explain this by rounding. Before rounding,
the lower exponent increases by log₂(1,023),
just under ten. The upper exponent increases
by log₂(1,026/4), just over eight. The extra
part is less than .003. That tiny addition
crossed the next integer here. Rounding the
upper bound up therefore cost nine steps.
The lower bound rounded down rose by ten.
The gap shrank by only one.

## Reproduce

Run from the project root. The first command
rebuilds the tables separately. The second
checks the saved originals.

```sh
python run.py 375
python -B experiments/375-sharp/check.py --details
```

The [driver](sharp.py) and [checker](check.py)
agreed on all 19 [core estimates](cores.csv)
and 95 [photon budgets](budgets.csv). One
compared polynomial coefficients and the other
tested enough exact values to determine the
polynomials. They used different series for
the logarithms. All other [forecasts](PLAN.md#checks-and-challenges-before-scoring)
passed.

In the tables j gives X=2^j, s is the first
integer increase passing the doubling test,
and r=1/ε. In the budget table c and f are
the upper and lower exponents. These inputs,
exponents, s and the gap are integers. The
other columns round down in billionths.
