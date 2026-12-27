# 411 · Can the lamp tolerate a full turn of speed error?

**Yes. Keep each frequency separate
until after checking its brightness.**
One lamp can then give the right prime
answer at every count from 1 through N,
even if the speed varies by as much as
one turn per lap. The limit applies at
every point. We allow any smooth shape
within it that keeps turning forward.

The price can be high. For N=100 one
design stores the answers for all 100
counts. The other repeats a wave
operation **595,593,159 times**. A plain
frequency measurement already tells us
the count in either case.

## How one lamp uses many channels

Take a frozen ring whose arrow makes an
unknown number of turns. Its initial
direction can be anything. Channel 19
compares it with an arrow turning exactly
19 times at constant speed. Average the
relative arrow over one lap. Its length
is the amplitude. Its square is the
brightness.

Use one channel for each possible count.
With the stated speed limit, the true
channel has amplitude above .635. Every
other channel is below .501. This works
for a continuous scan and for 4N equally
spaced samples when N=M² and M≥4.

1. Use one of the two filters below to
   leave the prime channels unchanged
   and reduce the nonprime amplitudes
   to at most half their input values.
2. In each channel keep only the excess
   brightness above (9/16)². If there
   is no excess, contribute zero.
3. Add these contributions. The lamp
   lights for a prime and stays dark
   otherwise. Count one is dark.

The [earlier lamp](../409-steady/)
gave a prime signal by cancelling waves
in a single comparison. Even tiny speed
changes could spoil its exact zeros.
Here the threshold in each channel
removes small contributions before we
combine them. It also tolerates errors
of 1/32 in each final complex amplitude
and a further 1/64 in each brightness.

## What the two filters cost

Prepare the same [four-square reference](../406-shells/)
as before. Its frequency coefficients
vanish at primes. Through 100 the
coefficient at one is −8/234,505.
At composites every coefficient in
range is at least 24/234,505.

* **Stored mask.** Measure the reference
  in the same channel bank and keep a
  bit for each channel. Let the input
  through only where the reference has
  zero amplitude. Through 100 this leaves
  25 channels. The bits store the prime
  labels for the whole range.
* **Repeated filter.** Convolve with the
  reference, apply its adjoint and
  subtract the result from the original
  wave. Feed this output into the next
  pass. A channel with normalized
  reference coefficient h keeps a
  fraction 1−|h|² of its amplitude per
  pass. No prime labels need to be stored.

Count one sets the pace for repetition.
Its gain per pass is so close to one
that halving its amplitude takes hundreds
of millions of passes through 100. The
required number grows like a constant
times N⁴ for this choice of filter.

The [cost table](costs.csv) counts
direct complex products. Readout uses
the full channel bank. For the mask,
charge another bank at calibration. For
repetition, charge the last column
before each readout.

| N | Readout | Passes | Products in all passes |
| ---: | ---: | ---: | ---: |
| 16 | 1,024 | 627,048 | 5,136,777,216 |
| 49 | 9,604 | 39,837,564 | 3,060,799,717,248 |
| 64 | 16,384 | 108,150,510 | 14,175,503,646,720 |
| 100 | 40,000 | 595,593,159 | 190,589,810,880,000 |

Both designs also need the reference.
At N=100, the [direct construction](PLAN.md#a-direct-cost-ledger-for-j-samples)
takes 1,600 complex products. One
[sufficient error budget](PLAN.md#what-if-the-repeated-operations-have-errors)
for the repeated filter at this size
allows 2⁻¹⁷ laps of position error,
2⁻³⁹ absolute error in the normalized
reference and 2⁻³⁷ total root mean
square error added per pass. These
limits apply to whole operations.

## Worked examples

Use the [smooth speed change](PLAN.md#a-ring-with-one-turn-reshaped)
that reshapes one turn and reaches the
limit of one turn per lap. At 19 the
speed now ranges from 18½ to 20. The
true channel has amplitude about .889.
It survives either filter and lights
the lamp.

At 49 the same strong signal is in
channel 49. The stored mask removes it.
Repetition cuts it to less than half.
Across all the nonprimes through 100,
the largest output amplitudes were about
.333 for the mask and .444 for repetition.
Neither reaches 9/16. Both designs got
every answer right.

**If reading the count is allowed, skip
the filters.** Exactly one raw channel
clears the same threshold even with the
stated measurement errors. Its index is
the count. Ordinary arithmetic can then
give the label.

## How much more speed variation is possible?

With perfect measurements the continuous
scan has a [sharp limit](PLAN.md#the-sharp-speed-budget)
of about **1.1538353 turns per lap**
for both designs. Allow the threshold
to change and use as many passes as
needed. Two inputs compete.

* At seven, speed up over half the lap
  and slow down over the rest. The true
  channel can become weak.
* At four, turn at speed five for part
  of the lap. The wrong channel five
  can become strong.

Smooth versions of these examples
approach the two worst amplitudes.
At the limit they meet. The correct
decision still works in the smooth
class, with no positive margin.

Sampling slightly reduces the allowed
speed variation. The [brackets](limits.csv)
below are rounded outward. They bound
the supremum for the same two designs.

| Sites | Lower bound | Upper bound |
| ---: | ---: | ---: |
| 64 | 1.1518330 | 1.1531898 |
| 196 | 1.1536213 | 1.1537665 |
| 256 | 1.1537098 | 1.1537950 |
| 400 | 1.1537839 | 1.1538188 |

The loss is of order one over the square
of the number of sites. The exact finite
limits remain open.

## How to check

The [driver](filter.py) and [checker](check.py)
agreed on 229 distorted scans, four
cost rows and twelve root brackets.
All 1,283 checks and predictions passed.
The calculations bound the effect of
all the passes without running a physical
instrument. The guarantees on arbitrary
shapes use the [proof](PLAN.md).

From the project root use standard Python.

```sh
python run.py 411
python -B experiments/411-filter/check.py --details
```
