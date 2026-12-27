# 481 · Two drops remove the unknown clock rate

**Each camera can use a different clock running at
an unknown constant speed.** We can still recover
the starting count from three cameras. We need
continuous monitoring from launch and fine precision
in the timing and brightness readings.

Keep the [damped ring, inward push and smooth
launch errors of 457](../457-nodes/). We assume
at least a million turns with no upper limit.

## Read a ratio

Position cameras a third of a lap apart. Let each
one record how long it takes the raw squared length
to drop from one to each of two levels.

| First time the camera sees | Raw brightness |
| --- | ---: |
| Higher level | (2+√2)/4, about .853553 |
| Lower level | 1/2 |

Divide the first elapsed time by the second. The
clock rate cancels. The ratio is nearly one half.
For a pure squared cosine it would be **exactly**
one half, regardless of how many turns we started
with. The initial push and damping shift the times
by different proportions. That makes the ratio
informative.

At each site subtract twice this ratio from one.
Call the small remainder z. The local turn estimate is

    2.5 × (D/z + H/D).

Here D=4/π+√2/4. Its first term comes from the
initial motion after removing damping, the second
from the decay of raw brightness. H also accounts
for the force during the first drop. Use the
[exact expressions](PLAN.md#two-corrections-to-the-crossing)
and average before rounding.

## Try a million turns

Add .26 sin(2θ) radians to the initial angle, with
θ measured around the ring from the first camera.
Use clocks running at 1/7, 1 and 19/3 times the
true rate. A [set of possible readings](tests.csv)
gives these estimates before rounding.

| Estimate | Turns |
| --- | ---: |
| First site | 1,000,000.520018 |
| Average of all three | 1,000,000.000018 |

The ripple makes the turns tighter at the first
site. Averaging cancels enough of that effect.
Omit H/D and this example comes out two turns high.
Omitting just the damping part of D in the leading
estimate on a pure wave gives only about 78% of
the count.

## What it costs

At elapsed time t allow continuous detector error
up to .001t² and timestamp error up to .001t³,
both in true equation units. For the timestamps,
these [bounds](controls.csv) suffice for the given
count and its neighbor.

| Turns | Absolute time error |
| ---: | ---: |
| 10⁶ | 2⁻⁷⁰ |
| 10¹² | 2⁻¹³⁰ |
| 10¹⁸ | 2⁻¹⁹⁰ |

The known-clock [single drop](../473-trigger/) has
a more generous time budget. Two unknown clock
rates can make the second times agree at adjacent
counts. The [remaining first-time difference](PLAN.md#what-can-go-wrong)
can then fit inside errors of 6t³, even on a
perfectly uniform ring. The clock must keep its
rate between drops. For a method using heights
alone, see [the first return](../482-height/).

## Checks

Both calculations agreed on 225 synthetic reports
and five controls. The reports fit the nonlinear
motion within the stated errors. The three-site
rule recovered every count. Using the first site
alone caused 90 errors. Omitting H/D caused 225.
All forecasts passed.

    python run.py 481
    python -B experiments/481-ratio/check.py --details
