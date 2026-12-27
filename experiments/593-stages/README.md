# 593 · Five receivers, and why the order flipped

**The late signal reverses the earlier
order in E, even without the two new
receivers.** Watching a single point
at a calibrated time recovered the
sign in the new final receiver G on
both new finite launch settings.
The margin shrank along the chain.

## E was still responding

Start with [587](../587-cascade/).
The original experiment ended at
t=76. In case 0 we keep F and G
disconnected and continue to 136.
Activity A is the space-time integral
of the squared normalized intensity
deficit in a receiver's input mask.
Use matching minus opposite signs.

| End time | Matching A in E | Opposite A in E | Difference |
|---:|---:|---:|---:|
| 76 | .00111503 | .00200061 | −.00088558 |
| 96 | .03144454 | .02260038 | .00884416 |
| 136 | .05234667 | .03258725 | .01975942 |

In the 12 units ending at 96 the
activities were .02086747 and
.01185639. This late excess alone
more than covers the deficit at 76.
Adding F and G in case 1 left both
activities at 76 unchanged to the
printed table precision.

Where is the excess in frequency?
The free linear receiver has
ω²=2+k². Split the time series at
each site into frequencies up to √2
and above √2. The two contributions
to the case 0 difference were

| End time | Low | High |
|---:|---:|---:|
| 76 | −.00004079 | −.00083806 |
| 96 | .00042192 | .00839096 |

Most of the reversal lies in the
upper band. The Fourier measurement
uses a rectangular time window.
These sums therefore differ slightly
from Simpson integration. Finite
windows leak between frequencies.
The split describes the recorded
activity. It cannot prove which
modes carried it across each gap.
See [598](../598-trapped/) for
localized linear modes.

## Why challenge the carrier amplitude?

We extend 587 by fixed reciprocal
couplings E,F and F,G centered at
−66 and −80. Every receiver starts
at 1 and at rest. As in 587 a change
reaches the next stage via the
intensity of its neighbor. The same
interaction lets the neighbor react
to that stage. All links remain
active throughout cases 1–4.

Let b be the carrier amplitude and
W=v/b. For a receiver j write

    j = 1+b² Z_j
    I_j = (1−j²)/b² = −Z_j(2+b² Z_j).

At b→0 the [scaled equations](PLAN.md)
are regular. The input u evolves on
its own. W has a linear equation in
that background. The receiver chain
is linear in Z with a drive −h|W|²
on C. All finite cases include full
backreaction. The limit gives a
response per unit b². At exactly
b=0 the physical receivers stay
blank.

**One prediction failed.** With
all links active the difference in
E at 76 was −.00088558 at b=1/20,
−.00048906 at b=1/28 and already
positive at +.00005746 in the limit.
If these numerical signs hold in
the continuum, continuous dependence
on b² gives an intermediate strength
where the activity totals tie.
A tie in totals can hide a difference
in the spatial or temporal profile.
By 136 all five cases had positive
activity differences in E.

## Attenuation depends on the window

Define J as the space-time norm
of I₊−I₋ on the input mask.
This compares two runs. In case 1
the cumulative contrast decreased
at each successive receiver. The
last 12 units gave a different order.

| Stage | J through 136 | J on [124,136] |
|---|---:|---:|
| C | .96707 | .18591 |
| D | .45019 | .10146 |
| E | .28149 | .07757 |
| F | .20276 | .04504 |
| G | .15707 | .11305 |

G exceeded F on that short window.
Delayed arrivals can give this
appearance without any energy gain.
The cumulative J in G was .16675,
.15856 and .17804 in cases 2,3,4.
For raw intensity multiply J by b².
That gives .000393 in case 1.

## How small a reader?

For each stage take one measurement
at the input mask center. Choose
the time of largest calibration
gap in case 1 and the midpoint
between the two readings. Freeze
the time, orientation and level.
Allow timing shifts −1/8, 0, +1/8
and gain factors .98 and 1.02
on the normalized deficit.

| Stage | Time | Case 1 ticks at 10⁻⁶ | Case 2 ticks at 10⁻⁶ | Case 2 ticks at 10⁻⁵ |
|---|---:|---:|---:|---:|
| C | 34.75 | 821 | 795 | 400 |
| D | 61.125 | 615 | 568 | 122 |
| E | 79.25 | 520 | 473 | 86 |
| F | 104.25 | 396 | 365 | 58 |
| G | 124.125 | 274 | 246 | 25 |

The tick counts use a different
question. At how many samples would
the raw intensity gap suffice if
we recalibrated separately at every
time for the known setting? The
samples need not be consecutive.
The times in column two alone are
used in the frozen rule.

Case 2 reduced b to 1/28. Case 3
changed pulse alignment and amplitudes.
Across both signs, five stages and
both cases, **all 20** frozen decisions
survived the timing and gain tests
plus a 10⁻⁶ raw intensity error.
That was stronger than predicted.
In G the smallest normalized margin
was .00547926, or 6.99 × 10⁻⁶
in raw intensity. At 10⁻⁵ only
18/20 kept a guarantee. The two
losses were the opposite signs in
F and G in case 2.

These are hypothetical error
budgets. Normalizing the deficit
needs a vacuum baseline and b.
A gain error applied to the
original intensity before baseline
subtraction could be much worse.
The timing, spatial location and
calibration are supplied. No link
in the wave dynamics reads a bit
or corrects an error.

## Reproduction

Run `python stages.py` and
`python check.py --details` beside
the previous studies with NumPy.
The [plan](PLAN.md) gives both table
formats and settings. The Fourier
calculation had relative energy drift
below 8.0 × 10⁻¹⁰ on the fine mesh,
edge deviation below 7.6 × 10⁻¹²
and a discrepancy below 9.8 × 10⁻¹⁰
on the original 587 comparisons.
The maximum scaled refinement changes
were 6.79 × 10⁻⁷ for Fourier and
1.11 × 10⁻⁶ for finite differences.
The two fine calculations agreed to
5.07 × 10⁻⁷ on that scale. The
checker also verifies all reported
ticks and decisions. Numerical
convergence leaves open the behavior
of other strengths, other shapes and
longer chains.
