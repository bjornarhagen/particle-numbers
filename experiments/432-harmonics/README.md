# 432 · What does a second average buy?

**With 400 sites, taking a second
harmonic guarantees the whole count
through speed error 66.** For one
ordinary average the limit was
[about 35.754](../428-neighbors/).
Taking that same reading twice can
still miss the prime label at 36,
even with both readings exact.

## What to measure

Start with a ring of unit arrows.
Walk around once in 400 equal steps.
At each site measure how far the
next arrow turns relative to this
one, including the last step back
to the first. Draw a unit arrow at
that angle. Average these step arrows
to get the first reading.

For the second reading **double each
step angle before averaging**. This
means squaring each complex step.
For a steady count of 19 turns,
the two averages point at 17.1° and
34.2°. With uneven turning they can
also shrink. Doubling the direction
of the first average would lose
the new information.

The starting direction cancels.
In a frame close to the mean step,
a step offset x contributes sin x
to the vertical part of the first
reading. This differs from x mainly
by −x³/6. The combination

    (4/3) sin x − (1/6) sin(2x)

cancels that cubic term. Its leading
error is −x⁵/30. [Adjusting the
weights](PLAN.md#why-the-second-harmonic-helps)
for a known range of offsets makes
the largest error smaller still.
The [finite test](PLAN.md#prove-a-working-radius)
uses these two readings to decide
which side of a candidate midpoint
contains the true count.

## How far can the speed vary?

For n turns the speed must stay
positive and within δ of n turns
per lap. It can vary continuously.
The table covers **every** such
shape at the working allowance.
At each failure allowance a prime
and the next even count can look
identical on both readings.

| Sites J | Counts through | Works through δ | Can fail, exact | Can fail, errors |
| ---: | ---: | ---: | ---: | ---: |
| 400 | 100 | 66 | 79.948 | 77.781 |
| 1,600 | 400 | 201 | 246.409 | 239.951 |
| 6,400 | 1,600 | 609 | 753.827 | 734.435 |
| 25,600 | 6,400 | 1,849 | 2,296.915 | 2,238.444 |

The working column includes arbitrary
errors of magnitude up to 1/(4J) on
**each complex average**. The last
column allows the same errors.
Failure allowances are rounded up
from the [certified values](witnesses.csv).
The gap between the working and
failure allowances remains open.

At 400 sites the pair is 97 and 98.
Give 80, 160 and 160 steps three
different offsets from the halfway
direction. Reverse their signs on
the second wave. The horizontal
averages match when each reading
is viewed relative to its own
halfway direction. The [three
offsets](PLAN.md#prove-a-failure-with-two-harmonics)
give the right total turns and bring
both vertical averages to zero,
or within the allowed error of zero.
For repeated copies of the first
reading the same error on each copy
is allowed. The single-reading
collision therefore survives.

## Costs and limits

For J sites, each extra harmonic
costs J more complex products, J−1
additions, a scaling and one complex
report. At J=400 the repeated reading
and the two harmonics each have a
budget of 800 products and two reports.
In the noisy rows each report needs
a disk of radius 1/1,600 here.
The error is on the final average.
The [cost comparison](PLAN.md#counting-the-measurements)
also treats errors on the original
arrows. Variable arrow lengths require
a separate analysis.

For fixed d harmonics and speed
allowance A J^(2d/(2d+1)), A>0,
the limiting boundary with errors
of magnitude e/J is

    K_d (2πA)^(2d+1) + (1+1/2+⋯+1/d) e = π,
    K_d = 1/[(2d+1) binom(2d,d) 2^(2d)].

Strictly below it we recover n on
all sufficiently large grids.
Strictly above it even the label can
be ambiguous. Equality remains open.
In particular one harmonic gives
growth like J^(2/3) and two give
J^(4/5). The statement needs a fixed
positive A. For exactly steady waves
two harmonics allow e<2π for large
J. Taking A toward zero **after** the
large-grid limit gives only 2π/3.

For a speed allowance of J/4 we also
tested a sufficient rule using more
harmonics. The entries B give errors
up to 2⁻ᴮ in each disk. A disk takes
two real coordinates.

| Sites | Harmonics | Complex products | B |
| ---: | ---: | ---: | ---: |
| 400 | 14 | 5,600 | 11 |
| 1,600 | 16 | 25,600 | 13 |
| 6,400 | 18 | 115,200 | 15 |
| 25,600 | 21 | 537,600 | 17 |

For any fixed c<3/4 with c≥0, at
most order log J harmonics suffice
at δ=cJ. [The proof](PLAN.md#a-growing-number-of-harmonics)
uses increasingly precise reports.
Above 3/4, even the sampled arrows
themselves can match at 2 and J/4.
At equality J exact harmonics suffice
but every finite set of them can
fail with positive errors.

If all J original angles can be
read, there is a simpler option for
c<3/4. Choose the correct turn of
each measured step, then add them.
Each reading error enters once with
a plus sign and once with a minus
sign. For 400 sites at δ=66 the
proof permits angular errors below
.918 radians per arrow. This needs
400 individual reports, with much
less precision per report. The
harmonic method assumes exact sites
and exact processing after the
reported errors. Once n is known,
the label still needs arithmetic
or a prepared lookup.

## The one missed prediction

We also tested [428's approximation
for the number of slow steps](../428-neighbors/README.md#why-137-steps)
at the one-harmonic limit on four
new grids. It gave the right integer
in **11 of 12** [comparisons](limits.csv).
At 1,600 sites with disk error
1/1,600 it predicted 539. The actual
maximizer was **540**. With the same
sites it was 539 at zero error and
537 for the direction test. The
number varies with both the instrument
and the grid.

### After scoring, why did rounding change?

The [fixed approximation (15)](PLAN.md#check-a-correction-from-428-on-other-grids)
gave 539.47265, just .02735 below
the rounding boundary. The continuous
optimum is between 539.505 and
539.506. Thus the neglected shift
of more than .032 steps was enough.

To check this, allow the fraction
w=k/J to vary continuously. Put
β=π/J, t=2πδ/J and y=wt/(1−w)−β.
The exact quantity maximized in
(11) and its derivative in w are

    F=(1−w) sin y − w sin(t+β),
    F′=t cos y/(1−w) − sin y − sin(t+β).

Its second derivative is
−t² sin y/(1−w)³. Where y<0 the
function is convex. After y crosses
zero it is strictly concave here.
The interior maximum beats w=0,
since the crossing gives −1/J
while F(0)=−sin β.

On the saved interval
80.121447250≤δ≤80.121447251, F′
is above 2·10⁻⁹ at 539.505 steps
and below −3·10⁻⁸ at 539.506.
The whole-step comparison is close
too. F at 540 exceeds F at 539 by
about 1.01·10⁻¹⁰. These signs can
be checked by direct substitution
using 3.14159265358979<π<3.14159265358980
and Taylor through degree 15 with
remainder at most .32¹⁶/16! on
each sine and cosine. This check
explains the miss and leaves the
forecast unchanged.

## Reproduce the checks

The [driver](harmonics.py) and
[checker](check.py) agreed on all
eight designs and 12 crossings.
There were 457 hits, one miss and
no unresolved checks. The [plan](PLAN.md)
gives the proof and two calculation
routes. Use standard Python from
the project root.

```sh
python run.py 432
python -B experiments/432-harmonics/check.py --details
```
