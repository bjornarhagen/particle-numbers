# 480 · Three weighted exposures give the count

**We can keep the same shutter
for every count from a trillion
upward.** Three equally spaced
cameras integrate brightness over
the first .0001 units of time.
Our calculation recovers the
starting count with no upper
limit supplied. The price is very
fine precision in the readings
and the shutter.

## What the cameras see

Use the [damped ring and smooth
launches of 457](../457-nodes/).
Each camera records one weighted
average of brightness, with damping
removed. If s is the fraction of
the exposure already elapsed, the
weight is 4(1−s)³. The end of the
exposure contributes very little.

The rapid oscillations almost
average to one half. The small
excess is approximately C divided
by the square of the local phase
slope. The [derivation](PLAN.md#how-the-local-slope-survives-the-average)
shows why the slope and value of
the weight at the start matter.
The smooth ending suppresses the
effect of where the wave happens
to stop in its last cycle.

The reader divides C by the
excess and takes the square root
at each site. Multiply the mean
of those three slopes by 2½, the
ring radius, and round. The proof
bounds the error before rounding
by .48 turns. Two cameras at
opposite points can give exactly
the same exposures at neighboring
counts.

## What one trillion turns costs

On the pure launch the excess
above one half is about 9.37 × 10⁻¹⁶.
The sufficient error budget on
each final integrated reading is
about **2.34 × 10⁻²⁹**. This includes
any error in the integration.

| Turns | Fractional bits to meet the reading bound |
| ---: | ---: |
| 10¹² | 96 |
| 10¹⁴ | 116 |
| 10¹⁸ | 155 |

Without an upper count we can
[request more digits](PLAN.md#how-many-digits)
until the estimates certify enough
accuracy. This assumes the integral
is stored to sufficient precision
or identical replays are available.
A single record already rounded
to a fixed number of bits cannot
support arbitrary refinement.

## Two different calibration problems

First, the **number used in the
calculation** matters. C is about
149,980,000.468751875. At one
trillion turns our separate
allowance on C is about 3.75 × 10⁻⁷.
On a pure launch, using only the
leading term, 150,000,000, puts
the estimate about 66.7 million
turns too high. Including the
velocity correction alone brings
it to about 1,563 turns too low.
Even freezing the remaining
correction at its initial value
misses by more than half a turn
at 10¹⁴.

Second, the **actual shutter shape**
must be known. Keep the same
duration and total weight. Replace
a fraction of the cubic weight by
5(1−s)⁴. At one trillion turns a
fraction below 4 × 10⁻¹² suffices
to make the next count look
exactly like the original count
with its original shutter. In
this [counterexample](PLAN.md#an-imperfect-shutter)
all sites on each ring use the
same shutter, but the two possible
calibrations differ. Even perfect
readings cannot fix that uncertainty.

## Verification

Both programs agreed on 90
[synthetic stress tests](tests.csv)
and six [calibration cases](controls.csv).
All forecasts passed. All 90
three-site counts were correct.
The first camera alone missed 36.
The synthetic readings and constant
errors fit the stated allowances by
the analytical bound. These are
tests of the mathematical reader,
with no hardware demonstration or
direct simulation of a trillion turns.

    python run.py 480
    python -B experiments/480-shutter/check.py --details
