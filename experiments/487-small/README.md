# 487 · The small waves really do count

For a **pure launch**, with the
phase winding evenly around the
ring, [485's single-camera rule](../485-lap/)
recovers **every n≥7** without noise.
At 5 and 6 it waits forever. From
34 onward the rule also tolerates
continuous brightness errors up
to .03/n.

These results use the damped
nonlinear equation with the same
launch speed, calibrated brightness
and no timestamps. We need the
brightness scale at both event
levels and at each return's changing
threshold. [489](../489-order/)
also considers a different rule
using a single known reference
level, exp(−5π/2), even with an
unknown increasing response.

For an unknown phase ripple the
separate large-count guarantee in
485 still applies. We did not
extend that guarantee to small
rippled launches.

## How a wave can stall

The reader counts each return
from .004 up to .01 and back.
At the jth return it checks whether
the peak is below

    exp(−5π/4) exp(−5π/(8j)).

At the first lower peak it reports
j−1. The following [wave calculations](controls.csv)
show where this can go wrong.

| Starting turns | Peak checked | Height | Threshold | Outcome |
| ---: | ---: | ---: | ---: | --- |
| 5 | 6 | .007911 | .014204 | Stalls |
| 6 | 7 | .009651 | .014884 | Stalls |
| 7 | 8 | .010901 | .015415 | Gives 7 |
| 8 | 9 | .011853 | .015841 | Gives 8 |
| 9 | 10 | .012608 | .016190 | Gives 9 |

At 5 and 6 the stopping peak
already lies below the threshold.
It also falls short of the .01
needed to register a return.
Every later peak is smaller by
the energy identity, so waiting
longer cannot help.

### Post-plan deduction about the high gate

With exact calibrated brightness,
change only the high gate from
.01 to **.007**. Keep the low
gate at .004. Now the same rule
recovers **every pure count n≥5**.
The two missed peaks both clear
.007 and the preceding peaks clear
their decision thresholds. For
all larger counts the relevant
peaks already reach .01. The
wave rises and falls just once
per return, so lowering the gate
keeps the same maxima. This uses
the saved bounds and assumes
zero noise.

## Why it keeps working

[The proof](PLAN.md#all-pure-counts-from-nine)
follows the position and velocity
of the oscillator together. The
angle of that pair moves in one
direction, letting us bound the
time of every peak. The energy
bounds how high each one can be.
For every n≥9 the first n peaks
clear their thresholds. Peak n+1
is below its threshold and still
high enough to be seen. The
direct checks at 7 and 8 complete
the range for the original rule.

At 34 turns the 34th peak is about
.01971860. This is just .00001573
above the fixed level exp(−5π/4).
With the adjustment it clears the
threshold by **.00112133**. Peak 35
then falls short by .00106598.
Both differences exceed the allowed
error of about .00088235. The
[noise calculation](PLAN.md#keeping-485s-noise-budget-from-34)
covers all pure counts from 34
upward, including extra bumps on
the reported curves.

## What if we only wait for the first peak?

[482](../482-height/) estimates the
count from that peak alone. It
needs a rise to .75. Up to 10 turns
in our tests, even the first return
fell short. At 11 through 15 the
peak registered, but each estimate
rounded one turn too high. At 15
the estimate was about 15.589.
At 20 it was about 20.435, close
enough to round correctly.

The first-peak reader worked at
all tested counts from 20 through
100. We sampled that range and
left 16 through 19 untested.
This comparison uses [specific
counts](tests.csv). The general
small-count proof above concerns
the reader that waits for later
returns.

## Verification

Both independent calculations agreed
on all 23 count rows and 225 peak
rows. All forecasts passed. The
scripts integrate the nonlinear
amplitude, bound the error by
substitution into the equation
and enclose each peak between
opposite signs of the velocity.
The [peak table](controls.csv) gives
every return through n+1 for
34, 37, 38 and 55, and the three
returns nearest n otherwise.
Times help verify the calculation.
The reader uses heights and order.

Run these commands in this directory
with standard Python.

```sh
python3 -B small.py
python3 -B check.py --details
```

The first rewrites both tables.
The checker uses a different
system of equations, step size
and method of bracketing peaks.
Omit `--details` for a short report.
