# 482 · Three cameras can count without a clock

**The brighter the first return,
the less time the wave has had to
fade.** That effect lets us recover
the number of turns from three
peak heights. We can even speed
up or slow down each recording
independently. We only need the
events to stay in order.

Our [derivation](PLAN.md) applies
to the [smooth launches of 457](../457-nodes/)
from a million turns upward. The
launch speed, damping and brightness
scale are known. The launch can
have an unknown phase ripple.

## How to read a return

Watch raw brightness continuously
from launch. At each site wait for
a fall to .25, a rise to .75 and
a fall to .25 again. Keep the
highest reading h between the
last two events. This avoids
counting tiny bumps on the way up.

Compute a local slope from each h,

    (π/2)/(1−h) − (π²/8+25/16)/(π/2).

Average over three equally spaced
sites. Multiply by 2½, the ring
radius, and round. The derivation
bounds the error before rounding
by .484 turns. The subtraction
matters because the peak shifts
a little under damping and the
initial inward push.

For a million turns and a ripple
.26 sin(2θ), one [test](tests.csv)
gives a first-site estimate about
**.52001 turns too high**. The ripple
steepens the wave there and
flattens it elsewhere. Combining
all three leaves only .000008 turns
of error, rounded up. Some ripples
can still bias all three sites the
same way. The [smoothness limit](../471-early/PLAN.md#why-averaging-three-works)
keeps that bias small enough.

## What it costs

For n turns, absolute error at most
.05/n² throughout the trace is
sufficient. A fixed position error
of .005 in physical distance is
allowed at the same time.

| Turns | Brightness error | Fractional bits for that step |
| ---: | ---: | ---: |
| 10⁶ | 5 × 10⁻¹⁴ | 45 |
| 10¹² | 5 × 10⁻²⁶ | 85 |
| 10¹⁸ | 5 × 10⁻³⁸ | 124 |

The [alternative bound](PLAN.md#turn-the-estimate-into-a-count)
.002 times the squared brightness
loss works without a count limit
but requires an exact reading at
launch. In both cases continuous
observation is a strong assumption.
A camera taking occasional frames
might miss the peak altogether.

Two opposite cameras can give
identical **exact peak heights** at
neighboring counts. Even the whole
early history can be ambiguous with
errors of 6/n². Each of two pure
waves can give the same recording
if the playback rates differ a
little. This last bound covers the
[early window](PLAN.md#two-limits)
through the first return.

## What we checked

The 75 [test rows](tests.csv)
use synthetic peak heights. The
wave bounds show each can occur
with a legal detector bias. We
tested the calculation from those
heights and checked the margins
of the proof. The scripts do not
step the wave through time.

Every three-site call succeeded.
The first site alone missed 30.
Omitting the subtraction missed
all 75 by four or five turns.
The five [control rows](controls.csv)
confirmed the predicted signs,
precision costs and neighboring
count gaps. Both independent
calculations agreed on every row.
All forecasts passed.

Run these commands from this
directory with standard Python.

```sh
python3 -B height.py
python3 -B check.py --details
```

The first rewrites both tables.
The second reconstructs the peak
by a different trigonometric
formula and checks all rows. Omit
`--details` for the short report.
