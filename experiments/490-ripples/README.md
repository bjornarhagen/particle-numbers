# 490 · One brightness marker survives smooth ripples

**One camera can recover the starting count from
a million turns upward**, even with an unknown
smooth ripple in the launch. The camera can stretch
time and bend the brightness scale. Each change
must be continuous and strictly increasing. We
need one known mark on the brightness display.

The [proof](PLAN.md) uses the damped nonlinear
ring with radius 2½, the usual inward push and
[457's bounds on the starting ripple](../457-nodes/).
Keep the camera at any fixed point. Observe
brightness continuously from launch.

## How to read it

Mark the display at the reading corresponding
to raw brightness exp(−5π/2), about .0003882.

1. Skip the launch. Count local maxima.
2. At the first maximum at or below the mark,
   stop. Divide its index by two and round down.

For example, either peak 2,000,000 or 2,000,001
as the first low peak gives **1,000,000 turns**.
We need enough of the descent to tell we passed
a peak. The rule never asks whether the valleys
reach zero or how long the wave took.

## Why it works

The wave arriving from each direction carries
a different part of the starting ripple. After
each has traveled one full lap, both carry the
same original phase correction. The difference
cancels. This sets the center of return 2n for
n starting turns. Damping over one lap gives
the reference brightness.

Two things could still go wrong. The ripple might
introduce extra bumps. Or the peaks might shift
far enough in height to cross the mark too early
or too late. The [derivative bounds](PLAN.md#the-extrema-of-the-raw-signal)
give one peak and one valley per swing up to
the required stop. The [height bounds](PLAN.md#heights-near-the-marker)
put every peak through 2n−1 above the mark
and peak 2n+1 below it. Later peaks cannot
change the answer.

## How accurate is the mark?

A fixed relative error up to **2/n** in the
physical reference level is allowed. At a million
turns this is two parts per million. In the
[first test](tests.csv) the peak just before
the full lap is at least 2.55 parts per million
above the reference. The one just after is at
least 2.55 parts per million below.

This guarantee concerns the level used for
comparison. Arbitrarily small bumps in the
trace could create extra local extrema. We
assume exact observations of the transformed
curve. A finite frame rate could miss peaks.
[491](../491-tolerance/) studies the distinction
between calibration errors and signal noise on
pure launches.

### The center and the peak are different

At 10¹⁶ turns and above a [finer estimate](PLAN.md#which-of-the-two-peaks-stops-the-count)
shows peak 2n is already below the exact mark.
The small difference matters here. At 10¹⁶
the peak falls short by between 1.79 and 2.06
in units of M/k², where M is the reference
and k=n/2.5. At the full-lap instant the
shortfall exceeds **42** such units. Sampling
that instant instead of the maximum can change
the comparison with a slightly shifted mark.

## Verification

Both independent calculations agreed on all
54 [peak comparisons](tests.csv) and three
[refined controls](controls.csv). All forecasts
passed. The coarser bounds leave peak 2n's
exact side unresolved as predicted. The scripts
verify the proof margins and enclose peak
heights. They do not simulate millions of
individual returns.

From this directory run

```sh
python3 -B ripples.py
python3 -B check.py --details
```

The first command regenerates both tables.
The second independently solves for the
phase centers and checks every row. Omit
`--details` for the shorter report.
