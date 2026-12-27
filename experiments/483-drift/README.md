# 483 · A slow clock can hide a turn

**One more turn can look like a clock running about
one part per million slow.** At a million turns, the
first part of the brightness record can agree to
about five parts in a trillion. Wait longer and the
loss of brightness exposes the clock difference.

We compared pure, evenly wound launches with the
usual inward push and damping. All cameras see the
same raw squared length. Each possible explanation
of the record has one clock rate, within 1% of the
nominal rate, and one starting delay between zero
and .1. Both stay fixed for the run.

## How close can two movies be?

Take a count n of at least one million. Compare it
with any larger count. Measure disagreement by the
largest absolute brightness gap. Allow both clocks to
take the settings that hide the difference best.

| Nominal time available | What the proof gives |
| --- | --- |
| Through 4/n | An adjacent count can stay within 4.51/n². |
| Through 3 | Every larger count differs somewhere by more than .367/n. |
| All future times | An adjacent count can stay within .368/n forever. |
| Through 3 with a shared rate | Every larger count differs somewhere by more than .00006, even with separate starting delays. |

For a window through time three or longer, the best
gap times n tends to **1/e**, about .367879. This
is a result about continuous records. It leaves the
problem of choosing a small number of frames open.

## Why does e appear?

The brightness has two main parts. The oscillation
depends on the winding. Its fading envelope follows
exp(−t/2). A suitable clock rate for n+1 matches
the oscillations of n almost exactly. But less
physical time passes on that run. Its peaks are a
little brighter.

The difference in the envelopes is approximately

    (t/2) exp(−t/2) / n.

This reaches its maximum at **time two**. That is
where 1/e comes from. It depends on damping and the
clock mismatch. The [proof](PLAN.md) bounds the
nonlinear corrections at all times and shows why
an initial delay cannot cancel this effect. Its
peak comparisons use times when a reference cosine
is at its peak. The exact wave can peak slightly
earlier.

After removing damping at the true physical times,
the two aligned pictures stay within 18/n² forever.
This comparison needs the very clock information
missing from the observations.

## Try it on a label

At n=1,000,003, a prime, n+1 is even and composite.
Their aligned raw movies can share a midpoint record
with absolute errors of .184/n each. The same
construction works for each large Fibonacci count
and the next integer, which lies outside that
sequence. This limits **every** decision based on
those records, including adaptive readings.

The match is sensitive. In the [offset controls](controls.csv)
we aligned the initial phases and changed how fast the
second clock ran. For the prime example, equal rates
gave a brightness difference above .187 near time
1.96. Half the intended slowdown gave a difference
above .132. Making the slowdown 50% too large reversed
the sign. These controls allow the full wave error.

## Replay

Two independent calculations agreed on all 12
[aligned pairs](tests.csv) and 48 controls.
Every forecast passed. The tables store analytic
estimates in units of 10⁻¹². Both calculations
include the error bounds when testing the claims.

    python run.py 483
    python -B experiments/483-drift/check.py --details
