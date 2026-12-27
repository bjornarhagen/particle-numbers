# 485 · One camera can count the turns by watching the wave fade

**A single point is enough if we
watch through one more return
than the number of turns.** We
only need to know the order of
the readings and how bright they
are. A recording may speed up
and slow down arbitrarily.

The [derivation](PLAN.md) covers
any starting count n from 100
million upward with the [smooth
ripples of 457](../457-nodes/).
The launch, ring size, damping
and brightness scale must be
known. The count is unknown.

## Why the far side matters

Imagine two parts of the wave
arriving at the camera from opposite
directions. Usually the two paths
bring different parts of the
starting ripple into view. After
half a lap they both lead back
to the **same point on the far
side**. The ripple then contributes
zero phase difference.

For n starting turns this happens
at the center of return n in
the leading approximation. We
[bounded the shift](PLAN.md#why-the-threshold-is-slightly-lower)
for the full nonlinear wave.
The height there is very close
to the remaining brightness after
half a lap, F = exp(−5π/4), about
.019703. The next peak is lower.
The reader places a threshold
between them.

## Reading the wave

1. From launch wait for raw brightness
   to fall to .004.
2. Count one return each time the
   reading rises to .01 and falls
   to .004 again. Keep the maximum
   between these two events. This
   prevents small bumps from counting
   as extra returns.
3. At return j compare that maximum
   to F exp(−5π/(8j)). The first time
   it is lower, give **j−1**.

For 100 million turns one of the
[stress tests](tests.csv) uses a
ripple −.1 sin(3θ) and slightly
low reported heights. The peak
at return 100,000,000 clears the
threshold by about 9.69 × 10⁻¹¹.
The next falls short by about
6.77 × 10⁻¹⁰. The reader then stops.

## What we gain and pay

[482](../482-height/) watches one
return at three sites and needs
absolute brightness error of
order 1/n². Here we can tolerate
**.03/n** at one site. At 100
million turns that is 3 × 10⁻¹⁰,
or a step of 32 fractional bits.
But we count 100,000,001 returns.
We assume continuous observation
and exact processing. A fixed
frame rate could skip returns.

Why adjust the threshold at all?
For sufficiently large counts the
true nth peak exceeds bare F by
about .01850/n². A slight negative
bias can hide it. The adjustment
puts both last decisions about
**.03869/n** from the cutoff. The
[boundary calculation](PLAN.md#what-happens-right-at-the-boundary)
gives the exact limiting coefficient
5πF/8 for this rule. Any smaller
fixed coefficient works eventually.
At equality a negative bias can
already make it stop too soon.

### Post-plan deduction about precision

We can tighten the error budget
as we count, as in [484](../484-pace/).
During return j allow the smaller
of .0001 and .03/j. Use j=1 from
launch. Switch to the next budget
at the .004 hit completing each
return, including that instant.

The same event proof works because
the report stays within .000101
of the damped cosine square. Both
the actual and reported maxima
are still inside the selected
interval, so the current budget
controls their difference.
For 5≤j≤n, multiply the lower
bound on the true margin by j.
With a=5π/8 this gives at least

    F [a−a²/(2j)−532R²/n] > .03,    R=5/2.

The first four centers occur
before time .001 and clear the
threshold easily. At n+1 the
budget is tighter than .03/n.
Thus setting precision can use
the observed returns alone.

## Verification

Both calculations agreed on all
135 [return rows](tests.csv) and
five [controls](controls.csv).
All forecasts passed, including
the two lower test counts where
the error bound leaves the sign
at bare F unresolved. The cases
use synthetic maxima allowed by
the wave bounds. The programs
check the bounds and the last
three decisions, without stepping
through millions of cycles.

Run in this directory using
standard Python.

```sh
python3 -B lap.py
python3 -B check.py --details
```

The first rewrites both tables.
The checker independently solves
for the return centers and verifies
the rows. Omit `--details` for the
short report.
