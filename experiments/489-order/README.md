# 489 · What survives when the clock and camera are both unknown?

**A single known brightness level can restore the
count.** With an evenly wound launch and exact
continuous readings, count the returns that rise
above exp(−5π/2). Skip the launch itself. Divide
that count by two and round up. This works from
five turns upward, even when the clock runs
irregularly and the brightness scale bends.

Without an intermediate reference, even the entire
history can have two exact explanations. The same
reported curve can come from a prime or a composite,
or from a Fibonacci count or its next neighbor.
Those explanations use different calibrations.

## One fixed brightness level

This result came **after** the planned checks. It is
a proof using [487's pure oscillator](../487-small/PLAN.md).
Keep the usual push, damping and radius R=5/2. Let
the clock be any continuous strictly increasing
change of time from launch. The detector can apply
any continuous strictly increasing remapping of
brightness fixing zero, one and the single marker

    x* = exp(−πR) ≈ .0003882.

Count completed peaks above x* until the first one
at or below it. Equivalently, count the excursions
strictly above the marker between consecutive
zeros, stopping at the first interval with none.
The first interval starts at the **first zero**.
There is one peak in each interval.

If n is the starting count and Hⱼ is the jth return
height, we will prove

    H₂ₙ₋₁ > x* > H₂ₙ₊₁.

The heights decrease strictly. Thus the number L of
returns above the marker is either 2n−1 or 2n, and
⌈L/2⌉ gives n. For five turns, nine and ten both
give five. An exact tie at return 2n is harmless.
The proof uses a single trace. It requires no earlier
measurement of a different count on the same device.
It assumes exact data and continuous observation
through about twice as many returns as turns.

### Why the marker works

The two parts of the wave complete a lap in
physical time 2πR. At that time the main oscillation
has made 2n brightness cycles. Its damping envelope
has fallen to x*. We need no prediction about which
side of the mark peak 2n lands on. The neighboring
peaks give us enough room.

Use [487's notation and angle equations](../487-small/PLAN.md).
Here T=πR, k=n/R, h=1/√(k²−17/16), q=t/h,
E=exp(−t/2), M=1+1.5h², b=atan h+atan(h/4).
Write the amplitude as exp(−t/4)Y(q) and
Y−iY′=ρ exp(iθ). The energy identity gives
M−h²M²/2≤ρ²≤M. The increasing phase has derivative
between 1 and 1+h²M≤1.52. Peak j has
θ=jπ−atan(h/4), so Y²=ρ²/(1+h²/16).
For n≥5 we have h<.584, M<1.512, hence 1<Y²≤M
at each peak. The proof of [487's time bound](../487-small/PLAN.md)
therefore gives

    jπh−(1.25+2M)h² ≤ tⱼ ≤ jπh−bh,
    1+.48h² ≤ kh = √(1+17h²/16) ≤ 1+17h²/32.

All peaks stay below one. Indeed the first occurs
at t₁≥h(π−1.25h)/1.52. For n≥6 this exceeds 3h²
since h<.462. For n=5 it exceeds .92. In both
cases exp(t₁/2)>M. The argument in 487 proves
strict decrease thereafter.

At return 2n+1 the time exceeds 2T+πh since
.96T−1.25−2M>0. Thus

    H₂ₙ₊₁/x* ≤ exp(1.5h²−πh/2) < 1.

For the earlier return at n≥6 we have b≥1.17h
from atan x≥x−x³/3. If n≥7 then h<.385, so

    t₂ₙ₋₁−2T ≤ (2T·17/32−1.17)h²−πh < 0.

For n=6 use .461<h<.4615 and
π(11h−5)<1.17h² instead. In both cases Y²>1
at the peak gives H₂ₙ₋₁>x*.

### The smallest case in the proof

For n=5 the time bound alone leaves a gap. Now
h²=16/47, .583<h<.5835, b≥1.13h and
15<t₉<2T+.41. To bound the remaining energy
use θ₀=atan h and 1≤θ′≤1.52. Changing variables,

    ∫₀^∞ E cos⁴θ dq
      ≤ ∫_{θ₀}^∞ exp[−h(θ−θ₀)/3.04] cos⁴θ dθ
      ≤ (3/8)·3.04/h.

Indeed cos⁴θ=(3+4cos(2θ)+cos(4θ))/8. Each
oscillating integral is negative. At frequency l=2,4
its sign is that of a cos(lθ₀)−l sin(lθ₀)
with a=h/3.04<.2. Use .52<θ₀<.54, for example
by the alternating arctangent series.

Integrate the energy derivative −h³E Y⁴/4
and use Y⁴≤M² cos⁴θ. At t₉ the potential
contribution h²E Y⁴/2 is below .001h²M²/2.
Hence

    ρ² ≥ M−(.57+.001)h²M²/2,
    Y² ≥ [M−.571h²M²/2]/(1+h²/16) > 1.25 > exp(.205).

This proves H₉>x*. We make no claim for n<5 or
for initial phase ripples in this argument.

## Why an unmarked detector can hide everything

The [planned comparison](PLAN.md) concerns pure
launches from **one million turns upward**. Brightness
always starts at one, reaches zero, comes back to a
lower peak, and repeats with ever smaller peaks.
There are no extra bends between peaks and zeros.
A camera free to change every intermediate brightness
can map corresponding peaks to each other and
interpolate. A clock free to change speed can then
match every rise and fall exactly.

This uses one increasing change of brightness and one
increasing clock for the entire history. The functions
are chosen for the pair of counts. If we instead
compare **two launches on the same detector**, the
larger count has the brighter first return. In fact
every corresponding peak is brighter. The ranking
survives any shared increasing detector response.

## How large a distortion?

For adjacent counts n and n+1 the smallest possible
maximum change to the brightness scale lies between
.367/n and .368/n. After multiplication by n it
tends to **1/e**. This same limit holds for the
smallest maximum brightness disagreement with a
calibrated detector and any increasing clock.

A clock running at the fixed rate ratio r from
[483](../483-drift/) nearly aligns the cycles.
Our exact match changes the time from rt by less
than 440/n² everywhere. Some change above .45/n²
is necessary. A constant rate alone misses even
the first zero once the long-run spacing has been
matched.

The detector can change very little in absolute
terms yet require a very large relative change at
low light. At peak number n² the larger count's
brightness is already 50 to 51 times the smaller
one's in all twelve [comparisons](controls.csv).
The ratio grows without bound at later peaks.
So the exact map from smaller to larger cannot
have a finite bound on its slope near zero.

## Checks

Two independent calculations agreed on all 48
[peak comparisons](tests.csv) and 12 controls.
Every forecast passed. The tests use estimates
proved from the equation. The one-marker argument
above is a separate deduction after those checks.

For 1,346,269 and 1,346,270 turns, the first peak
gap times n² is between 3.926 and 3.928. At peak
342,824, near physical time two, the gap times n
is between .3676 and .3681. This switch in scale
explains why a later peak can reveal so much more
when the detector is calibrated.

    python run.py 489
    python -B experiments/489-order/check.py --details
