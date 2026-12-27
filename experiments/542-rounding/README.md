# 542 · Rounding after the camera chooses

**Even rounding to 16 decimal places can
make two different counts look identical**
under [537's rule](../537-choice/). Keeping
the same six measurements, the camera can
prevent this by avoiding labels too close
to a change of parity.

The new rule works for every n≥10⁷ with
any split of the original n^(−3/2) error
allowance between measurement and delivery.
The reader still receives just two heights.
It learns the wait, the count and the
absolute index of the selected start.

## A collision at 16 decimal places

Consider the first two pure waves in
[537's example](../537-choice/README.md#an-example).
The first available peak is at h=n/2. With
R=5/2 and F=exp(−5π/8), use center-damping
measurements F exp(−πR l/(2n)) at offsets
l from h, with a single change. At the larger
count, increase the first height by 10⁻¹⁸.
Use half the error allowance for sensing
and half for delivery.

| Count | Label j | Wait m | First height | First signed floor |
| ---: | ---: | ---: | --- | ---: |
| 11,808,000 | 0 | 61,500 | F | 0 |
| 13,248,000 | 1 | 69,000 | F+10⁻¹⁸ | −1 |

Both first floors have the requested parity.
The old camera therefore sends the first
pair in both cases. Since n=192m, the far
heights are identical even before rounding.
Rounding both values to nearest at 16 decimal
places delivers exactly the same pair,

    .1403669226941202,   .1375251477782813.

The first delivered height is just above
F. Both reader floors become −1, and the
[controls](controls.csv) give the larger
answer both times. No reader can distinguish
these two delivered pairs.

This failure persists for arbitrarily small
positive delivery allowances. Replace 10⁻¹⁸
by δ>0. At δ=0 the short-gap estimates lie
strictly inside their wait bins as shown
in [531](../531-pilot/README.md#why-simply-dropping-the-bit-fails).
The wait is thus unchanged for sufficiently
small δ. The larger count's first A value,
defined below, is then strictly between −1
and 0. Both cameras choose the first pair.
Add the same δ to the first height of the
smaller count during delivery and change
nothing else. The pairs coincide. All six
measurements are feasible since 2/k²+δ
is below half the sensor budget n^(−3/2)
for small δ, by [515's true peak estimate](../515-stride/README.md#find-the-second-low-return).
One may use continuous offsets held through
each measurement and joined at low brightness.

## A rule with room for delivery errors

Use [the original camera](../537-choice/README.md#camera-and-reader).
Let ε=n^(−3/2) and choose 0≤λ≤1. Allow
continuous sensor error at most λε and a
change of at most (1−λ)ε to **each** of
the two numbers after selection. For example
a half split allows rounding both numbers
to 16 decimals whenever n³≤10³². A fixed
decimal precision alone cannot enforce the
error bound at arbitrarily large counts.

Given the first available height b₀ and
its successor b₁, set xᵢ=−2 log(bᵢ/F).
The initial x₀ must belong to [−.12,.019998]
before the first x>.019998. Choose the
largest j≥0 with

    uⱼ=2000(9/8)ʲ ≤ √[π/(x₁−x₀)],

or zero if none. Set m=floor(30uⱼ)+1500.
This happens only once at the camera.

Consider the three pairs bᵢ,bᵢ₊ₘ with
i=0,1,2. For each put

    Dᵢ=xᵢ₊ₘ−xᵢ,     Aᵢ=630π xᵢ/Dᵢ².

Send the first pair meeting both conditions.

* The floor of Aᵢ has the same parity as j.
* Aᵢ is at least .03 from every integer.

In the collision above the camera now
takes i=1 for the smaller count and i=2
for the larger one. Both answers survive
the same rounding.

The reader computes A from the delivered
pair and uses floor(A) modulo two as the
bit in [531's reader](../531-pilot/PLAN.md#reader).
Round floors down even at negative A. The
window was an input test at the camera.
Do not require the delivered height to pass
that same test.

## Why the choice exists

By [537's step bounds](../537-choice/README.md#why-one-of-the-three-pairs-always-works)
the original A values satisfy

    .64 < Aᵢ₊₁−Aᵢ < .92.

For one requested parity the allowed set
is the union of closed intervals
[r+.03,r+.97] over all integers r of that
parity. Each has width .94. A single step
cannot jump across one. If all three values
missed the allowed set, all three would be
in the same gap. But a gap has length 1.06,
and two steps cover more than 1.28. Thus
a choice always exists.

## Why the reader gets the same floor

Write k=n/R and K=4·10⁶. Omit the selected
index i and put bars over quantities formed
from delivered heights. For analysis use
the actual wait on both pairs,

    s=mπ/D,       s̄=mπ/D̄.

The reader will infer this wait only after
reading the parity. No second timer is set
from the delivered values.

Each delivered height is within ε of its
true peak by the triangle inequality.
Hence each x, before or after delivery, is
within η=3.78/k^(3/2) of the corresponding
phase center time minus T=πR/2 by
[515](../515-stride/README.md#find-the-second-low-return).
In particular |x̄−x|<2η. The short gap at
the camera already ensures

    uⱼ−1.5 < √k < (9/8)uⱼ+1.5,
    26.6√k < m < 30.8√k.

All three original starting x values lie in
[−.12,.02], so the true starting center
differs from T by at most .12+η and occurs
by T+.02+η. These are the only start bounds
needed for [531's time, phase and spacing
estimates](../531-pilot/README.md#why-the-bit-works).
They hold even if x̄ moves outside the
original window. Therefore both gaps give

    |s−k−Δ′(T)| < .127,    |s̄−k−Δ′(T)| < .127,

with Δ the shift in 531. Each speed differs
from k by less than .377. They differ from
one another by less than .254.

Now A=630 s²x/(πm²). Set e=.377/K. Then

    |Ā−A| ≤ 630/(πm²) [s̄² |x̄−x|+|s̄−s| |s̄+s| |x|]
           < 630/(π·26.6²) [7.56(1+e)²/√K+.508(1+e)·.12]
           < .02.

Thus a starting margin of .03 preserves
the floor. The recovered parity, unchanged
bound on j and delivered speed and phase
estimates give j, n and the selected index
by 531. This proof assumes exact arithmetic
on the original measurements inside the
camera and on the received numbers inside
the reader.

## Verification

The [200 camera cases](tests.csv) chose
starts 0,1,2 respectively 112,69,19 times.
Seven decisions changed from the old rule.
All 1,000 deliveries recovered the same
floor, wait label, count and selected index.
For each case these included all four
extreme delivery sign combinations and
nearest rounding at 16 decimal places,
using λ=.5. The .45ε prescribed sensor
offsets plus the physical peak approximation
cost below .5ε since
.45+2.125R²/√n<.5 as in 537.

The final [control](controls.csv) starts
at the exact lower window edge. Take
n=10,049,824 and l=153,550 in the
[planned search](PLAN.md#lower-window-edge).
The first measured height is F exp(.06),
so x=−.12. Adding ε/2 to this height sends
the delivered x below −.12. The wait label
is still zero, both floors are −102,816
and the recovered index is 4,871,362.

The [driver](rounding.py) searches by l,
taking the nearest even n to lπR/.12.
Every possible hit must be within one
of that real number by the search test.
The [checker](check.py) instead walks
through every even n through the first
hit and tests the squared residual.
The checker brackets the centers of all
six heights in each trial, including this
edge. It verifies the reports against the
peak bounds with the half-sized error
budget.

The arithmetic follows [537](../537-choice/README.md#checks)
with 145 decimal digits and a 470-bit
independent grid. The same bounds on log
arguments, gap sizes and 10⁻⁵⁵ comparison
guards apply. Shifts by exactly ε/2 are
defined before approximation. At b=F the
floor is exactly zero, and the lower window
edge uses the exact exponential identity.
The 16-place deliveries are rounded by
guarded comparisons and scaled as integers
for display. All table heights round down
in units of 10⁻³⁰ after the delivery step.

Run from this folder using the 531 and 537
siblings or the staged source and replay
copies of each.

    python -B rounding.py
    python -B check.py --details
