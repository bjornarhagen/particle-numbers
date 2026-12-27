# 469 · Three frames to count the turns

[465](../465-twins/) made two **whole** brightness
pictures almost agree at one instant. What happens
if we watch a little motion? We predict that four
cameras taking three frames each can recover the
**whole starting count** in a known range. The
phase error may have any frequencies consistent
with [457's smoothness bounds](../457-nodes/PLAN.md#what-to-look-for).

## What to measure

Keep the same nonlinear wave and launch. Write
R=5/2, k=n/R, γ=π(3−√5)/2, T=Rγ. Here n is
the number of turns at launch. Use physical
distance x and angular position θ=x/R. The
initial phase is kx+ψ(x). In physical distance,
the first four derivatives of exp(iψ) each have
magnitude ≤1/4. The initial length is one and
initial velocity is −5/4 times the initial field.
Assume ψ is smooth, real and periodic.

Take N≥2,000,000 known and N/2≤n≤N. At angles
0, π/2, π, 3π/2 take brightness readings at

    T−h,  T,  T+h,       h=πR/(8N).

These times lie in [0,3] since T<2.99996 and
h<1/N. Assume exact timing, positions and
processing. Allow independent absolute errors
up to **.004/N** on J=exp(t/2)|u(t,x)|², using
the corresponding time in each normalization.

At one site let X₋, X₀, X₊ be twice the three
reported brightnesses minus one. Estimate an
angle β in [.39,.79] by one of two rules.

* For |X₀|≥.5, choose the angle whose **cosine**
  is closest to (X₋+X₊)/(2X₀).
* Otherwise choose the angle whose **sine**
  is closest to |X₋−X₊|/(2√(1−X₀²)).

Use the corresponding endpoint if necessary.
Multiply the angle by 4N/π. Average these four
local count estimates and round to the nearest
integer. Predict this gives n, even if the wave
passes through zero during its evolution.

## Why these ratios?

By [457's expansion](../457-nodes/PLAN.md#what-the-camera-sees)
with coefficients at the actual time t, write

    Δ(t,x)=[ψ(x+t)−ψ(x−t)]/2,
    c(t)=−1+17t/32−3(1−exp(−t/2))/4,
    Z(t,x)=kt+Δ(t,x)−c(t)/k.

Then |J−cos² Z|<2/k² throughout our interval.
Indeed as in [466](../466-bands/PLAN.md#what-goes-into-the-picture)
the Taylor shift leaves at most

    1+5/16+1/16+1/4+81001/k < 2

on the k² scale, using |c|≤1 and k≥N/5.
Define

    s=[ψ′(x+T)+ψ′(x−T)]/2,
    α=2Z(T,x),     β=2h(k+s).

The first two derivative bounds give
|ψ′|,|ψ″|≤1/4 by differentiating exp(iψ).
Thus |s|≤1/4, |Δ_tt|≤1/4. Since |c′|≤17/32,
2Z(T±h,x) differs from α±β by at most

    h²/4 + 17h/(16k) < 6/N².

Therefore before measurement error the X values
differ from cos(α−β), cos α and cos(α+β) by
at most 106/N². With the errors, each is within
q=.0081/N. Also .39<β<.79 by the count range.

The sum of the two ideal neighbors is
2 cos α cos β. Their difference is 2 sin α sin β.
When using the sum the cosine estimate is within
4q by |X₀|≥.5. When using the difference we have
|cos α|<.501. The error in √(1−X₀²) is below
q by differentiation there. The denominator
after taking the half difference exceeds .86,
so the sine estimate is within 3q.

Clipping to the stated range cannot increase the
error in the sine or cosine. On this interval
sin β>.38 and cos β>.70. Thus either inverse
has angle error below 11q. Multiplying by 4N/π
yields a local count within .114 of n+Rs.

## Why only four cameras?

The four unknown shifts Rs need not vanish
individually. Average them. We are taking the
mean of ψ′ at **eight** initial positions,
the two points feeding each camera.

At T₀=3πR/8 instead of T, those eight points
would be evenly spaced. For a function with
derivative bounded by 1/4, the error of the
mean over eight evenly spaced sites compared
to the circle mean is at most πR/64. Integrate
the distance to the nearest site over each cell.
The true mean of ψ′ is zero by periodicity.
Moving each site by |T−T₀| costs at most
|T−T₀|/4 more. Consequently

    .114 + R[πR/64+|T−T₀|/4] < .46.

The total error is below half a turn. This is
why the ripple can be far more general than
the one-cycle profile in [461](../461-sixsites/).
We now assume a known factor-of-two count range
and three precise times.

## A raw camera budget

The result uses brightness alone. The normalized
reading is exp(t/2) times the raw squared length
at nominal time t. One sufficient way to meet
the .004/N bound allows simultaneous errors of

    .0005/N     in each raw brightness,
    .001/N      in physical position x,
    .001/N²     in clock time.

The entire time window still lies in [0,3].
For the shifted cosine model above we have
|Z_x|≤.25, |Z_t|≤.401N and the derivative
of cos² has magnitude at most one. Comparing
the actual and nominal J adds at most 100/N²
for the two residual errors. The raw measurement
error costs at most 4.5·.0005/N. Using nominal
instead of actual time in the exponential costs
at most .002/N² since J≤2. Altogether

    (.00225+.00025+.000401)/N + 100.002/N² < .004/N.

These are sufficient tolerances, with no claim
of optimal clock or position accuracy. The
[one-frame count](../462-sparse/) also keeps
arrow directions and assumes a single sine
ripple. This measurement trades those requirements
for accurate timing and a narrower count range.

## Try to hide 89 extra turns

Let n=Fⱼ≥10⁶, N=2n and m=n+89. Keep n pure
and add a four-cycle phase to m. Put

    r=89γ−34π,     ψ(x)=−r sin(4θ)/sin(4γ).

Here |r|<.016 and |sin(4γ)|>.99. This is allowed
by 457. For derivatives one through four, take
the bounds .0162(4/R)ˡ on ψ and differentiate
exp(iψ) by the product rule.

At all four sites Δ(T,x)=−r. Thus α at both
counts agrees modulo 2π except for the c/k
correction, of difference below 1780/N² since
both wave numbers are at least N/5. The β values
differ by at most 2(89/R+.25)/N. It follows that
at all twelve readings the actual J values differ
by at most

    (89/R+.25)/N + (890+106)/N² < 36/N.

With errors of 18/N the midpoint reports hide
the count and even the Fibonacci label. This
establishes the order 1/N for this particular
camera and clock choice. It gives no universal
bound for other ways to observe motion.

## Finite tests

Use j=31,32,35,36,40,41. For each, put F=Fⱼ
and N=2F. Use the following six cases in order.

| Case a | Count n | Added phase |
| ---: | ---: | --- |
| 0 | F | zero |
| 1 | F+1 | zero |
| 2 | F+2 | zero |
| 3 | F+2 | sin θ /4 |
| 4 | F+89 | the four-cycle phase above |
| 5 | 2F | zero |

For each case take t=−1,0,1 in order. At each
site use the ideal three cosine values above
as X. Add t sign(cos α)·.0078/N to both outside
values and subtract it from the middle value.
These synthetic reports are possible on the
true wave since .0039/N+53/N²<.004/N.

In `tests.csv` give 108 rows

    j,a,t,n,sum,shift,call,only

Give the number of sites using the sum branch,
the average count estimate minus n rounded down
in units of 10⁻⁹, the rounded count and the
rounded count using **only** the sum branch.
Predict branch counts 4,4,0,1,4,4 by case.
Predict every call correct and only=n except
in case 2 where only=n−t. At t=0 and a≠4 the
unrounded estimate is n exactly by averaging
the unperturbed β values. Treat this algebraically.

In `controls.csv` give six rows for cases 0
and 4 compared, one row per j,

    j,N,left,middle,right

All four sites are equivalent. For each of
the three times give N times the absolute
difference in ideal brightness, i.e. half
the difference of the corresponding cosines
in absolute value, scaled by N. Round down
in units of 10⁻⁹. Include 106/N on either
side before judging the actual difference.
Predict the middle gap below .001 and the
other two between 13 and 14 in these units.

Use two independent standard Python routes
with rational bounds. The driver uses direct
phase reduction, Machin's formula, integer
square root, exponential and cosine series,
and bisects for each angle using the indicated
ratio. The checker uses root bisection, π
from arctangents of 1/2 and 1/3, reciprocal
exponential, the alternating Fibonacci error,
and angle addition. It locates the estimated
count directly using cross products and
the double-angle cosine for the sine branch.
Check scalar and smoothness bounds. Certify
all floors, decisions and intervals. Keep
misses and leave disagreements or inadequate
precision open. Compare all rows by default
with extra reporting under `--details`.
