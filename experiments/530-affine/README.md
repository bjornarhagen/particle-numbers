# 530 · Calibrate from launch and the first trough

**The camera can send just two normalized
peak heights even with an unknown gain
and arbitrary offset.** It can learn the
scale from launch and the first dark trough,
then discard those calibration values once
it has taken both measurements.

It needs some way to recognize that trough.
A prior range for the gain works even when
the largest permitted gain is over fifteen
billion times the smallest. If the range
is too wide, a very short noisy part of the
first descent can look like a whole movie.

## What information the camera has

Keep [515's wave and order-preserving clock](../515-stride/)
with n≥10⁷ and continuous observation from
launch. The trace is

    Y(t)=O+G[I(t)+η(t)],    |η(t)|≤ε=n^(−3/2),

with G>0 and offset O constant per launch,
and continuous η. This allows error Gε
in displayed units. [528](../528-gain/)
instead uses absolute error ε after gain,
with no offset and no calibration.

There is no clock information or external
signal identifying any subsequent peak,
trough or end of observation. A deterministic
reader must stop after a finite prefix.
We assume exact arithmetic including the
subtractions for arbitrarily large offsets.

## Read the two heights

Assume the camera knows L>0 with L≤G≤QL.
For Q≤15,811,300,000 do the following.

1. Store the launch reading. Wait for a
   drop of .999999 L. Track the minimum
   from that crossing until the reading
   rises .999999 L above the minimum.
2. Store that minimum as Ydark. Use

       (Y−Ydark)/(Ylaunch−Ydark)

   for all subsequent measurements. Wait for
   a reading at least .10, then at most .04.
3. Follow [the plan](PLAN.md#test-a-prior-range).
   Use the .04, .10, .04 gates to get each
   maximum. Retain the peak b immediately
   after the first one strictly below
   F=exp(−5π/8). Count m=floor(20√[π/(1−b/F)])
   more genuine returns. Save the last peak b′.
4. Send b and b′. Use the same stored b
   to calculate m at both ends. The reader
   applies the two cuts in the plan.

### Why the running minimum includes the trough

Let R=5/2, k=n/R, T=πR/2, z(t)=kt+Δ(t)
and A(t)=exp(−t/2). The physical phase
shift Δ has |Δ′|,|Δ″|≤.25. By [490](../490-ripples/PLAN.md#the-extrema-of-the-raw-signal)
true brightness I decreases from launch
until the first trough and rises to the
first peak. At z=π/2, (5) of [510](../510-quarter/PLAN.md#extend-the-height-estimate-through-time-four)
with its [refined remainder](../510-quarter/README.md#a-smaller-error-through-time-four)
gives I≤(1+7481/k)/k². Thus the true minimum
is less than 1.002/k²<.003ε. The true first
peak exceeds 1−π/[2(k−.25)] by the same
peak bound at the first center.

With the worst noise signs both the drop
and the rebound exceed G times

    1−π/[2(k−.25)]−1.002/k²−2ε > .999999.

While the true signal decreases no measured
rise can exceed 2Gε≤2QLε<.999999 L.
Thus the procedure starts by the trough,
cannot stop before it and stops by the
first peak. With e=η(0), d=(Ydark−O)/G,

    |d|≤1.003ε,      normalized trace=(I+η−d)/(1+e−d).

The denominator exceeds .999999. The trace
differs from I by at most 6ε using I≤1.01
through time four. Hence it is within 2/k
of A cos²z, since the raw error in that
approximation is below 1/k+10/k² by (5).
The reset at .10 then .04 reaches the next
descent. From there [510's gates](../510-quarter/PLAN.md#selection-with-continuous-error)
pick up all later peaks through the required
return.

If instead an external cue identifies a
window containing the first trough from
launch through at most the first peak, use
the minimum in that window. The rest works
for **every positive G** without the range.

### Why the calibration errors are affordable

For a full swing let tᵢ be the center defined
by z(tᵢ)=iπ, write Aᵢ=A(tᵢ), and let Hᵢ be
its true peak. By 510,

    .55<k²(Hᵢ/Aᵢ−1)<2,       Hᵢ>.135.

The measured peak is (Hᵢ+ηᵢ−d)/(1+e−d)
for some |ηᵢ|≤ε because the gate includes
the true and measured maxima. Write
xᵢ=−2 log(bᵢ/F) for this report and
yᵢ=tᵢ−T. Then

    xᵢ−yᵢ = 2 log(1+e−d) − 2 log(Hᵢ/Aᵢ)
             − 2 log(1+(ηᵢ−d)/Hᵢ).

The bound on the derivative of log around
one here is 1.000001, since 2.003ε/.135
is below 10⁻⁹. Therefore

    k^(3/2)|xᵢ−yᵢ| ≤ 4.01/√k
      +2.000002·2.003(1+1/.135)/R^(3/2) < 10.            (1)

As in [515](../515-stride/README.md#find-the-second-low-return)
the first low is at floor(n/2) or one later,
since the outer centers are at least .58/k
from the mark and 10/√k≤.005. For j the
stored index and x=xⱼ, the previous two
measurements satisfy xⱼ₋₂≤0<xⱼ₋₁. Using
adjacent gaps between π/(k+.25) and π/(k−.25)
and (1) gives

    3.131 < π/(1+.25/k)−20/√k < kx
      < 2π/(1−.25/k)+20/√k < 6.294.

Thus 0<kyⱼ<6.3. Since 1−b/F lies between
x/2−x²/8 and x/2, its product with k is
in (1.565,3.147). Even allowing the floor,

    19.8√k < m < 28.4√k.

The wait τ=tⱼ₊ₘ−tⱼ is below 90/√k so the
last swing ends by T+8.3/k+90/√k<4.

Subtract the two displayed log errors.
The launch term cancels. The common dark
reading d contributes only via

    |1/Hⱼ₊ₘ−1/Hⱼ| ≤ [exp(45/√k)−1+4/k²]/.135 < .2.

Consequently with x′=xⱼ₊ₘ,

    k^(3/2)|(x′−x)−τ| ≤ 8.1/√k
       +2.000002(2/.135+1.003·.2)/R^(3/2) < 7.7.

Bounding the two total errors separately
by (1) would cost 20 instead of 7.7.

Set r=mπ/(x′−x), P=rx. Since
k(x′−x)/m≥π/(1+.25/k)−7.7/(19.8 k)>3.14,
comparing r with the mean phase speed
mπ/τ and using |Δ″|≤.25 gives

    |r−k−Δ′(T)| < 7.7(1+.25/k)/(19.8·3.14)
                   + (6.3/k+45/√k)/4 < .132.

Thus |r−k|<.4 and the phase error satisfies

    |P+π(n/2−j)+Δ(T)|
       < 10/√k+(.4·6.294+.25·6.3)/k < .006.

Use [512's slope bound](../512-window/README.md#a-bound-that-uses-the-slope)
in both directions at T. With λ=1.2772585,

    |Δ(T)|+λ|Δ′(T)| ≤ (T−2.68+1.5394029+.1366614)/4
                        +.110005 < π/4+.2λ−.006−.132λ.

This proves both cuts for the true count.
Only two neighbors could pass the spacing
test. Their angular distances add to π/2
and the spacing distances total at least .4.
The strict joint cut keeps at most one.

## An obstruction even with unlimited storage

With a pure launch, u=exp(ikx)v(t) for
real v satisfying

    v″+v′/2+(k²−1)v+v³=0,      v(0)=1,   v′(0)=−5/4.

The energy v′²/2+V(v²) has derivative
−v′²/2, where V(s)=(k²−1)s/2+s²/4.
It bounds v and v′ globally. Increasing
s from 1 to 1+2/k² costs 1+1/k⁴>25/32,
more than the initial kinetic energy.
Thus I=v² always lies in [0,1+2/k²].

Take n=10⁷ at gain L with no noise or
offset. Consider the finite prefix through
the stopping decision. For Q≥15,811,400,000,

    2Q/(n+1)^(3/2)>1+2/k².

Take count n+1 and gain QL. Set the offset
so its noiseless launch reading lies at the
midpoint of the first trace's allowed range.
Compress the observation prefix into such
a short interval of this second launch
that the entire first range stays within
its displayed noise allowance. The strict
inequality and continuity permit this.
Choose continuous noise equal in displayed
units to the difference. Extend both clock
and noise continuously afterwards.

The two observations agree through the first
decision. This contradicts guaranteed recovery
and finite stopping. The same argument
excludes either one-sided gain bound alone,
since either allows an arbitrarily large
ratio. A supplied cue after launch can
invalidate this copying argument.

## Verification

All 96 [constructed measurements](tests.csv)
recovered the count. At n=10,000,001 the
first four rows illustrate waits of both
46,188 and 46,205. All five [controls](controls.csv)
matched the predictions. The two ratios
bracketing the change have respective
trigger and copying margins greater than
.00000458 and .00000058.

For the pure launches in the tests the
first trough reaches zero. Indeed v starts
positive and is negative at z=π by [490's
leading field bound](../490-ripples/PLAN.md#bound-the-smooth-part-of-the-moving-wave).
To realize Ydark use the chosen noise dε
from the plan around the trough. Join it
to the launch error while I>2ε, so no
earlier reading can fall below this dark
level. The peaks before the retained one
straddle the mark in the required order
by (1) since n is odd. The chosen offsets
.99ε from the center dampings are possible
because 2/k²<.01ε. Hold the needed noise
constant over each maximum and join it
continuously between windows. These are
possible measurements under the wave
bounds, without a simulation of all returns.

The [driver](affine.py) applies offsets
±10³⁰ and gains exactly to rational
approximations, then normalizes. The
[replay](check.py) cancels them algebraically
and works with heights relative to F. Both
check floors, decisions and rounding before
writing or comparing rows. The driver uses
a 10⁻¹²⁴ grid, Machin's formula, direct
exponential and a series for −log(1−z)
with z<.025. The replay uses a 2⁻⁴³² grid,
arctangents of 1/2 and 1/3, reciprocal
exponential and twice the inverse hyperbolic
tangent with argument below 1/60.

The alternating arctangent tails are below
one grid unit each. Limiting the driver's
π denominator to 10¹²⁴ costs at most one
further unit. Exponential tails are below
8·2¹⁶¹/161! for both. The omitted log
tails are below 10⁻¹³⁴ by geometric sums.
Allowing 10⁸ grid units per series covers
trims and input rounding by exp(2) for the
exponentials and the geometric bounds for
logs. Root floors or upper bounds on exact
inputs cost one unit. For the rows, height
and coordinate errors below 10⁻¹⁰⁸ suffice.
Deficits exceed 10⁻¹³ and log gaps exceed
10⁻⁵. Even squaring the unrounded counter
amplifies errors by less than 10³¹, and
height rounding scales by 10³⁵. Guards of
10⁻⁶⁵ and 10⁻⁷⁰ protect the two routes.
Printed heights round down at 10⁻³⁵ and
the control margins at 10⁻¹².

    python run.py 530
    python -B experiments/530-affine/check.py --details

## A narrower gap after the tests

The tables above use the original trigger
and obstruction. This deduction improves
both by focusing on the size of the **first
rebound**. It resolves every integer Q.

* Recovery works through Q=15,811,382,090.722.
* Guaranteed finite stopping and recovery
  are impossible from Q=15,811,382,090.729.
* The interval of width .007 between these
  sufficient bounds remains open.

Let M=10⁷, K=M/R and ε₀=M^(−3/2). For
recovery change both calibration thresholds
from .999999 L to aL, where

    a=.99999960723755.

The same proof applies since throughout the
claimed range

    2Q ε₀ < a < 1−π/[2(K−.25)]−1.002/K²−2ε₀.

### Why the launch drop need not fit in the noise

Measure displayed brightness in units of L.
Take the smaller gain to be one and the
count M+1. Use a pure wave with first peak
height H after launch. Write ε₁=(M+1)^(−3/2).
At k₁=(M+1)/R let z=π/(2k₁). Then

    H−2ε₁ ≤ (1−z+z²/2)(1+2/k₁²)−2ε₁
            < .99999960723795 < 2Q ε₀

for Q in the claimed impossible range. Here
we used the true peak bound at its center
t=π/k₁. In particular 2ε₁<H<1. Once this
first peak is reached the energy argument
above gives I≤H forever. Indeed v≠0 at
that peak, so v′=0 there and V increases
strictly with brightness.

Choose the admissible target trace

    Y(t)=max(I(t)−ε₁, ε₁).

Let t₀ be the first time I=H on the initial
descent. Up to t₀ the target decreases
strictly from 1−ε₁ to H−ε₁. After t₀
it stays between ε₁ and H−ε₁. A reader
must stop on this target. Use a finite
prefix through both t₀ and that decision.

Now take a pure wave at M, gain Q. Set its
offset so the noiseless displayed value at
launch is 1−H/2. During the initial segment
through t₀ choose the increasing time change
to make this noiseless value equal

    Y(t)−(H/2−ε₁).

This decreases strictly to H/2. The change
of time exists by inversion of the second
wave's first descent, which can easily
supply the drop 1−H as it goes to zero
in physical brightness. For the rest of
the prefix advance strictly but so slowly
that the noiseless value stays within

    Q ε₀−(H/2−ε₁)

of H/2. This radius is strictly positive.
Throughout the prefix the difference from
Y is at most Q ε₀. Supply that difference
as continuous displayed noise, then extend
as in the first copying argument. The two
counts are different and every observation
up to the decision is identical.

### Separate arithmetic check for the sharper bounds

Use 3.1415926<π<3.1415927 from either π
series above. This optional standard Python
check uses rational comparisons, squaring
positive quantities for the square roots.
It is independent of the original tables.

```python
from fractions import Fraction as F

M = 10**7
K, k1 = F(2*M, 5), F(2*(M+1), 5)
q0, q1 = F("15811382090.722"), F("15811382090.729")
a, b = F(".99999960723755"), F(".99999960723795")
top, bottom = F(316228, 10**16), F(316227, 10**16)
assert top**2 * M**3 > 1 > bottom**2 * (M+1)**3
assert (2*q0)**2 < a**2 * M**3
assert a < 1-F("3.1415927")/(2*K-F(".5"))-F("1.002")/K**2-2*top
z = F("3.1415926")/(2*k1)
assert (1-z+z*z/2)*(1+2/k1**2)-2*bottom < b
assert b**2 * M**3 < (2*q1)**2
```
