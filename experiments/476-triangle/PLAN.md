# 476 · Can a wave expose a false early reading?

[473](../473-trigger/) watches continuously for the
first drop. What if we can only take individual
brightness readings, but can replay the same launch?
We predict exact count recovery with finitely many
readings per input, **no upper count and no common
limit on the number of readings**.

## Read two times at one site

Use [457's nonlinear wave, push and smoothness
bounds](../457-nodes/PLAN.md#what-to-look-for).
Write R=5/2, k=n/R and θ=x/R. The integer n≥10⁶ is
unknown. The initial phase is kx+ψ(x), the initial
velocity −5/4 times the field. Each of the first four
derivatives of exp(iψ) in physical distance has
magnitude ≤1/4. Write d=ψ′, so |d|,|d′|≤1/4.

Use **exact times, positions and arithmetic**. At time
t the measurement error in J=exp(t/2)|u(t,x)|²
can be as large as .0001t. Clip each reported value to
[0,1]. Represent it by the angle a=arccos√J on [0,π/2].

Let tⱼ=2^(−20−j) for j=−1,0,1,… . Start at θ=0.
Read time t₋₁. At each j≥0 read t=tⱼ and use
the previous reading at 2t. Write a for the angle
at t and b for that at 2t. Stop when

    .19≤a≤.41,     .39≤b≤.81,     |2a−b|>2t.                  (1)

Take two further readings at time t at θ=2π/3,4π/3.
At each of the three sites compute

    R(a/t−1/a).

Average and round to the nearest integer. We predict
the result is n. Returning to earlier times needs
identical replays or access to a stored trajectory
at the specified accuracy. This is not a chronological
sequence of shots on one free run.

## Why doubling the angle can fail

At either time write

    Δ(t)=[ψ(x+t)−ψ(x−t)]/2,
    c(t)=−1+17t/32−3(1−exp(−t/2))/4,
    Z(t)=kt+Δ(t)−c(t)/k.

By [469's estimate](../469-movie/PLAN.md#why-these-ratios)
the true J differs from cos²Z(t) by at most 2/k².
The ideal angle is the distance from Z(t) to πℤ.
Whenever the measured or ideal angle is in [.185,.81],
their difference is at most

    e(t)=3(2/k²+.0001t).

Indeed the brightness error is below 10⁻⁸ here. The
other angle must lie in [.18,.82] since the magnitude
of the derivative of cos² is above 1/3 throughout
that interval. Clipping cannot increase the error.

Adding the angles at two adjacent intervals gives
the angle of the long interval, up to the launch
velocity correction. At a **single** site use
|Δ(t)−td(x)|≤t²/8 to get

    |2Z(t)−Z(2t)−H(t)/k| ≤ .75t²,
    H(t)=c(2t)−2c(t)=1+.75[1−exp(−t/2)]².

The leading k terms cancel. In our time window
1≤H(t)≤1+t². Thus a small failure of doubling
is evidence about the size of k.

### The sign and whole turns

Brightness forgets sign and multiples of π.
Suppose the first two tests in (1) pass. Then modulo
π, Z(t) and Z(2t) are within e(t), e(2t) of some
signed a,b respectively. Opposite signs would put
2a+b within .001 of πℤ by the bound just proved.
But 2a+b lies in [.77,1.63]. Therefore the signs
agree. Since |2a−b|≤.43 no nonzero multiple of π
can occur either. We have proved

    ||2a−b|−H(t)/k| ≤ 18/k²+.0012t+.75t².                    (2)

For **every** trial where .2≤kt≤.4 the ideal
angles at t and 2t differ from kt and 2kt by at
most t/2+1/k<.000004. The measured angles pass
the windows, and (2) gives |2a−b|>2.49t.
The first trial starts at kt₀≥.38. Halving therefore
reaches this interval if we have not already stopped.
For stopping index j this costs j+4 readings including
the final two, with

    j≤max(0,⌈log₂(kt₀/.4)⌉).

Conversely whenever (1) passes,

    (2−.0012−.75t)kt ≤ 1+t²+18/k,

so kt<.51. Now Z(t)>0 since d≥−1/4 and
c(t)<0. Also Z(t)<π/2, so a really is within
e(t) of Z(t). In particular .189<kt<.411.
At every camera at that time the ideal angle
then belongs to [.185,.81]. At all three

    |a−kt| ≤ t/4+1/k+e(t) < .000003.

### From scale to individual turns

For each site, |1+c(t)|≤17t/32. It follows that

    |a/t−1/a−k−d|
        ≤ e(t)/t + t/8 + 17/(32k) + .000003/.18²
        < .0005,

using kt>.18. The last term bounds |1/(kt)−1/a|.
By [471's three-site estimate](../471-early/PLAN.md#why-averaging-three-works)
the average slope correction has magnitude below
.185. Thus the count error is below
R(.185+.0005)<.464 before rounding.

## Conditions that matter

**Independent errors on the two times.** Even
arbitrarily small positive time allowances at each
of t₀,2t₀ can break this method. Take the pure
n=10⁶ launch whose exact reports trigger at j=0.
Both values are strictly inside [0,1]. A sufficiently
large pure count can match them exactly by observing
at slightly different times. Indeed the normalized
picture is constant in space. On any short fixed
interval around either time, Z for the large count
sweeps many periods since its derivative is k−c′/k.
The true brightness varies continuously and comes
within 2/k² of zero and one by 469. Apply the
intermediate value theorem separately at each time.
If normalization uses nominal time, shrink each
interval so the damping discrepancy is smaller than
half the distance of either target from the endpoints.
The same reasoning applies. This obstruction permits
different offsets at the two times.

**Remove the inward velocity after damping.** Set
the raw launch velocity to −1/4 times the field, so
y=exp(t/4)u starts with y_t=0. Use a pure launch.
The amplitude solves [452's oscillator](../452-native/PLAN.md#a-single-oscillator)
with this changed velocity. Up to time 2t₀, variation
of constants at frequency k gives

    |y_amplitude−cos(kt)| ≤ 1.1t/k,

since the force has magnitude below 1.1 on the disk
of radius 1.001, excluding any first exit. Hence
cos²(kt) is an allowed report at every queried time
since 2.001·1.1/k<.0001. In the two angle windows
it always gives b=2a. This path never stops.

## Finite checks

For r=2,4,8,12,20 then σ=−1,1 let n be the nearest
integer to R(2ʳπ+.3σ)/t₀. This arranges a false first
appearance of the desired angle. Use the following
profiles in order with θ=x/R.

| p | Added phase |
| ---: | --- |
| 0 | zero |
| 1 | .26 sin(2θ) |
| 2 | −.26 sin(2θ) |
| 3 | .1 sin(3θ) |
| 4 | −.1 sin(3θ) |

These meet the derivative assumptions as in 471.
For each take s=−1,0,1. At each queried site and
time tⱼ use the synthetic brightness

    cos²[Z(tⱼ)+(−1)ʲ s·.00005tⱼ].

Compute its principal angle by reduction. Verify
2/k²≤.00005tⱼ at every used time. Thus even allowing
for the model error the report fits the true wave.

In `tests.csv` give 150 rows in this order

    r,sign,n,p,s,j,start,stop,shift,call,naive

Give j at stopping. At j=0 and at stopping give
|2a−b|/t as start and stop. Give the mean count
estimate minus n as shift. Round these three numbers
down in units of 10⁻⁹. Give the final rounded count
and the rounded answer if we omit −1/a. Predict

* the angle windows alone would pass at j=0 throughout,
  with start below .083,
* j=r+3, stop between 2.48 and 2.62, |shift|<.301,
* call always n, naive either n+6 or n+7.

For r=0,1,4,8,16,24,32 use n=10⁶·2ʳ and the pure
launch at s=0. In `controls.csv` give seven rows

    r,n,j,reads,stop,call,flat

Give the index, total shots, stop as before and
rounded count. For flat take the changed velocity
above and report cos² kt. Give the first stopping
index through r+5 or −1 if absent. Predict j=r,
reads=r+4, stop between 2.62 and 2.63, call=n and
flat=−1. Nontermination beyond those trials follows
from the proof.

Use rational enclosures throughout and decide with
unrounded bounds. The driver uses Machin's formula
for π, direct reduction by whole turns and Taylor
series for the sine and exponential. The checker uses
the arctangents of 1/2 and 1/3, builds higher angles
by doubling, a reciprocal exponential, and reduces by
half-turn sectors with reflection. Verify all rows
and scalar guards independently by default, with
extra reporting under `--details`. Retain any misses
and leave insufficient precision or disagreement open.
