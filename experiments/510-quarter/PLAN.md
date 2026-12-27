# 510 · Can a different mark replace the second camera?

[500](../500-placement/) reads the count from
four heights with a golden marker. Try a
single camera and move the reference time
to **a quarter lap**. Adjacent counts now
predict phases π/2 apart. A large phase error
can still exchange their apparent roles.
We will use the separation of the two heights
to decide how large a phase error is possible.

## Predictions and rule

Use [457's smooth damped ring](../457-nodes/PLAN.md),
radius R=5/2, physical distance x, and integer
n≥10¹⁰ without an upper bound. Start with
exp(i[kx+ψ(x)]) and velocity −5/4 times the
field, k=n/R. The real angle error ψ is smooth
and periodic. The first four physical derivatives
of exp(iψ) have magnitude at most 1/4. Set

    T=πR/2,     F=exp(−T/2).

At one fixed site observe raw squared length,
allowing a continuous additive error at most
.1/n² and any continuous strictly increasing
clock change covering the required events.
Starting at launch, wait for .04, then .10,
then .04. Keep the maximum report from .10
to .04. Repeat from waiting for .10. At the
first such maximum l below F, retain l and
the preceding maximum h. **Only these two
heights** reach the reader.

Use exact arithmetic and put

    w=b/F−1,    v(b)=w−w²/2,
    d=v(h)−v(l),    f=v(h)/d,    r=π/(2d).

List integers N≥10¹⁰ satisfying

    |r−N/R| ≤ .3954.                                          (1)

For each put

    u=max(0, |r−N/R|−.1454),
    B(u)=T/4−2(.25+u)²−.011+.000001.

Keep N when

    π dist(f−N/2, integers) < B(u).                           (2)

Predict that exactly one candidate remains
and is the true count. No prior period of
the ripple is assumed. We still need about
n/2 swings of continuous observation, an
exact mark and increasingly precise reports.
The gates, phase and spacing all use the
specified damping and launch.

Also predict failure of simple rounding using
only r and of the nearest-phase choice between
the two candidates. At the larger error .14/n²
we predict a common pair of reports at adjacent
counts even if both numbers are used optimally.

## How much does the ripple shift a return?

At the camera write

    Δ(t)=[ψ(x+t)−ψ(x−t)]/2,     q=Δ′,    D=q(T).

We have Δ(0)=Δ(2T)=0 by periodicity. The
derivative q is the mean of the two incoming
slopes ψ′. Thus |q|,|q′|≤.25 and |Δ|≤T/4
on this interval. We claim

    |Δ(T)| ≤ T/4−2(.25+|D|)²−.011.                            (3)

Choose the sign so Δ(T)≥0, replacing ψ by
−ψ if needed. On 0≤s≤T the two nonnegative
functions .25−q(T−s) and .25+q(T+s) each
have integral T/4−Δ(T). Take the one with
larger initial value and call it y(s). Put
δ=y(0)=.25+|D|. Then |y′|≤.25. A straight
descent to zero already costs area 2δ².
It cannot turn sharply enough at the bottom.

### A speed bound near the bottom

Write y=.25+(a+b)/2 where a,b are signed
launch slopes evaluated with speeds ±1.
Each satisfies

    |a|≤.25,     |a″−a³|≤.25,

by the first and third derivatives of the
unit phase after division by that phase.
For y≤1/8 the mean m=(a+b)/2 is negative.
The mean of their cubes is m³+3m(a−b)²/4,
at most m³. Hence

    y″≤.25−(.25−y)³    when y≤1/8.

If descending, continue to the next stationary
point using the global smooth periodic profile
for y. Integrate after multiplying by −2y′,
and use nonnegativity of the terminal height.
At a descending point of height z≤1/8,

    y′² ≤ 2 ∫₀ᶻ [.25−(.25−s)³] ds ≤ .486 z.

For the last inequality the average integrand
is largest at z=1/8. Use speed limit V(z)=√(.486z)
up to 1/8 and .25 above it. At an upward point
the inequality y′≥−V(y) holds too.

Before reaching any positive height the time
needed to descend to it is at least the integral
of 1/V from that height to δ. This follows by
differentiating the integral along the path,
splitting at 1/8 or using its locally Lipschitz
primitive away from zero. Descent at the maximum
speed would finish in at most

    4(.5−1/8)+2√[(1/8)/.486] < T.

Thus this fastest descending graph, extended
by zero, bounds y from below throughout. Its
area is

    ∫₀^δ z/V(z) dz
      = 2δ² + (2/3)√[(1/8)³/.486]−2(1/8)² > 2δ²+.011.

This proves (3).

## Why the candidate list works

We prove below that the two measured heights
obey

    |r−k−D| < .1454,
    π dist(f−n/2−Δ(T)/π, integers) < .000001.                 (4)

Thus n passes (1), and u≤|D| there. By (3)
it passes (2). The interval in (1) has length
2R·.3954<2, so the only competitor differs
by one. For two adjacent candidates u₀,u₁
their sum is at least .4−2×.1454=.1092.
Concavity and monotonicity give

    B(u₀)+B(u₁) ≤ 2 B(.0546) < π/2.

Their predictions differ by π/2 modulo π.
Hence both cannot pass. This treats both
directions of the phase wrap, even if one
report equals the marker.

## Extend the height estimate through time four

Use the field approximation W and the notation
of [457](../457-nodes/PLAN.md#approximate-the-moving-field),
with A(t)=exp(−t/2), z=kt+Δ and

    c=−1+17t/32−3(1−A)/4,    B₀=1+5(1−A)/16,
    κ=B₀−c/2+1/16,    S=ψ′(x+t)+ψ′(x−t).

The cancellations of 457 are identities. Its
[coefficient table](../457-nodes/PLAN.md#explicit-error-for-the-whole-ring)
and the bounds 64/k² on the residual and 12/k²
on the initial velocity error still apply on
[0,4]. Indeed c increases from −1 to below .48,
with |c′|≤17/32, |c″|≤3/16 and |c‴|≤3/32.
The same product bounds apply to the coefficient
(1−c²)/2+(5−6A)/32 and to the third harmonic.
The launch field error is at most 1/k³.

Integrating the residual by parts as in 457
now costs, including launch errors,

    [1+4·12+64(1+15/2)]/k³=593/k³.

Both the exact field after removing damping
and W have length below 1.01 by
[490](../490-ripples/PLAN.md#bound-the-smooth-part-of-the-moving-wave)
and the coefficient table. The force derivative
has eigenvalues 17/16−Aρ² and 17/16−3Aρ²
at radius ρ. Its norm is below 2.1 here.
The wave integral inequality therefore multiplies
the cost by at most cosh(4√2.1)<210, by iteration
of the kernel 2.1t. Drop the last harmonic
correction at a cost of 1/k³. Squaring as
in 457 costs a factor at most 2.02 plus the
omitted products (4+4/k)/k³. Hence for raw
brightness I and s=sin z, w=cos z,

    U=B₀ w²−(ks−cw)²+c²s²−A s²w²/4−c S s w,
    |k²(I/A−1)−U| < 252000/k.                                (5)

For the jth swing let z(tⱼ)=jπ, Aⱼ=A(tⱼ).
Through the required peaks the true maximum
Hⱼ over |z−jπ|≤π/2 satisfies

    |k²(Hⱼ/Aⱼ−1)−κ(tⱼ)| < 252005/k.                          (6)

Here are details of transferring [495's estimate](../495-opposite/PLAN.md#the-peak-moves-a-little-from-the-phase-center).
With y=k(z−jπ), |t−tⱼ|≤|y|/[k(k−.25)],
|A/Aⱼ−1|≤.51|y|/k². The scaled brightness
k²(I/Aⱼ−1) at y=0 is above −.001. On the
swing it is at most 2.59−2y²/π²+.52|y|
using (5), |c|≤1, |S|≤.5, B₀≤1.3125,
(ks−cw)²≥(ks)²/2−c²w² and |s|≥2|y|/(πk).
Thus the maximum has |y|<6. In this window
the estimates of 495 on the time substitution,
damping, sine and cosine use only these bounds,
|c′|≤17/32, |B₀′|≤5/32 and |q|≤.25. They
give the quadratic

    B₀(tⱼ)−(y−c(tⱼ))²−y/2.

In addition to (5) the costs are at most
.76/k for damping, 870/k² for replacing
the square and B₀w², 45/k²+3/k for the last
three terms and .51·6·54/k² for the cross
term. The sum fits 5/k. The quadratic has
maximum κ(tⱼ) at y=c(tⱼ)−1/4, proving (6).

## Selection with continuous error

Let m be the integer part of n/2. The centers
for j=m−1,m,m+1 are within 5.71/k of T by
|Δ(T)|≤T/4 and |q|≤.25. All swings through
m+1 finish by T+7.4/k<4. By (5), throughout
these swings the report differs from A cos²z
by less than 2/k. All swings start and end
below .04, and reach above .10 since A>.135.
The initial descent from launch reaches .04
without an extra rise to .10.

As in [495](../495-opposite/PLAN.md#how-the-phase-determines-peak-heights),
A cos²z decreases on each descending half
and A changes by a factor below 1.001 on a
rising half. Hence no .10 to .04 excursion
occurs on the rise and no .04 to .10 on the
descent. The excluded ends of a swing have
true and reported brightness below .101.
Thus the measured maximum hⱼ differs from Hⱼ
by at most .1/n². Through m+1, Aⱼ>.14036 and

    |k²(hⱼ/Aⱼ−1)−κ(tⱼ)| < 252005/k+.016/.14036 < .1141.

Here .56<κ≤1.875. For j≤m−1 the center is
earlier than T−.58/k. For j=m+1 it is later
than T+.58/k. Therefore the first low peak
is m or m+1 and the retained high peak h=hⱼ
is m−1 or m. Set l=hⱼ₊₁.

## Recover phase and slope

For these two peaks put aᵢ=(T−tᵢ)/2,
so |aᵢ|≤2.86/k. With the quadratic v used
in the rule,

    |k²[v(hᵢ)−aᵢ]−κ(T)| < .11415.                           (7)

Indeed hᵢ/F=exp(aᵢ) hᵢ/Aᵢ. With w=hᵢ/F−1,
|w|≤2.87/k and |w−aᵢ|≤7/k². In addition to
.1141 the costs on this scale are at most

    [1.001·2.86³/6 + 2.87·2 + .43·5.71 + 7·5.73/2]/k,

using |κ′|≤.43, as in [495](../495-opposite/PLAN.md#from-heights-to-a-fraction-of-one-return).
Let ρ=aⱼ−aⱼ₊₁. By the phase speed bound
π/[2(k+.25)]≤ρ≤π/[2(k−.25)]. Hence

    |d−ρ|<.2283/k²,    kρ,kd>1.5707.

For some time between the centers π/(2ρ)
equals k+q at that time. Since |q′|≤.25,

    |r−k−D| ≤ .2283π/(2·1.5707²)+.25·5.71/k < .1454.

For τ=aⱼ/ρ we have |τ|<1.83. Thus
|f−τ|≤(3+1.83·.2283)/(1.5707 k)<2.2/k.
Interpolating z linearly from the centers
to T costs at most

    (1+2·1.83)·5.71²/(8k²) < 20/k²

by Taylor expansion at T, using |z″|≤.25.
So |πf−π(n/2−j)−Δ(T)|≤2.2π/k+20/k².
This proves both parts of (4).

## Construct possible reports

Take each base n=10¹⁰+2,10¹²,10¹⁶,10¹⁸
and then its immediate successor. For each
count use these profiles at angular position
zero. At the marker write Z=Δ(T).

| Case | Added phase | Z | D |
| ---: | --- | ---: | ---: |
| 0 | none | 0 | 0 |
| 1,2 | ±.26 sin(2θ) | 0 | ∓.208 |
| 3,4 | ± the example of 506 | ±Z₀ | 0 |

Use plus before minus. The second harmonic
is allowed by [471](../471-early/PLAN.md#two-sites-at-opposite-ends).
Use the [506 profile](../506-separation/separation.py)
exactly. Its h=4ψ′ has odd cosine coefficients

    (1216551769, −277703047, 68527752, −3033167, −6830557,
     2037167, 316385, 135028, −56896, −266555, 37618, 84503) / 10⁹

at frequencies 1 through 23 in steps of two.
Thus Z₀=R/4 times the sum of the coefficients
with alternating signs divided by their
frequencies, .826<Z₀<.827. The [certificate](../506-separation/README.md#how-to-check-the-example)
also covers every smaller scaling.

For each case take b=−1,0,1. Use high return
j=floor(n/2), except at case 4 with n even
use one earlier. For i=j,j+1 put X=π(n/2−i)+Z.
Give the reader the heights

    F[1+X/(2k)+(κ(T)+X²/8−XD/2±.113 b)/k²],                 (8)

with + for the high report and − for the low.
These heights straddle F by the signs of X.
When X=0 the correction is positive.

To see feasibility put y=T−tᵢ. Here |X|≤π
and |y|<3.15/k. By |q′|≤.25,

    |(k+D)y−X| ≤ y²/8,
    |y−X/k+XD/k²| < 2/k³.

Substitute in exp(y/2) and then (6). This
gives the height in (8) at zero bias within
.0001 F/k². On the k³ scale the exponential
costs less than 6 from the linear remainder,
change in the square and cubic tail. The
change of κ including the exponential costs
less than 6. Add 1.001·252005 for (6).
The result is below .0001 k. Since
.141×(.113+.0001)<.016, the reports fit
the error allowance. Use constant offsets
through each peak measurement, connected
continuously at low brightness as in 495.

## A larger noise budget can hide a turn

Take each even n above as a base and use
k=n/R throughout a comparison with n+1.
For s=0,1 scale the 506 profile to give

    Zₛ=(−1)ˢ(π/4+π/(20k)),    Dₛ=0              at count n+s.

Both scalings have magnitude below one.
Take j=n/2 for each. For the high and low
reports respectively use X=π/4,−3π/4.
By (6) the true heights divided by F are
within .0001/k² of

    1+X/(2k)+[κ(T)+X²/8+((−1)ˢπ/20−Xs/R)/2]/k².               (9)

Here the center expansion above replaces X
by X+(−1)ˢπ/(20k) and k by k+s/R. Expanding
the resulting denominators in the first
and second correction adds less than 10/k³
by |X|<2.36, s/R≤.4 and |κ|<2, still inside
.0001/k² after including (6).

Use the mean of the two centers (9) times F
as the common report at each peak. The high
is above F and the low below it. For either
report the change costs at most

    F(π/20+.0001)/k² < .14/(n+s)².

Thus even and odd counts can be indistinguishable
at this budget. This disproves universal
recovery at .14/n² from the two heights alone.
We do not claim a sharp noise threshold.

## Checks before scoring

Use standard Python with rational or integer
enclosures. The driver will use (8) and (9)
directly. Independently check admissibility
by locating the two phase centers and applying
(6), as well as checking the inversions, signs
and analytic margins. Use unrounded values
for decisions. Replay all rows by default,
with extra reporting under --details. Retain
failed forecasts and mark inadequate precision
as open. The tables use constructed reports
from the analytic bounds.

In tests.csv write 120 rows in the stated
order with fields

    n,case,b,j,h,l,spacing,first,last,answer,rounding,phase

Give h,l rounded down in units of 10⁻⁴⁴ and
spacing Rr−n rounded down in units of 10⁻⁹.
Give the first and last candidates of (1),
the full answer, Rr rounded to the nearest
integer and the candidate with the smaller
left side of (2) alone. Round ties upward,
and break a phase tie toward the lower count.

* Predict all full answers correct.
* Predict 32 misses each by rounding and by
  phase alone. Rounding should fail only on
  second harmonics. The phase-only answer
  should fail only on cases 3,4 with b≠0.

In controls.csv use four rows with fields

    n,h,l,cost0,cost1,admits0,admits1

Give the even n and common reports rounded
as above. Give the cost upper bounds
(n+s)²F(π/20+.0001)/k² rounded **up** in
units of 10⁻⁹. Predict both costs between
.137 and .139 and both admission flags one.
