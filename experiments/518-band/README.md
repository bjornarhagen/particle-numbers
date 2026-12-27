# 518 · A whole interval of markers has an exact noise limit

**For every marker from 89.568° through
90.432°, including irrational fractions of
a turn, the limiting error coefficient is**

    e*(T) = (15π/64) exp(−T/2).

Use [517's camera and reader](../517-detune/README.md#how-to-read-two-peaks).
The two peak heights have continuous
measurement errors at most e/n². T=Rβ
sets the brightness marker F=exp(−T/2),
with β in radians and R=5/2.
If e<e*(T), the two heights determine every
sufficiently large count. If e>e*(T), some
arbitrarily large counts two apart can give
the same reports. Equality is open.

Within the interval, moving earlier raises
the noise limit in **exact proportion to the
marker brightness**. Writing T₀=5π/4 for
the quarter time, the fractional change at
T=T₀+h is exp(−h/2)−1, or −h/2+O(h²).
There is no discontinuity when the ratio
of the marker angle to a turn becomes irrational.

| Time shift h | Limiting coefficient, rounded |
| ---: | ---: |
| −.01875 | .104327174949 |
| −.01000 | .103871740548 |
| 0 | .103353678080 |
| +.01000 | .102838199461 |
| +.01875 | .102389265098 |

For a known floor m≥10⁷ the finite recovery
guarantee holds through

    e = F R²(C−7700R/m),    C=3π/80.

The stated angles round inward. They satisfy
|h|≤.006π<.01885. The argument below also
covers a slightly larger interval in time.
It gives no optimality claim for the earliest
usable marker.

## Why the reader works

Use k=n/R, S=πR, the cuts in [517's
plan](../517-detune/PLAN.md#two-directions-for-the-recovery-proof)
and λ=1.2772585. Throughout |h|≤.018875,
both T and S−T lie strictly inside [3.895,3.948].
Thus [512's integral bound](../512-window/)
applies to either direction. The selected
centers are within 5.71/k of T and all their
swings end before time four. Indeed the
phase drift is bounded by min(T,S−T)/4≤S/8
at the mark, below .982. Displacing one index
from the nearest to nβ/π gives a phase distance
between π/2−.982 and 3π/2+.982 as in 517.
The same gates, relative peak estimates and
frequency estimate apply.

For a candidate N let d=r−N/R. Reduce
πf−Nβ to p in [−π/2,π/2). Require |d|<.4,
|p|<.983. At the true count [514's
estimates](../514-tolerance/README.md#from-raw-errors-to-the-two-estimates)
give |d−D|<.15 and angular error below
.000002 relative to Δ(T). Here D is the
mean of the incoming ripple slopes at T.
Since |Δ(T)|<.982, the angular estimate
holds without wrapping at the true count.
At two adjacent candidates p values differ
by β or β−π, lower count minus higher.
All other branches have magnitude greater
than 1.966 since |β−π/2|≤.00755.

For t=T,S−T use a=p,−p respectively and
require |a+λd|<.2(t+λ). At adjacent counts
one of these expressions before taking absolute
values differs by .4(t+λ). At most one count
survives. To see why the true count passes,
the margin before phase error on either side
is bounded below by

    .2t+.05λ − [(S−t−2.68+1.5394029+.1366614)/4+.110005]
    ≥ .20484185−T₀/20−.45 |h|.

This uses 512 on the original slope and
the slope reflected about S/2. Reflection
negates the integrated phase and preserves
D at the reflected time. Charging .000002
for phase error proves the guarantee up to
|h|=.0188673536. The term for phase error
vanishes as the count increases.

### A finite extension after checking the tables

There is a small extra margin already in 514.
That study bounds the spacing error by

    (4/π)(C−180/k)(1+2/k)+5.71/(4k).

Since 4C/π=.15 and
4(180−2C)/π−5.71/4>200, this is less than
.15−200/k. The angular error is below
2.2π/k+20/k²<7/k for k≥4×10⁶.
Thus the reader has strictly positive margin
even if the last displayed lower bound before
phase error vanishes, since 200λ>7. The
same finite guarantee reaches

    |h| ≤ (.20484185−T₀/20)/.45 ≈ .0188717981125.

This strengthens the fixed .000002 test in
the tables. The two outer controls at
|h|=.018875 still lie outside the interval.

## How to move the ripple with the marker

To give the same reports at n and n+2, the
two ripples must first compensate a phase
difference. They also need to reach opposite
extreme slopes, .25 and −.25. A shifted
maximum in a polynomial makes both possible.

Let x=|β−π/2|≤.00755 and β₀=π/2−x.
For the earlier marker β=β₀ use the ripple
of [the plan](PLAN.md#matching-two-counts-without-a-rational-marker).
In angular distance θ, z=cos θ, its physical
slope is

    P(z) = q(Rθ) = .25−(z−u)²(a+bz+cz²),
    u=sin x,   w=cos x,   U=sin x/x with U(0)=1,
    a=.5+xA,   b=xB,   c=−10x.

The phase ψ(θ)=R∫₀^θ q(Rv) dv is smooth,
odd and periodic if ψ(π)=0.
The [two equations in the plan](PLAN.md)
also impose ψ(β₀)=−x. For x>0 they follow by
subtracting .25−z²/2 and dividing by x.
At x=0 use the same equations by continuity.
Then P itself becomes −.25 cos(2θ).

For a later marker β=π−β₀ replace q(s) by
q(S−s). This is still even and periodic.
Its integral to T equals the negative of
the original integral to S−T. Thus at either
marker the shift is β−π/2 and the physical
slope .25. At n+2 take the negative ripple.

### Exact coefficients

[The driver](band.py) uses cosine power
moments to bound both coefficients. The
[checker](check.py) uses a closed solution.
Write p=.5+u². After subtracting −.25 cos(2θ),
the remaining cosine coefficients equal x
times the following values at orders 1 to 4.

    H₁ = U+(2A−15)u−B(.75+u²)
    H₂ = (10−A+2uB+10u²)/2
    H₃ = −B/4−5u
    H₄ = 5/4

The constant coefficient vanishes by the
mean condition. Integrating the harmonics
to β₀ gives Σ Hⱼ sin(jβ₀)/j=−.4+.25Uw.
The equations therefore reduce to

    p A−u B = 3.75+5u²−xU²/2,
    −1.5u A+(2+u²)B/3 = .75U−115u/12+5u³/6+.4/w.

The second equation uses division by w
and elimination of the constant mode.
The original determinant is w times this
system's determinant, hence w⁵/3.
Elimination gives

    B = 1.125U/w⁴ + 2.5u + 1.2p/w⁵,
    A = 7.5 + u(B−2.5u−.5U)/p.

Both checks enclose 7.49≤A≤7.53 and
1.70≤B≤1.77 on the full interval.

### All four derivatives

The quadratic factor Q=a+bz+cz² exceeds
.41 and 2Q+(z−u)Q′ is positive for |z|≤1.
Thus the maximum of (z−u)²Q is at an endpoint.
Subtracting .5 from each endpoint value
and dividing by x gives the two expressions
in the plan. Both are negative throughout.
At x=0 use the second harmonic directly.
This proves |q|≤.25, with equality at the
required point.

For the remaining derivatives of exp(iψ)
the driver uses [517's Fourier check](../517-detune/README.md#how-two-extra-turns-hide).
The second harmonic amplitude is ≤.25 since
0<H₂<2. The remaining terms have total
absolute contributions below .016, .021,
.031, .046 for q through q‴ by summing
x|Hⱼ|(j/R)ⁱ at orders i=0 to 3, j=1,3,4.
For |q″+.64q| the corresponding sum with
factors |.64−(j/R)²| stays below .025.

The checker evaluates P, P′, J and J′ with
J=(1−z²)P″−zP′. In physical distance the
first three derivatives of q are −sin θ P′/R,
J/R² and −sin θ J′/R³. The same formulas as
517 check the unit phase derivatives. Use
16 cells of width .0005 for x and 500 cells
of width .004 for z. For each polynomial
bound coefficient errors by their absolute
sum. Bound variation from the cell center
by .002 times the sum of absolute derivative
coefficients.

## Why irrational angles also give overlaps

For every positive integer L put the fractional
parts of jβ/π for j=0,…,L into L equal
subintervals of [0,1). Two lie in the same
one. The difference m of their indices can
be chosen positive, with 1≤m≤L and
|mβ−jπ|<π/L≤π/m for some integer j.
For an irrational ratio β/π these m must
be unbounded because each fixed m has
positive distance from an exact match.
For a rational ratio just take multiples of
its denominator.

Write m=n+1 and η=(n+1)β−jπ. With the
prescribed ripple shifts the two phases at
the mark are jπ+η−π/2 and jπ+η+π/2.
Use [514's common reports](../514-tolerance/README.md#accuracy-of-the-common-pair)
with the new T,F and offsets
X=π/2+η,−π/2+η. For n≥10⁷ the center
offset in time has size below 1.58/k by
|η|≤π/(n+1). The same peak estimates apply.
The signs of X are unchanged and give the
last high and first low, with earlier peaks
above the marker.

The normalized cost inside 514's brackets is
now bounded by .075|X|+7600/k. Since
.075|η|<1/k, the error times the appropriate
count squared is bounded above by

    F(R+2/k)²(C+7601/k) < F R²(C+7700/k).

The inequality uses
(1.6+.64/k)(C+7601/k)<99.
This works along the unbounded sequence of
counts, which suffices to rule out eventual
recovery for every coefficient above e*(T).

## Verification

All 151 angle cells and 13 controls passed
both checks. The checks use exact rational
bounds, including alternating bounds on
sin x/x and cos x. The two arctangent formulas
have tails below 10⁻³⁵, and the exponential
series through degree 60 at arguments below
two has error below 2⁶²/61!. The new ripple
proof covers each entire cell. Estimates
from 510, 512 and 514 are analytic inputs.

In [tests.csv](tests.csv) endpoints give x in
units of .00001. All remaining bounds use
millionths. For independent verification
the driver expands its rounded intervals by
10 units on the determinant, 200 on A and B,
and 1000 on the endpoint expression. The
checker certifies each reported enclosure
directly from the closed formulas.

In [controls.csv](controls.csv) the shift gives
h in millionths. Remaining columns give the
two margins before the finite extension and
the proposed noise limit rounded both ways,
in trillionths. At each outermost shift both
margins are negative, as predicted. This
leaves that marker unresolved by this reader.

Run from this directory with standard Python.

    python3 -B band.py
    python3 -B check.py --details
