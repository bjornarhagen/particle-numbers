# 523 · Every split can have an exact collision

**Even perfect height measurements can leave
the count ambiguous, however the camera
chooses the split from the first height.**
This happens with at most √m−1 net counting
errors per part, on every square nominal wait
m≥10⁶. The three true peak heights can be
identical at two different counts.

Keep [519's camera](../519-split/). After the
quarter-lap mark the camera stores the second
low height b₀ and calculates m from it. Choose
any integer 1≤q<m deterministically from that
height and the fixed settings. The nominal
waits to the next two measurements are q
and m−q. Only the three heights reach the
reader. The two launches may have different
allowed smooth ripples. Every stored peak
comes from a genuine swing.

For example all these cases use **m=10⁶** and
the same first height, approximately .14036692251773.

| q | First count | Second count | Largest error on one part |
| ---: | ---: | ---: | ---: |
| 1 | 6235993764 | 6242236000 | 999 |
| 1000 | 6236000000 | 6242236000 | 999 |
| 333333 | 6241993758 | 6242012484 | 1 |
| 500000 | 6242000000 | 6242012484 | 1 |
| 618033 | 6238689600 | 6242496000 | 247 |

At q=333333 the two pairs of counting errors
are (0,−1) and (1,1). At q=500000 they are
(0,0) and (1,1). These strengthen the noisy
examples in [521](../521-alias/) for those
error sets. Together with [522](../522-many/)
this gives the order √m for the best possible
worst-case tolerance. A [deduction after
the tests](#a-deduction-after-the-tests-about-the-best-split)
also determines the limiting coefficient
when the allowed sensor error is included.

## Make the waits proportional

Write t=√m, R=5/2, T=πR/2 and F=exp(−T/2).
Use K=m²/400 for the reference frequency,
separate from either launch frequency. Prescribe

    b₀=F exp(−π/K).

Let z=π/K. Because z−z²/2≤1−exp(−z)≤z,
the unrounded wait 20√[π/(1−b₀/F)] is
between m and m/√(1−200π/m²)<m+1.
The last bound follows from
200π(1+1/m)/m<1. Thus the first height
sets the required wait exactly. This fixes q
before we choose the two waves.

Assume first that t is an integer. Partition
[0,1) into t equal intervals. Two of the
t+1 fractional parts of j q/m for 0≤j≤t
fall in one interval. Subtract them to get
1≤h≤t and an integer u with

    |h q/m−u| < 1/t.

Take d=floor(m/h) and use actual waits

    d(u,h−u)    and    (d+1)(u,h−u).

When 0<u<h, the first part differs from q
by at most |q−mu/h|+u<t/h+h−1≤t.
The second part has the same bound.
Integrality gives the desired t−1.

If u=0 then q<t. Replace the pair by
h=t+1, u=1, d=t−1. The first parts become
t−1,t and the second parts m−t,m. Since
1≤q<t, each error is at most t−1. Reflect
this argument if u=h by first reversing
the order of the two legs.

## Common heights for proportional waits

The rest of the proof only needs m an
integer ≥10⁶, t=√m possibly nonintegral,
1≤u<h≤t+1, and d=floor(m/h). It applies
to any such integers u,h, whether they came
from the split construction or another
choice. Here we prove the existence of
common peak heights for these actual waits.
The size of their errors relative to a
nominal split was checked separately above.

Take W=(d+1)h and put

    J=2 floor[(1−1/t)m²/(320 W)],
    nᵢ=J(d+i)h,       kᵢ=nᵢ/R,       i=0,1,
    L=πR/J,
    y₀=2π/K,     y₁=y₀+Lu/h,     y₂=y₀+L.

The targets are bⱼ=F exp(−yⱼ/2) on both
launches. The counts are different and even.
For a single launch write n=nᵢ and k=kᵢ.
The three indices start at n/2+2 and advance
by the two actual waits. At every one of
the three times T+yⱼ the extra phase needed
to center that return is exactly

    δ=2π(1−k/K).

Indeed kL=π(d+i)h. The proportional waits
make one common phase correction possible.
To control actual peak heights we will need
three small adjustments to this correction.

### Uniform size and spacing estimates

Since m<W≤m+t+1,

    1−2.5/t ≤ 160J/m ≤ 1−1/t.

For the lower bound use
(1−1/t)/(1+1/t+1/t²)≥1−2/t
and a floor cost of at most 320/m.
Also dh≥m−t−1, so

    1−4/t ≤ k/K ≤ 1−1/t,
    k > m²/402,       2π/t ≤ δ < 26/t.

Consequently n≥10⁷ and y₂<1300/m. Put
zⱼ=sin(yⱼ/R), so 0<zⱼ<.001. Since
cos(y/R)>.999 throughout the three times
in offset coordinates,

    z₂−z₀ ≥ .999 π/J > 500/m.

Each single gap exceeds 500/[m(t+1)]
by the same argument and min(u,h−u)≥1.

### Interpolate the adjusted phase

Use the correction κ of [510](../510-quarter/PLAN.md)
with .56<κ≤1.875 and |κ′|≤.43. Set
H=δ−2κ(T)/k. Vary three independent values
vⱼ through the closed interval
[−2000/(km),2000/(km)]. Prescribe phase
shifts H+vⱼ, canceling the leading difference
between peak height and center damping.

At angular position θ relative to the
camera take

    ψ(θ)=sin θ [a−b cos θ+c cos² θ].

This phase is odd, so the camera sees
Δ(T+y)=cos(y/R)P(sin(y/R)), where
P(z)=a+bz+cz². Interpolate P at zⱼ with
data Gⱼ=(H+vⱼ)s(zⱼ), s(z)=(1−z²)^(−1/2).

On this range s≤1.001, |s′|<.002 and
|s″|<1.01. Denote consecutive divided
differences by G₀₁,G₁₂ and their difference
divided by the **full** gap z₂−z₀ by G₀₁₂.
We have |H|<26/t. Thus the common smooth
part Hs contributes at most 26/t times
1.001, .002 and 1.01/2 respectively to
a datum and the two orders of differences.
The second difference bound follows by
subtracting the interpolating quadratic
and applying Rolle's theorem twice.

The independent adjustments contribute at
most E=810000/m³ per datum, since
1.001·2000·402<810000. Their contribution to
either first difference is at most
2E m(t+1)/500. For the second difference
the bound becomes 4E m²(t+1)/500².
Using m=t² and t≥1000 gives

    |G₀|<27/t,    |G₀₁|,|G₁₂|<.06/t,    |G₀₁₂|<27/t.

The Newton form is

    P(z)=G₀+G₀₁(z−z₀)+G₀₁₂(z−z₀)(z−z₁).

Hence |a|<28/t, |b|<.12/t and |c|<27/t.
The sine coefficients of ψ have total
absolute weight at most |a|+|b|/2+|c|/2
<42/t at frequencies 1,2,3. In physical
distance, the first four derivatives are
therefore at most (42/t)·1.2⁴<.088. For
D=.088 the corresponding unit phase
derivatives are bounded by
D+7D²+6D³+D⁴<.25. Every choice in this
box is an allowed smooth launch.

### Turn nearby heights into exact heights

Let τⱼ be the actual center of the selected
return, solving kτⱼ+Δ(τⱼ)=index·π.
At the target time the phase residual is

    Pⱼ=−2κ(T)/k+vⱼ,    |Pⱼ|<4/k.

With hⱼ=τⱼ−T−yⱼ, the center equation and
|Δ′|≤.25 give |hⱼ|<5/k² and
|−khⱼ−Pⱼ|≤1.25/k².
In particular all the swings end before
T+1300/m+5/k²+2/k<4.

These indices are the required ones throughout
the box. At the marker,
Δ(T)≥δ−4/k−y₀/4≥δ−6/k>0,
so the center of return n/2 is before T.
That peak and all earlier peaks exceed F
by [510's bound](../510-quarter/README.md#a-smaller-error-through-time-four).
Since |Δ|<42/t the next center is later
than T+2/k. The corresponding peak is
below F by exp(−1/k)(1+2/k²)<1. The
next one is the second low retained. The
unchanged .04 and .10 gates capture the
true maxima as in 510.

For true maximum Bⱼ at the selected return
use the log estimate

    |log Bⱼ+τⱼ/2−κ(τⱼ)/k²| ≤ 7487/k³.

This follows from 510 with at most 4/k⁴
for taking the logarithm. Define
Zⱼ=2k log(Bⱼ/bⱼ). Then

    |Zⱼ−vⱼ| ≤ 14976/k²+2|κ(τⱼ)−κ(T)|/k
             ≤ 14976/k²+1119/(km) < 2000/(km).

Here |τⱼ−T|≤1300/m+5/k². The sign of
Zⱼ agrees with vⱼ on the two corresponding
faces. More directly, v↦v−Z(v) maps the
whole closed box into itself. It is continuous
by [509's argument](../509-singletons/PLAN.md#why-a-fixed-point-exists).
The phase polynomial depends continuously
on the three parameters, the bounded wave
solution depends continuously on the launch,
and each maximum is over a continuously
varying compact swing. A fixed point gives
Z=0. Apply this independently to both
launches. The first target fixes m and q at
the solutions. No intermediate trial has to
select the same q.

## Verification

All predictions passed. The [32 target
triples](tests.csv) use the deterministic
choice in [the plan](PLAN.md). Heights
round down in units of 10⁻⁴⁰. The proof
uses the unrounded targets. It establishes
existence without numerically solving for
the fixed points. The [controls](controls.csv)
check every integer split for t from 2
through 45. In all 44 cases the largest
counting error was t−1. These small cases
test only the integer construction.

[The driver](ceiling.py) uses division with
remainder to choose h. [The checker](check.py)
tracks signed residues and derives the target
offsets separately from each count. Both
verify the scalar bounds with fractions.
They use independent π formulas and exponential
series on grids of step 10⁻¹¹⁰ and 2⁻³⁸⁰.
At arguments below two the exponential tail
costs at most 2¹³²/131!, below one grid unit.
Even with 130 floor errors amplified by exp(2)
and the π and rounding errors, the absolute
errors are below the 10⁻⁶⁵ guards.

Run with standard Python in this folder.

    python3 -B ceiling.py
    python3 -B check.py --details

## A deduction after the tests about the best split

**The sharp limiting coefficient for a single
split is 1/2 with the allowed sensor error.**
Keep 519's square-root rule for m. The first
height b₀ can determine any integer split
1≤q<m. Keep the same three heights and allow
a continuous brightness error up to n^(−3/2).
The two waits must be positive. Bound each
net counting error by c√m.

* For each fixed 0≤c<1/2, [the earlier
  reading in 522](../522-many/README.md#a-deduction-after-the-tests-for-an-earlier-reading)
  at q=floor(√m/2) recovers the count and
  both net errors for all sufficiently large n.
* At c=1/2, [the adjusted split in 525](../525-golden/README.md#a-deduction-after-the-tests-at-the-optimal-split)
  gives recovery for all sufficiently large n.
  It chooses q from m alone.
* For each fixed c>1/2, **every deterministic
  split rule** admits identical triples at
  arbitrarily large distinct counts.

The upper bound on recovery uses sensor
error for very short waits. The earlier exact
result still applies when the sensor has no
error.

### Fix the same first height for all splits

Take m=t² with t a large multiple of 320.
Use K=m²/400 and prescribe exactly the
same b₀=F exp(−π/K) throughout. As before,
this selects m. Whatever q is chosen from
b₀, we seek two launches producing the
same triple. We give a proof along
subsequences. If there were infinitely
many such t with a split resisting the
construction at a fixed c>1/2, select one
such q per t. Pass to a subsequence where
q/m tends to some α in [0,1]. In every case
below we obtain a contradiction.

### Proportional waits with a different multiplier

First suppose we can find positive integers
u,v,d, with d/t→1, for which the actual waits

    d(u,v)    and    (d+1)(u,v)

differ from (q,m−q) by at most (.5+o(1))t
in each component. Their totals Wᵢ=(d+i)h,
h=u+v, then satisfy

    |Wᵢ−m| ≤ (1+o(1))t,     h/t→1.

We do not require d=floor(m/h). In the
[common-heights proof](#common-heights-for-proportional-waits)
replace J and the counts by

    J=2 floor[(1−3/t)m/320],    nᵢ=J Wᵢ.

Both counts are even and tend to infinity.
Use the same L=πR/J, y₀=2π/K, y₁=y₀+Lu/h,
y₂=y₀+L. The identity kᵢL=πWᵢ is unchanged.
Since 160J/m=1−3/t+O(1/t²),

    (2−o(1))/t ≤ 1−kᵢ/K ≤ (4+o(1))/t.

Thus eventually kᵢ>m²/402 and
2π/t<δ=2π(1−kᵢ/K)<26/t. Also y₂<1300/m.
The full gap in the sine coordinates z is
(160π+o(1))/m. Each single gap is at least
(160π−o(1))/(mt), by h/t→1 and u,v≥1.
These exceed 500/m and 500/(mt) respectively
for large t. Thus all the bounds used above
for [interpolation](#interpolate-the-adjusted-phase),
selection and the fixed point still hold.
The common heights are exact and begin with
the prescribed b₀.

### A short first or last wait

If q<t/2 or m−q<t/2, on a subsequence,
use [521's pure launches](../521-alias/README.md#how-to-construct-the-same-three-reports)
with a change of first report. For i=0,1
use nᵢ=m(m+i)/160 and kᵢ=K(1+i/m).
Both counts are even since 320 divides t.
If the first part is short, use actual
waits (1,m+i−1). If the last is short,
use (m+i−1,1). Each error is at most t/2.

Use the center damping values of the first
launch as all three reports. In particular
the first report is exactly F exp(−π/K),
also on the second launch. At offsets
0, the first wait and m+i from return
nᵢ/2+2 the center times are T plus π/kᵢ
times two more than the offset. Comparing
launches, their differences in time are
π/[K(m+1)] times 2, 3, 2 if the first wait
is short and 2, 1, 2 if the last is short.
This gives a raw error bound at either count

    nᵢ^(3/2) F [3π/(2Km)+2/kᵢ²]
        → F R^(3/2)·3π/40 < 1.

Here the first term bounds the change in
damping and the second the peak correction.
The unchanged earlier peaks put the second
low at the chosen index, and the required
swings end by time four for large t.
Constant offsets at each measurement joined
at low brightness realize the reports as in
521. Keeping the same b₀ in this branch is
essential, since any perturbation could
change q.

We may now suppose q,m−q≥t/2. If α=0, take
j the nearest integer to the positive root of

    j²+j/2=q+t/2.

Then j=o(t). Put d=t+j, v=t−j. For the
two second waits the errors are

    dv−(m−q)=q−j²=−v/2+O(j+1),
    (d+1)v−(m−q)=v/2+O(j+1).

Take u the nearest positive integer to
q/(d+.5). Then u=o(t). If ordinary rounding
gives a positive value, the worst first
error is at most (d+.5+u)/2. If it gives
zero, using u=1 costs at most d+1−t/2.
All errors are within (.5+o(1))t as required.
For α=1 exchange the two wait components
in this construction. The first height
still fixes the original split.

### Splits staying away from both ends

Let 0<α<1. Write aₜ=q/m. For an integer
j≥0 with j=o(t), put

    d=t+j,    y(j)=m/(d+.5).

We seek integers u and v satisfying

    |aₜ y(j)−u| ≤ (1−α)/2 + o(1),
    |(1−aₜ)y(j)−v| ≤ α/2 + o(1).                           (1)

Indeed u/t tends to α and v/t to 1−α, so
both are positive. Multiplying the first
inequality by d+.5 and adding u/2 bounds
both first errors by (.5+o(1))t. Likewise
for the second. Thus proportional waits
suffice once we have (1).

**Irrational α.** For each fixed tolerance
ε>0, we can approximate any point modulo one
within ε by some jα with 0≤j≤B(ε), for a
finite B independent of the point. To see
this, use the earlier partition argument on
multiples of α to find a positive multiple
whose distance to an integer is in (0,ε).
Take enough multiples of this step to cover
the circle once, in either direction.

Uniformly over this finite set,

    y(j)=t−j−.5+o(1),
    aₜ y(j)=aₜ(t−.5)−jα+o(1).

Choose j so the second expression differs
from an integer u plus (1−α)/2 by at most
ε+o(1). Set v=t−j−1−u. The second residual
in (1) then differs from α/2 by at most
ε+o(1) too. Take a further subsequence with
ε decreasing to zero, choosing t so large
at each step that B(ε)/t and both remainder
bounds are below ε. This gives (1).

**Rational α.** Write α=a/b in lowest terms,
η=aₜ−α and take

    J₀=ceil[t(t^(−1/4)+√|η|)].

Then J₀/t→0, J₀²/t→∞ and |η|t/J₀→0.
Use j=J₀+bℓ for 0≤ℓ≤ceil(t/J₀). The
function y(j)+j has derivative

    1−t²/(t+j+.5)² = (2+o(1))J₀/t

uniformly over this range, since j/J₀→1.
Hence the values increase by steps tending
to zero and cover a total length tending
to 2b. Modulo b, adding j always adds the
same residue. Thus y(j) comes within o(1)
of any desired residue modulo b. Meanwhile

    η y(j)=β+o(1),     β=η y(J₀),

uniformly because |y′|≤1 and |η|t/J₀→0.
The value β itself need not converge.

We can choose integers U,V with

    |β−[(1−α)U−αV]| ≤ 1/(2b).

Indeed gcd(b−a,a)=1, so the bracketed
values fill the multiples of 1/b. Since
b≥2,

    1/(2b) ≤ [(1−α)²+α²]/2.

Choose real r,s with |r|≤(1−α)/2 and
|s|≤α/2 to make

    (1−α)(U+r)−α(V+s)=β.

The last inequality ensures the range of
the two corrections covers the discrepancy.
With Y=U+r+V+s this gives

    αY+β=U+r,    (1−α)Y−β=V+s.

Pick j so y(j)=Y+bz+o(1) for an integer z.
Taking u=U+az, v=V+(b−a)z and using the
estimate for η y(j) gives (1). This completes
all cases. Each gives a shared triple with
errors at most ct eventually, contradicting
the choice of resistant splits.
