# 516 · How many peaks help?

**For a short block, doubling the distance
between the first and last peaks doubles the
limiting error allowance.** Keeping every
intervening height gives no further gain in
this leading coefficient.

Keep m peaks on each side of the quarter-lap
brightness mark as in [the plan](PLAN.md).
They span w=2m−1 returns. Give the reader
the ordered heights, with no timestamps or
earlier peak count. For w=o(n), meaning w/n
tends to zero, the limiting error is

    e* w/n²,     e*=(15π/64) exp(−5π/8) ≈ .10335367808.

For any fixed coefficient below e* the reader
works for every sufficiently large count.
Above e*, different counts can give identical
reports even for the **whole block**. At
equality we make no claim. The same block
size must be used on the two counts compared.

For example, n=102,334,155 and n+2=102,334,157
can share 20,232 consecutive reported peak
heights. One count is Fibonacci. The other
is not. The following [bounds](tests.csv)
use m=floor(√n) chosen for the first count
and kept fixed for both. Multiply each
coefficient by w and divide by the square of
the actual count to get the brightness error.

| n | w | Recovery through | Ambiguity from |
| ---: | ---: | ---: | ---: |
| 102334155 | 20231 | .101619300885 | .105088055276 |
| 12586269025 | 224375 | .103197283295 | .103510072866 |
| 2504730781961 | 3165267 | .103342591589 | .103364764571 |
| 190392490709135 | 27596555 | .103352406482 | .103354949679 |

There is also a [sharp limiting multiplier](#letting-the-second-low-height-choose-the-distance)
for the two heights in 515. There the camera
chooses its own distance between measurements.

## What the reader uses

Longer gaps accumulate a larger difference
between two nearby frequencies. A smooth
ripple can still hide some of this difference.
Two extra turns shift the quarter-lap phase
by π, invisible in the spacing of brightness
peaks. With the two opposite slopes in
[514](../514-tolerance/), the difference in
local frequency can fall from .8 to .3.
Half that mismatch, .15, sets the limit.

Use the same smooth launches, continuous
observation, .04 and .10 gates, exact mark
F and worst-case continuous brightness errors
as in [510](../510-quarter/). Write R=5/2,
k=n/R, T=πR/2, F=exp(−T/2), C=3π/80 and

    x=w/k,      a=4x+7600/(wk).

For n≥10⁸ and x≤.001 we prove the finite
bounds F R²(C−a) and F R²(C+a) on the
coefficient of w/n². Their common limit
for w=o(n) is e*.

The reader uses the first height h, last l,
and last high p, the one just before the
first low. When m=1 we have p=h. Put

    d=log(h/l)/w,    r=π/(2d),    P=2r log(p/F).

Keep integers N≥10⁸ satisfying both

    |r−N/R| < .4,
    dist(P−Nπ/2, πℤ)+1.18 |r−N/R| < π/4+.236.

The distance is to the nearest multiple
of π. As in [514](../514-tolerance/README.md#reader),
the first cut allows at most two consecutive
integers. For two such candidates the angular
distances sum to π/2 and the frequency
distances sum to at least .4. Both cannot
pass the second cut.

### Why these peaks are available

Use [510's refined bound](../510-quarter/README.md#a-smaller-error-through-time-four)
on each swing ending by time four. For a
phase center t with kt+Δ(t)=jπ, let A=exp(−t/2).
The true peak H satisfies

    |H/A−1−κ(t)/k²| ≤ 7486/k³,
    |log(H/A)−κ(t)/k²| ≤ 7487/k³.

Here κ is in [the plan](PLAN.md#recover-the-count),
with |κ|≤1.875 and |κ′|≤.43. The log costs
at most 4/k⁴ more since |H/A−1|≤2/k².
The estimate holds over each swing in the
time interval, independently of how many
swings the camera keeps.

Even allowing the larger coefficient, the
sensor error is below .001/k. The raw
approximation in [510](../510-quarter/PLAN.md#extend-the-height-estimate-through-time-four)
differs from A times squared cosine by at
most 1/k+10/k². This follows by expanding
the square in (5), using |2 sin z cos z|≤1,
|c|≤1 and the refined residual. Thus the
reported brightness stays within 2/k of
that approximation's leading term. With
A>.135, [the same gate proof](../510-quarter/PLAN.md#selection-with-continuous-error)
captures one maximum per swing, within
the sensor error of H.

Write J=floor(n/2). We have |Δ(T)|≤T/4
and |Δ′|,|Δ″|≤.25. The centers through J−1
are before T−.58/k. Center J+1 is after
T+.58/k. Since |H−A|≤2/k², these comparisons
with F persist in the reported heights.
The first low is J or J+1. These swings
finish before time four. The centers of
J−1 through J+1 are within 5.71/k of T.
Each extra return costs at most 3.15/k
in time, so the entire block has centers
within 6x of T, and all its swings end by
T+6x+1.6/k<4. There are ample earlier
peaks even at the largest allowed m.

### Errors in spacing and phase

For the smaller coefficient every report u
in this block obeys

    k²|log u+t/2−κ(t)/k²| ≤ 7487/k+(1+4x)w(C−a).

Indeed min(u,H)≥F(1−3x−3x/k)≥F/(1+4x).
The mean value theorem for log gives the
sensor term. If ρ is half the mean center
spacing between the endpoints, the change
of κ between them is at most .43·3.15x.
Consequently

    |d−ρ| ≤ 2Y/k²,
    Y=(1+4x)(C−a)+(7487/w+1)/k ≤ C−2x.

The mean phase speed π/(2ρ) lies between
k−.25 and k+.25. Hence

    k min(ρ,d) ≥ π/2−(π/8+2C)/k > π/2−1/k.

Write D=Δ′(T). Over the block the slope
differs from D by at most 1.5x. Thus

    |r−k−D| ≤ πY/(π/2−1/k)² + 1.5x
            ≤ (4/π)(C−2x)(1+2/k) + 1.5x < .15.

Here 4C/π=.15 and 1/k≤x. This gives
|r−k|<.4, so n passes the first cut.

For the center of p put y=T−t. The phase
distance nπ/2+Δ(T)−jπ differs from (k+D)y
by at most y²/8. Since |y|≤5.71/k, the
error in P relative to this distance is at
most

    .15 |y| + y²/8 + 2(1+.4/k)[2/k+(1+4x)xC] < .0004.

The [integral inequality in 514](../514-tolerance/README.md#a-short-inequality-for-the-ripple)
gives

    |Δ(T)|+1.18 |D| < π/4+.059−.0004.

Adding the errors .0004 and 1.18·.15 proves
that n passes the second cut too.

For the limiting result even the two endpoints
suffice. Replacing p by h gives |y|≤6x in
the phase estimate, whose right side still
tends to zero. This deduction assumes the
same block selection at the detector. The
finite bound above uses p.

## Why even the whole block can fail

We now verify both constructions in
[the plan](PLAN.md#match-all-the-peaks).
At count N=n+2s put σ=(−1)ˢ and K=N/R.
Use the angle ripple

    ψ(θ)=σ[−(1−4δ)(5/16) sin(2θ)+δ sin θ].

Take δ=0 for odd n. For even n, needed
later, take δ=.075πw/k. In both cases
0≤δ≤.001. At the mark the added phase is
σδ and the added physical slope σ(.25−δ).

### The ripple is allowed

For the physical derivatives p,q,r,d of ψ
of orders one to four, the triangle
inequality gives bounds .25,.2,.16,.128
respectively. These suffice for the first
three derivatives of exp(iψ) by the
[514 calculation](../514-tolerance/README.md#two-indistinguishable-counts).
After dividing by exp(iψ), the fourth has
components

    p⁴−4pr−3q²,      d−6p²q.

Since |r+.64p|≤.192δ, the real component
has magnitude at most

    max(.25⁴+4·.25·.16, 3·.2²+.192δ)<.164.

For the first harmonic alone the bounds on
|p|,|q| are .4δ and .16δ. For the second
alone |p²q|≤.25²·.2·.4 since
|cos²z sin z|≤√(4/27). The other products
cost at most

    (.25+.4δ)²(.2+.16δ)−.25²·.2.

Thus the imaginary part has magnitude below
.16 and the fourth derivative length is
below .25.

### A common list of reports

For odd n the returns start at (n−w)/2+s
and Xᵢ=π(w/2−i). For even n start at n/2+s
and use Xᵢ=−πi. In each case i=0,…,w.
For the two launches give exactly the same
reports

    Mᵢ=F exp[Xᵢ/(2(k+.4))+κ(T)/k²].

For odd n these are m high reports followed
by m lows. For even n only M₀ is high, since
κ(T)>1. In this second construction w can
also be even. Its purpose is to retain a
block **after** crossing the mark.

For y=T−t at the corresponding phase center
we have |y|≤(πw+δ)/(K−.25)<3.15x. Put
u=.4−σ(.15+δ). Taylor expansion gives

    |(k+u)y−Xᵢ−σδ| ≤ y²/8.

Subtract (k+u)Xᵢ/(k+.4) inside this
calculation. The leading discrepancy,
multiplied by k, is σ(kδ+.15Xᵢ).
The key in both constructions is

    |kδ+.15Xᵢ| ≤ .075πw.

It holds at **every** return, with equality
at the two ends. The angle adjustment in
the even case places zero discrepancy in the
middle of the block. The other terms give

    k² |y−Xᵢ/(k+.4)| / w
        ≤ .075π + (.06π+.075π²+3.15²/8)x < .075π+2.2x.

Here .06π covers replacing k/(k+.4) by one,
.075π² covers δ|Xᵢ|, and u>0.

Use the logarithmic peak estimate with K in
place of k. Replacing κ(t)/K² by κ(T)/k²
costs at most .43·3.15x/k²+3/k³, using
|1/K²−1/k²|≤1.6/k³. Thus

    k² |log(H/Mᵢ)| / w
        ≤ C+1.1x+.43·3.15/k+7490/(wk)
        < C+2.5x+7490/(wk).

Both H/F and Mᵢ/F are below
exp(1.575x+2/k²)≤1+2x, and (N/n)²≤1+2x.
The combined factor is at most 1+5x. Hence

    N² |H−Mᵢ| / w ≤ F R²(C+a).

Give each peak the constant offset Mᵢ−H
through its measurement. Connect offsets
continuously when brightness is low. Earlier
peaks can stay unchanged, since the preceding
center is before T by at least 3/k. The same
gates work. In the even example one true peak
may be below F yet report a height above F.
The camera selects using reported heights.

This proves that all heights in the block
can agree under the larger allowance. The
reader may even choose which of them to
inspect as earlier ones arrive. It cannot
access a tally or other readings outside the
common block in this comparison.

## Letting the second low height choose the distance

For [515's measurement](../515-stride/PLAN.md#prediction)
and **each fixed 0≤γ<1**, the limiting
multiplier of its error allowance is

    c*=40000 e*/√10⁷ ≈ 1.30733210916.

For γ=1/2 this means any c<c* works for
all sufficiently large n at error c/n^(3/2).
Any larger c can fail regardless of the
reader. This result leaves equality and
γ=1 open. It applies to the two stored
heights and the exact recomputation of
the gap from the first one.

### Why the multiplier is independent of γ

Write 515's error allowance as

    ε=√10⁷ (n/10⁷)^γ / n².

For fixed c and γ<1, cε=o(1/n). As above,
the first low has index J or J+1. Write t
for the center of the **second** low b₂. The
first low has center no earlier than T−o(1/k)
and its predecessor no later than T+o(1/k),
since the height error relative to A is
o(1/k). Successive centers differ by
(π+o(1))/k. Consequently

    π−o(1) ≤ k(t−T) ≤ 2π+o(1),
    π/2−o(1) ≤ k(1−b₂/F) ≤ π+o(1).

The gap set by b₂ is

    g=floor(40000 [π/(4·10⁶ (1−b₂/F))]^γ).

Thus g≥(40000−o(1))(n/10⁷)^γ and g=O(n^γ).
At γ=0 we use g=40000 exactly. In particular
g/k tends to zero. For c<c* this gives
cε≤F R²(C−a)g/n² eventually, using w=g
in a. Apply the spacing proof to b₂ and
the height g returns later. Both centers
are within 6g/k of T. Set P=2r log(b₂/F).
Here |t−T|≤7/k eventually, so the phase
error still tends to zero. The two cuts
recover the count. This uses revised cuts
with 515's observations.

### Why increasing that multiplier can fail

For 0<γ<1 use even n. Choose b₂=M₂ in the
even construction, compute g and set w=g+2.
There is no circular choice. M₂ is independent
of w. The two launches therefore use exactly
the same integer gap, including any sensitivity
to the floor. Since k(1−M₂/F) tends to π,

    w=(40000+o(1))(n/10⁷)^γ,    w/k→0.

All reports through the last one agree for
a coefficient F R²(C+a) tending to e* on
the w/N² scale. Dividing the allowance by
515's ε at N=n or n+2 gives a ratio tending
to c*. This proves ambiguity for every c>c*.

At γ=0 the extra two returns would affect
the limiting ratio. Instead use odd n and
g=40000. Start at floor(n/2)+s+2 and put

    Xᵢ=−π(1.5+i),    δ=.075π(g+3)/k,    0≤i≤g.

The first high-to-low transition is stable,
since the preceding two centers have phase
distances π/2+O(1/k) and −π/2+O(1/k).
The block starts at the second low. Now g
is fixed, so y=O(1/k). The same center
equation gives

    k²[y−Xᵢ/(k+.4)] = σ(kδ+.15Xᵢ)+O(1/k)
                      = σ·.075π(g−2i)+O(1/k).

The resulting reports Mᵢ cost at most
(e*+o(1))g/N², as required. This argument
only needs the two stored heights to agree.
These examples rely on the allowed error.

### A finite example for γ=1/2

Every even n≥10¹⁰ and n+2 admit common
reports at error **1.33/N^(3/2)**. Indeed
with z=π/(k+.4)−κ(T)/k²,

    π/k−9/k² < z−z²/2 ≤ 1−M₂/F < π/k.

Hence w/√n ≤ 20√[π/(R(π−9/k))]+2/√n
is below 12.65. Thus x≤12.65/40000 and

    F R²(C+a)w/√N ≤ F R²(C+a)w/√n < 1.33.

In the first [control](controls.csv),
n=20,365,011,074 is Fibonacci, n+2 is
not, and g=1,805,104. The adjusted profiles
can agree at coefficient 1.317170. Removing
the tiny first harmonic and restoring the
full second harmonic makes agreement at the
same last return require **more than 2.61**
on all four rows. This control holds the
indices fixed. It does not bound all possible
launches with other peak selections.

## Verification

All forecasts passed. The 12 block comparisons
include fixed m, m near √n and m near n/5000.
The last of these uses a fixed positive
fraction of n, so only the finite bounds
apply there. The last √n interval has width
.000002543197. The four adaptive examples
end at gaps from 1,805,104 to 1,196,287,211.
The last upper multiplier is 1.307346952963.

The programs check the scalar inequalities
and each endpoint against the analytic peak
bounds. They also check the first high and
two lows in the adaptive construction. The
proof covers intervening peaks. This avoids
simulating billions of swings.

[The driver](block.py) uses Machin's formula,
a decimal grid in units of 10⁻¹⁶⁰ and
contracting iteration of the center equation.
The contraction factor is at most .25/K.
Successive offsets agree to 10⁻¹²⁰.
[The checker](check.py) uses the arctangents
of 1/2 and 1/3, a binary grid in units of
2⁻⁵⁰⁰ and bisection of K times the center
offset. Its residual is below 10⁻¹²³ and
the derivative exceeds .99. It boxes the
derivative lengths by ranges of |cos(2θ)|.

Both series methods have tails below one
grid unit and floor errors under 10⁸ units
for each function, by the factorial bounds
in the scripts. Square roots use integer
bracketing. The largest count is below 10¹⁶.
Allowing 10⁴⁰ amplification for inverse
deficits and squared counts still leaves the
errors below both final guards of 10⁻⁶²
and 10⁻⁶⁰. Each route checks its rounding
and comparisons against the guards.

Run in this folder with standard Python.
The driver writes both tables. The checker
replays them without writing. The [plan](PLAN.md#checks-before-calculation)
specifies all units and rounding.

    python3 -B block.py
    python3 -B check.py --details
