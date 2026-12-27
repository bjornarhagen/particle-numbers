# 508 · One camera, two marks, three retained heights

At one camera the two heights of [500](../500-placement/)
can hide one turn. Can a third height from
a later return separate the two candidates?

Use the same equation, launch and ripple
limits. Take n≥10⁷, R=5/2 and k=n/R. Use

    α=(3−√5)/2,    β=πα,    γ=π−β,
    T=Rβ,     U=Rγ,    F=exp(−T/2),    G=exp(−U/2).

The second mark reflects the first time about
πR/2. The observer needs the calibrated raw
brightness levels F and G. There is no clock
or tally in the reader.

## Reading the peaks

At one fixed camera wait for .02 brightness,
then .05 and back to .02. Keep the maximum
from .05 to .02. Repeat from the wait for
.05. Retain the last peak h at or above F
and the first peak l below it. Then keep
only the first peak b strictly below G.
Supply h,l,b to the decoder.

Allow continuous additive errors ≤.1/n²
through selection of l, then ≤.009/n.
The original .1/n² error throughout is a
special case. Use exact arithmetic and any
continuous strictly increasing clock giving
the complete record through selection of b.
Watching roughly .618n returns costs more
time than [500](../500-placement/).

From h,l compute d,f and the candidates of
[500](../500-placement/PLAN.md#two-estimates-from-two-heights).
Set p=π/(2d) and w=b/G−1. At a candidate
N put

    r = πf−Nβ,    t = 2pw−Nγ,

reducing both into [−π/2,π/2) modulo π.
Keep N precisely when

    |r|≤.751,    |t|≤.945.

We predict exactly one candidate survives,
and it equals n. The weaker final accuracy
is sufficient for this claim. We also predict
that raising **only** the late error to .045/n
permits an identical triple on two counts,
one Fibonacci and one outside the sequence.

## Why it can work

At any camera x put
Δ(t)=[ψ(x+t)−ψ(x−t)]/2, z(t)=kt+Δ(t).
Since |ψ′|≤.25,

    |Δ(T)|, |Δ(U)| ≤ T/4 < .75,     |Δ(T)−Δ(U)| < .464.

For Δ(U) compare x+U to x−U around the
shorter arc of length 2T. For the difference
use |Δ′|≤.25 and (U−T)/4<.464.

Let m be nearest to nγ/π. The phase centers
tⱼ satisfy z(tⱼ)=jπ. For j=m−1,m,m+1,
|U−tⱼ|≤5.5/k by the speed bound and
1.5π+.75<5.47. These swings complete
before time 4.86. Through that time
exp(−t/2)>.087. By [490's field estimate](../490-ripples/PLAN.md#bound-the-smooth-part-of-the-moving-wave)
the scaled field differs from a unit arrow
times cos z by at most 92/k. Thus the reported
brightness differs from exp(−t/2) cos²z by
less than .00005. Each swing starts and ends
below .02, and its center exceeds .05. On
the rising side the exponential changes by
a factor below 1.001 and on the descending
side the product decreases. As in 495 the
two gates register each return only once.
The excluded ends stay below .051, so the
measured maximum is within its report error
of the true one. This also validates the
changed gates at the first marker.

By [490's height estimate](../490-ripples/PLAN.md#heights-near-the-marker)
the true peak Hⱼ obeys

    |Hⱼ exp(tⱼ/2)−1| < 220000/k².

For j≤m−1 we have tⱼ<U−.81/k, and at
m+1 we have tⱼ>U+.81/k. The corresponding
peak reports are above G and below G,
respectively. In units of G, use G>.088,
220000/k≤.055, and .009/(RG)<.041.
Thus b belongs to j=m or m+1.

Put y=U−tⱼ. Since |y|≤5.5/k,
|exp(y/2)−1−y/2|≤4/k². Consequently

    |2kw−ky| ≤ 8/k + 440000·1.000001/k + .018/(RG),
    |ky−(nγ−jπ+Δ(U))| ≤ 5.5/(4k).

Here 1.000001 bounds exp(y/2). Thus
|w|<3/k. Replacing k by p costs less than
2·.371·3/k by 500. Adding these errors gives

    |2pw−(nγ−jπ+Δ(U))| < .194.                              (1)

At the true count r differs from Δ(T) by
less than .35/k by 500 and t differs from
Δ(U) by less than .194. Both tests pass.
In particular |r−t|<.659 on this count.

If another candidate survives it differs
by one. Subtract the upper candidate's
residues from the lower's. The first difference
must be β, since π−β>1.502. The second must
be −β, since γ>1.890. Thus at the lower
candidate r≥β−.751 and t≤.945−β. At the
upper candidate r≤.751−β and t≥β−.945.
Both would have |r−t|≥2β−1.696>.70.
This contradicts the true count's bound.

## Checks before calculation

Reuse [500's single-camera ambiguity](../500-placement/PLAN.md#common-reports)
at the same Fibonacci indices i=45,46,50,60,70.
Now let n be the lower count, m the (i−2)th
term, k=n/R, and take N=n+s, s=0,1,
K=N/R. Use the same ripple, so at this
camera

    Δ(U)=Δ(T)=(−1)ˢ(β/2+.07/k).

Indeed both sine terms have odd frequency.
Take the same common h,l with bias sign
a=−1,1 as in that construction. They can
occur on both counts, giving n and n+1
as candidates before the third measurement.

For the late peak use j=n−m+1 and

    Xₛ=Nγ−jπ+(−1)ˢ(β/2+.07/k).

Predict −2.543<X₀<−2.540, −1.801<X₁<−1.799
and Xₛ+π>.59. Thus j is the first peak below
G without late noise. On either wave the
report error can be kept zero between markers
and through j−1, then adjusted near peak j.
Join constant offsets over the low brightness
intervals. For these checks k>4×10⁸, and
the true normalized height at j satisfies

    |Hⱼ/G−1−Xₛ/(2K)| < 220010/K².                            (2)

Use |U−tⱼ|<3/K, |K(U−tⱼ)−Xₛ|≤.75/K,
the exponential estimate above and 490.
These arguments also preserve the gates
when the late error allowance is .045/N.

### Third readings that separate the pair

For each i and a above take s=0,1 and
c=−1,0,1 in order. Use

    b = G[1+(Xₛ+.075c)/(2K)].

Predict all readings admissible at late
accuracy .009/N. For tests.csv give 60 rows

    i,a,s,c,N,first,last,r,t,other,b,cost,answer

Give candidate endpoints, the signed r,t
at N, signed t at the other count and b.
Give cost=N G [|b/G−1−Xₛ/(2K)|+220010/K²].
Use units 10⁻⁹ rounded down for residues
and costs, 10⁻³⁵ rounded down for b.
Use unrounded values in decisions. Expect
both first residues inside .751. Expect
|t| at N in (.523,.677), at the other count
above 1.26, and all answers correct.

### Can larger late errors hide the turn again?

For controls.csv take each i and a once,
giving ten rows. Use a single late reading

    b = G[1+(X₀/k+X₁/(k+1/R))/4].

Give columns

    i,a,n,h,l,b,cost0,cost1

in the units above, also using 10⁻³⁵ for h,l.
Predict both costs in (.040,.042), below
.045. Thus even this third peak can be made
identical on the two counts. This concerns
the three stored heights, not the whole
movies or a reader retaining other data.

Use 500's respective standard Python modules
`placement.py` and `check.py`, or staged
`source500.py` and `replay500.py` copies,
without importing previous result tables.
Use direct arithmetic for the third report
and independently enclose its signed shift
and cost with binary intervals. Check all
analytic margins and table rows on replay,
with `--details` for extra reporting. Keep
any misses and leave inadequate precision
unresolved.
