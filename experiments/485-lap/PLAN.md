# 485 · Count the returns from a single point

[482](../482-height/) uses the
height of the first return. Here
we wait longer. After the two
parts of the wave travel half a
lap each, they sample **the same
starting point** on the far side.
Any allowed ripple then cancels
in their phase difference. This
happens at the nth return for a
launch with n turns.

Can a single camera recognize
that return without a clock?

## The rule

Use [457's damped nonlinear ring](../457-nodes/PLAN.md),
radius R=5/2, physical distance x,
k=n/R, integer **n≥10⁸** with no
upper limit. The initial field
exp(i[kx+ψ(x)]) has velocity −5/4
times itself. For real smooth periodic
ψ, each of the first four derivatives
of exp(iψ) in x has magnitude ≤1/4.

At **any one fixed point** monitor
raw brightness I=|u|² continuously
from launch. Allow absolute error
up to .03/n at every moment, with
a continuous report. There may
be an arbitrary continuous strictly
increasing change of time covering
the required events. Set

    T=πR,     F=exp(−T/2),     a=T/4.

These are constants of the known
system. Only the order of events
and their brightnesses are used.

1. Wait for the first .004 reading.
2. Count each subsequent return j
   starting at one. Wait for .01,
   then .004 again. Keep the maximum
   report hⱼ between these two events.
   Always take the first occurrence
   of each requested level.
3. When hⱼ < F exp(−a/j), stop and
   give **j−1**. Otherwise continue
   at step 2. Use exact processing.

Predict the first lower return is
j=n+1. This uses n+1 peaks and
calibrated brightness, including
the damping law. We do not require
the starting count to set the
threshold. The stated noise budget
does depend on that count.

We predict a sharp boundary for
this rule. Replacing .03 by any
fixed nonnegative number below aF
still works for all sufficiently
large counts. At aF itself a
constant detector bias can defeat
the rule. Simply comparing to F
works noiselessly for all sufficiently
large counts but can fail under
any fixed positive multiple of 1/n
in brightness error.

## Extend the wave bound to time eight

Throughout 0≤t≤8 let

    A=exp(−t/2),    J=I/A,       B=1+5(1−A)/16,
    c=−1+17t/32−3(1−A)/4,
    z=kt+Δ,         Δ=[ψ(x+t)−ψ(x−t)]/2,
    S=ψ′(x+t)+ψ′(x−t),      s=sin z,   w=cos z.

We use the same expansion as
[457](../457-nodes/PLAN.md#approximate-the-moving-field)
with a larger remainder,

    D₂=B w²−(ks−cw)²+c²s²−A s²w²/4−c S s w,
    |k²(J−1)−D₂| ≤ 2·10¹⁰/k ≤ 500.                         (1)

Here is the extension. All identities
and initial cancellations in 457
are unchanged. In the coefficient
table of that derivation take the
following derivative bounds, summed
over modes.

| order of 1/k | value | derivative 1 | 2 | 3 |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | .25 | .25 | .25 |
| 1 | 3 | 2 | 2 | 2 |
| 2 | 5 | 4 | 5 | 6 |
| 3 | 1 | 1 | 2 | 3 |

Use |c|≤2.6 by monotonicity and
exp(−4)<.02. For the products
use bounds (3,17/32,3/16,3/32)
for c and (4,2,1,1) for
P=(1−c²)/2+(5−6A)/32.
The third harmonic Hσ of 457
keeps its bounds (1,2,3,5,11)/32
through order four across the two
signs. Apply the product rule to
the entries as in 457.

After removing the carrier exp(ikx),
use the sum of uniform bounds on
value and first x derivative. In
this norm the leading field costs
≤1.25, the change ≤5.1/k and the
part from orders two and three
≤9.1/k². Multiply the residual
bound by k². The force after
orders zero and one costs at most

    (17/16+3·1.25²)9.1+3·1.25·5.1²+5.1³/k.

The remaining wave terms cost
2(5+6)+2(2+3)/k+8(1+2). Together
these give <200. The launch
velocity error times k² in this
norm costs ≤4+5+3(1+1)+(1+2)/k
<16. Initial field error in
absolute value is at most 1/k³.

Integration by parts in x as in
457 bounds the propagated launch
and residual contribution by

    [1+8·16+200∫₀⁸ max(1,r) dr]/k³=6629/k³.

The approximate field has magnitude
below 17/16. Within 1/16 of that
field the force has Lipschitz
constant ≤3 by the same radial
derivative estimate. The characteristic
comparison multiplies the last bound
by at most cosh(8√3)<10⁶, giving
<7·10⁹/k³ and excluding a first
exit. Drop order three in the
field at cost ≤1/k³. Squaring
costs a factor ≤9/4, with omitted
products ≤(30+25/k)/k³. This
proves (1).

## Counting all the returns

The bound |ψ′|≤.25 implies |S|≤.5
and k−.25≤z′≤k+.25. The phase z
therefore advances strictly from
zero. At time T the two incoming
points x±T coincide on the ring,
so z(T)=nπ exactly. Let tⱼ solve
z(tⱼ)=jπ. The minimum of the
comparison cosine square after
return n+1 is reached before
T+1.5π/(k−.25)<8. The tⱼ and T
are for the proof only.

Expanding the square in (1) gives
|J−cos²z|<4/k. Even allowing
.04/n detector error, the report
differs from A cos²z by <10⁻⁶.
At each cosine-square minimum
the report is below .004. At
each center tⱼ it exceeds .01
since A≥exp(−4)>.018.

On a rising half of cos² there
can be no .004 reading after a
.01 reading. Indeed A varies by
a factor below 1.000001 on that
half. On a falling half A cos²
decreases, so there can be no
.01 after a .004. Thus the two
levels count exactly one event
per return even with arbitrarily
many small bumps. The maximum hⱼ
equals the maximum report on the
whole interval |z−jπ|≤π/2. Any
excluded part of that interval
has report ≤.01 or ≤.004+2·10⁻⁶.
Write Hⱼ for this maximum with
zero detector error.

## Why the threshold is slightly lower

Put Aⱼ=exp(−tⱼ/2), v=z−jπ.
We claim

    |Hⱼ/Aⱼ−1|≤532/k².                                      (2)

At v=0, J≥1−509/k² by (1).
Throughout the interval use
(ks−cw)²≥k²s²/2−c² and
|s|≥2|v|/π to get

    J≤1+530/k²−.2v².

Since |t−tⱼ|≤|v|/(k−.25), the
ratio A/Aⱼ is ≤1+|v|/k by the
exponential series. Hence

    I/Aⱼ≤1+530/k²−.2v²+1.01|v|/k.                          (3)

Completing the square proves (2).

For j≤n we have Aⱼ≥F and the
threshold is at most F exp(−a/n).
For j=n+1, tⱼ≥T+π/(k+.25).
The following are therefore
lower bounds on the two correct
margins multiplied by n before
detector error.

    L=n F [1−532/k²−exp(−a/n)],
    U=n F [exp(−a/(n+1))−(1+532/k²)exp(−π/[2(k+.25)])].

Both exceed .0386. Indeed let
b=π/[2(k+.25)]=2a/(n+.25R).
Using 1−r≤exp(−r)≤1−r+r²/2
at each positive argument yields

    L/F≥a−(532R²+a²/2)/n,
    U/F≥a−(532R²+2a²+aR/2)/n.

Use 1.963<a<1.964 and .01970<F<.01971.
Thus .03/n absolute error leaves
both signs intact. Both bounds
tend to aF, giving the result for
any smaller fixed coefficient
at sufficiently large counts.

## What happens right at the boundary

We need a little more information
about the nth peak to distinguish
zero noise from very small noise.
With c₀=c(T), B₀=B(T), put

    κ=B₀−c₀/2+1/16,       .149<κ<.152.

We claim

    |k²(Hₙ/F−1)−κ|≤2.01·10¹⁰/k.                            (4)

Write y=k(z−nπ). Comparing (3)
to the lower bound at v=0 excludes
|y|≥100 from any maximum because
530−.2y²+1.01|y|<−509 there.
For |y|≤100, τ=t−T satisfies

    |τ|≤101/k²,     |k²τ−y|≤26/k.

This follows from the bound on
z′ and Δ(T)=0. We may remove
the common sign (−1)ⁿ from s,w
in D₂. Using |v|≤100/k and the
sine and cosine Taylor bounds,

    |ks−cw−(y−c₀)|≤182000/k²

with this sign removed. Indeed
the three costs in units of 1/k²
are 100³/6, 3·100²/2 and 54.
Both expressions inside the
difference have magnitude ≤103.
Thus replacing that square in D₂
costs ≤1/k. Replacing B w² by B₀
costs ≤14000/k², and the last
three terms of D₂ cost at most
9.25·100²/k²+150/k. In particular
|k²(J−1)|≤11500 using (1).

Damping contributes

    |A/F−1|≤51/k²,   |k²(A/F−1)+y/2|≤14/k,

by Taylor expansion at τ=0.
The cross term costs ≤51·11500/k².
Thus throughout this range the
scaled height k²(I/F−1) differs
by at most 2.01·10¹⁰/k from

    B₀−(y−c₀)²−y/2.

The maximum of the latter lies at
y=c₀−1/4, in range. This gives (4).

For n≥10¹² the error in (4) is
at most .05025. Then Hₙ>F.
Earlier heights exceed F by (2)
and tⱼ≤T−π/(k+.25) for j<n.
The next one is below F. So
bare F works without noise for
these counts, but a negative
bias of any fixed positive multiple
of 1/n can eventually overturn
that tiny nth margin. It suffices
to use a multiple below .04.

For the proposed corrected threshold,
at the exact coefficient aF use
constant bias −aF/n. On multiplying
the nth reported gap by n²/F,
its upper bound is

    R²(.152+.05025)−a²/2+a³/(6n) < 0

by the cubic exponential bound.
The rule therefore stops too soon.
This characterizes the limiting
constant for this particular rule,
leaving other readers open.

## Checks before scoring

Use n=10⁸,102334155,10¹²,10¹⁴,10¹⁸
in order. Take camera x=0 and
ψ=d sin(3x/R) with d=−.1,0,.1
as in [471](../471-early/PLAN.md#two-sites-at-opposite-ends).
For each n,d take b=−1,0,1,
then l=−1,0,1 with j=n+l.
Use synthetic reports

    hⱼ=Aⱼ+.029 b/n.

These can all be realized under
.03/n error since 532/k²<.001/n.
Use a constant shift from Hⱼ
on each central part and interpolate
between adjacent shifts near each
cosine minimum where reports are
below .004. Thus the tested maxima
are feasible under continuous error.
Earlier gates all pass by (2).
Here tⱼ=T+τ where

    kτ−d sin(3τ/R)=lπ.

In `tests.csv` give 135 rows

    n,d10,b,l,offset,level,gap,stop

Use d10=10d. Give n²(tⱼ−jπ/k),
n(hⱼ−F) and n(hⱼ−F exp(−a/j))
respectively, all rounded down
in units of 10⁻⁹. Set stop=1
for a strictly lower peak and
zero otherwise using unrounded
intervals. Predict stop exactly
at l=1. Predict offset zero when
dl=0, otherwise with the sign of
dl and magnitude in (2.35,2.36).
Predict level minus .029b zero
for l=0, otherwise of sign −l
and magnitude in (.077,.078).
Predict gap minus .029b, in l
order, in (.115,.117), (.038,.039),
(−.039,−.038).

In `controls.csv` give five rows

    n,bits,low,high,bare,edge,s0,s1

Use the least bits with 2^(−bits)
≤.03/n. Predict 32,32,45,52,65.
Give L,U and the centers

    bare=FκR²,
    edge=F[κR²+n²(1−exp(−a/n)−a/n)]

in the same 10⁻⁹ units. The two
centers compare the actual nth
peak with bare F under zero noise
and with the corrected threshold
under −aF/n bias respectively,
scaled by n². Predict L,U in
(.0386,.0388), bare in (.018,.019),
edge in (−.020,−.019). For s0,s1
allow FR²·2.01·10¹⁰/k on both
sides of each center. Give +1 or
−1 for strict signs, zero for
bounds including zero. Predict
both open through n=102334155,
then +1,−1.

Use two independent standard
Python routes with outward
rational bounds. The driver
uses Machin's π, direct exponential,
sine series and contracting
iteration for τ. The checker
uses π from arctangents of 1/2
and 1/3, reciprocal exponential,
sinc and bisection on the scaled
offset. Check the coefficient
bounds and scalar guards including
(1)–(4), classifications and all
rounding. Retain misses. Leave
insufficient precision or disagreement
open. Check all rows by default
and give extra reporting under
`--details`.
