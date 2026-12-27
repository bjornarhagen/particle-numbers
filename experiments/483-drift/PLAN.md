# 483 · How much can a wrong clock hide?

Compare entire raw brightness records from launch.
A clock that runs slightly slow could make the
extra oscillations of one more turn disappear.
Can the decreasing height of the peaks reveal
the error?

Use the [pure launch and equation of 452](../452-native/)
with R=5/2, initial length one and velocity −5/4
times the field. Keep all coefficients fixed. The
count a≥10⁶ is an integer. Raw brightness Iₐ is
constant around the ring. Use nominal time t.
Physical time on each run is

    τₐ(t)=βₐ+ρₐt,     0≤βₐ≤.1,     .99≤ρₐ≤1.01.

The offset β and rate ρ are fixed throughout that
run. Two possible explanations of a record may use
different clocks. There is no independent reading of
physical time. Compare by the supremum of the absolute
brightness gap, allowing additive errors that need
not average out.

## Predictions

* For m=n+1 choose zero offsets and rates 1 and
  r=λₙ/λₘ, with λₐ=√[(a/R)²−17/16]. The gap stays
  below .368/n for **all** t≥0. Through 4/n it stays
  below 4.51/n². At one such early time the gap
  exceeds 2.99/n².
* Even optimizing both clocks and choosing **any**
  m>n, the gap somewhere in [0,3] exceeds .367/n.
  The best possible supremum multiplied by n tends
  to 1/e. With offsets alone, even allowing a common
  unknown rate, a gap above .00006 remains.
* These statements concern entire records. The upper
  bounds let the two launches share a midpoint record
  under half the corresponding tolerance, even across
  the entire ring and at adaptive times. The lower
  bound gives separation in the ideal continuous
  record, without prescribing a finite reader.

For the adjacent pair one can use arbitrarily large
Fibonacci n or arbitrarily large prime n. Then n+1
is respectively outside the sequence or even and
composite. For the second case use the elementary
infinitude of primes by the product-plus-one argument.
This is a limit on the measurement.

## Match the oscillations

Write qₐ=1/λₐ. At phase u=λₐτ put
Iₐ(τ)=exp(−τ/2)Yₐ(u)². From
[474](../474-aliases/PLAN.md#a-pure-launch-nearly-repeats)
and the decreasing energy,

    Yₐ″+Yₐ=−wₐ(u)Yₐ³,   wₐ(u)=qₐ² exp(−qₐu/2),
    Yₐ(0)=1,    Yₐ′(0)=−qₐ,
    Yₐ²≤1+1.5qₐ²,       |Yₐ|≤M=1.001,
    |Yₐ−cos u|<3.01qₐ<8/a.

Indeed Yₐ²+Yₐ′²+wₐYₐ⁴/2 can only decrease.
We use

    2.5 < a qₐ < 2.50001,
    .4 < λ′ₐ < .400001.

These follow by differentiating in a and using
λₐ=(a/R)√(1−425/(64a²)). For m=n+1, write
q=qₙ, h=qₘ, δ=q−h and r=h/q. Thus

    2.49999 < n²δ < 2.50003,     .999998 < n(1−r) < 1.00001

by δ=qh(λₘ−λₙ). The rates in the first prediction
put both waves at u=t/q.

### A comparison uniform in time

The integral over u≥0 of the absolute derivative
of q² exp(−qu/2) in q equals

    2 ∫₀^∞ |2−v| exp(−v) dv = 2+4/e² < 2.55.

Thus the integrated difference of weights is at
most 2.55δ in absolute-value norm. Subtract the two
oscillator formulas with sine kernel. The initial
velocity difference contributes δ sin u to Yₘ−Yₙ.
With D the supremum of the field difference in
absolute value we have

    D ≤ δ + 2.55M³δ + 6M²h D < 3.6δ

where the last bound follows by moving the D term
to the left and using ∫wₘ=2h. More precisely D
is at most (1+2.55M³)δ/(1−6M²h). Use the sharper
expression to get

    |Yₘ²−Yₙ²| < 18/n².                                      (1)

These squares would be the observations after
removing damping at the **true** physical times.
That comparison is a theoretical diagnostic.
Normalizing them requires information the clock
does not supply.

For raw readings compare the two damping factors.
The difference exp(−rt/2)−exp(−t/2) is at most
(1−r)(t/2)exp(−rt/2)≤(1−r)/(er).
Using (1) and Yₙ²≤1+1.5q², the gap times n
is therefore at most

    U=n(1−r)(1+1.5q²)/(er)+18/n < .368.                    (2)

In particular U tends to 1/e.

### Near launch

At t≤4/n we have u≤1.6. On [0,u] the derivative of
the weight in q has magnitude at most 2q throughout
[h,q]. Thus

    |Yₘ−Yₙ−δ sin u| ≤ 1.6(2q M³δ + 3M²q²D) < 4qδ.

Multiply by Yₘ+Yₙ, which differs from 2 cos u
by less than 6.02q, to obtain

    |Yₘ²−Yₙ²−δ sin(2u)| < 15qδ,
    |Iₘ(rt)−Iₙ(t)−δ[sin(2u)+(u/2)cos²u]| < 22qδ.          (3)

For the second line first apply the faster-decaying
wave's factor exp(−qu/2) to the difference of squares.
Replacing this factor by one costs less than qδ.
For the remaining term, replacing the difference
of factors by δu/2 costs less than qδ after multiplying
by Yₘ², by the mean value theorem. Replacing Yₘ² by
cos²u there costs at most .8δ·6.03q<5qδ.
The bracket in (3) has magnitude at most 1.8.
At u=π/4 it equals 1+π/16. This proves the early
bounds.

## Can another clock do much better?

First obtain a peak height estimate. At u=jπ in
the sine-kernel formula, the initial velocity term
vanishes. In the integral replace Yₐ³ by cos³.
The error costs at most 3M²·3.01qₐ·2qₐ. For
the remaining term use sin v cos³v=−(cos⁴v)′/4
and the decreasing weight. Its magnitude is at
most qₐ²/4 by integration by parts. Hence

    |Yₐ(jπ)−(−1)ʲ| < 19qₐ²,     Yₐ(jπ)² ≥ 1−39qₐ².

Write νₐ=ρₐλₐ, φₐ=λₐτₐ, Eₐ=exp(−τₐ/2). Everywhere
on [0,3], Eₐ>.2 and the peak spacing π/νₐ<8/n
for a=n or m. When the earlier physical time is
at such a peak, the raw gap is at least the damping
gap minus 260/n². This uses the peak lower bound
and Y²≤1+1.5qₐ² for the other wave.

### Different effective frequencies

If |νₙ−νₘ|≥.05, call the higher frequency f and
the lower g. Inspect the zeros of the faster
cosine on [0,3]. At least once the slower phase
is more than .02 radians from a cosine zero.

Indeed if every slow phase were within .02 of a
zero, the signed errors in [−.02,.02] would have
successive differences equal to πg/f modulo π.
Only one representative can fit in [−.04,.04].
Its magnitude must be π min(g,f−g)/f. Over the
first to last fast zero the accumulated change
is then at least (3−16/n)min(g,f−g)>.04,
a contradiction. At this observation the raw
gap exceeds .2(.019−8/n)²−(8/n)²>.00006 by
the cosine approximation. This covers any offsets
with equal rates since λₘ−λₙ>.4.

### Nearly equal effective frequencies

Assume |νₙ−νₘ|<.05 and let the raw gap be at
most .368/n everywhere on [0,3]. Then

    ρₙ−ρₘ = [ρₘ(λₘ−λₙ)+νₙ−νₘ]/λₙ
            > [.396(m−n)−.05]/(.4n).

At launch |βₙ−βₘ| must be below 1/n. Otherwise
at the first peak of the earlier run the physical
times still differ by at least (1−8·.02)/n=.84/n.
Both times are below .101 so the damping difference
exceeds .475·.84/n. Subtracting 260/n² still
contradicts our assumption. If m−n≥2 the rates
differ by more than 1.855/n. In the final 8/n
units of nominal time, τₙ−τₘ then exceeds 4.56/n.
At the last peak of m the damping gap is at least
.1·4.56/n, again too much.

Thus m=n+1. Now ρₙ−ρₘ<1.15/n, so the physical times
differ by less than 4.5/n. The phases differ by
less than .6, since the initial gap is at most
λₙ/n+.1·.400001 and subsequent drift at most .15.
Also at all times

    |cos²φₙ−cos²φₘ| < 50/n.

Indeed |Yₐ²−cos²φₐ|≤6.03qₐ<16/n, the damping gap
is below 2.25/n and (.368+2.25M²)/.2+32<50.
At each point with φₙ+φₘ=π/2 modulo π this
cosine-square difference has magnitude |sin(φₙ−φₘ)|.
Since sin x≥.94x on [0,.6], the phase gap there is
below 54/n. Such points are spaced less than 4/n
apart. Drift between them costs less than .2/n,
so |φₙ−φₘ|<55/n throughout.

Take the peak of m with physical time τₘ nearest
two from below. This point occurs inside [0,3]
since βₘ≤.1, ρₘ≥.99 and 2−8/n≤τₘ≤2. There

    τₙ−τₘ ≥ [(.4)(2−8/n)−55/n]/(.4n) > 0,
    τₙ ≤ 2+5/n.

So n times the raw gap exceeds

    exp(−1−2.5/n) [2−8/n−55/(.4n)]/2 − 260/n > .367.

This lower bound tends to 1/e. Together with
(2) it proves the sharp limiting statement.

## Checks before scoring

Use n=Fⱼ, j=31,…,40 in order, followed by
n=1000003 and 10¹². Verify the Fibonacci succession
and the small prime example by elementary integer
arithmetic. Put m=n+1. In `tests.csv` give 12 rows

    n,l,rate,inside,early,late,cap

Use the aligned clocks. Set l=⌊2λₙ/π⌋ and T=πlq,
a peak reference nearest two from below. Give
these quantities rounded down in units of 10⁻¹²,
except cap rounded up.

* rate = n(1−r)
* inside = n²δ
* early = n²δ(1+π/16)
* late = n[exp(−rT/2)−exp(−T/2)]
* cap = U in (2).

At u=π/4 predict the two actual scaled differences
for inside and early in (2.499,2.501) and
(2.990,2.992) after allowing the errors in (3).
For late the actual signed raw gap times n, larger
count first, differs from the center by at most
19/n by (1) and the peak estimate. Predict this
gap in (.3678,.3679), cap in (.36787,.368)
and rate in (.999998,1.00001).

### Break the clock match

For each n take offsets βₙ=πq/4, βₘ=πh/4.
These start at exactly the early comparison in
(3). Use rates 1 and 1−b/(2n) for b=0,1,3,4
in that order. At t=πq⌊n/4⌋ both phases would
remain aligned if the exact rate r were used.
Give 48 rows in `controls.csv`

    n,b,time,gap

Give t and the leading raw difference
Eₙ cos²φₙ−Eₘ cos²φₘ rounded down in units
of 10⁻¹². Include 32/n on either side for the
true gap. Predict t in (1.96,1.97), positive
true gap for b≤1 and negative otherwise, and
magnitude in (.187,.188) for b=0,4 and
(.132,.133) for b=1,3.

Use independent standard Python calculations.
Driver uses Machin's formula, integer square
roots, Fibonacci recurrence, trial remainders,
direct phases and Taylor series. Checker uses
arctangents of 1/2 and 1/3, bisection, Fibonacci
doubling, a small sieve, rationalized frequency
differences, a phase-drift sine identity and
reciprocal exponential. Verify scalar estimates
including the converse, all rounding, bounds
and decisions by rational enclosures. Preserve
misses and leave inadequate precision or
disagreement open. Check every row by default
with extra reporting under `--details`.
