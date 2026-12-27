# 484 · Read the pace from fading peaks

[482](../482-height/) uses one early return with
brightness error of order 1/n². What if we wait
through many returns? We predict exact recovery
without any timestamps with errors of order 1/n
at the final return. Different sites can stop on
different swings.

## What to measure

Keep [457's damped ring and launch](../457-nodes/PLAN.md#what-to-look-for).
Let R=5/2, k=n/R, n≥10⁶ an integer with no upper
limit. The initial field exp(i[kx+ψ(x)]) has velocity
−5/4 times itself. Keep the first four derivatives
of exp(iψ) bounded by 1/4 in physical distance x,
with ψ smooth and periodic. Write d=ψ′.

Use three sites a third of a lap apart, each allowed
a fixed position error up to .005 in distance. From
launch observe continuous reports of **raw** brightness
B=|u|². Time may be reparametrized independently by
any continuous strictly increasing clock covering
the observation at that site. Only order is used.

1. Wait for .1. Then wait for .3 and back to .1,
   using the first hit each time. That completes
   one return. Keep the maximum report between .3
   and the following .1.
2. Repeat the .3 to .1 observation until this
   maximum first falls **below .5**. Write j for
   the number of completed returns including this
   one, and H for its maximum.
3. At each site compute Rjπ/(−2 log H). Average
   the three answers and round. Use natural logs
   and exact arithmetic.

Once m returns have completed, assume absolute
error at most .0001/(m+1), including m=0. The tighter
budget starts at the .1 hit completing a return,
including the hit itself. This uses the count of
observed returns, with no prior n. We need continuous
observation and a calibrated brightness scale. The
required number of returns and measurement precision
have no common cap.

## Why the events count swings

For 0≤t≤1.5 put

    Δ(t)=[ψ(x+t)−ψ(x−t)]/2,
    c(t)=−1+17t/32−3(1−exp(−t/2))/4,
    Z(t)=kt+Δ(t)−c(t)/k,   E(t)=exp(−t/2).

By [469](../469-movie/PLAN.md#why-these-ratios),
|B−E cos²Z|≤2/k². Here E>.46, Z(0)=1/k and
.999999k<Z′<1.000001k since |d|≤.25, |c′|≤17/32.
Every report is within .00011 of E cos²Z.
Define tⱼ by Z(tⱼ)=jπ for positive j. The low
points on either side have Z=(j±1/2)π.

The .1 crossing on a descending half swing must
precede the low point. The comparison curve E cos²Z
decreases there and cannot come near .3 again on
that half. On the next rising half, a .3 crossing
must occur by tⱼ. After this crossing cos²Z is at
least .29989 until tⱼ. Since .46·.29989>.1+.00011
there is no intervening .1 crossing. This proves
by induction that each measured interval contains
tⱼ and lies between its two low points. No bound
on the derivative of the measurement error is needed.

Write r=Z−jπ on this interval. The true brightness
there satisfies

    B−E(tⱼ) ≤ .51|r|/k−.46·.4r²+2/k² < 2.5/k².

Indeed |E′|≤1/2 and sin²r≥4r²/π². At tⱼ the
true difference has magnitude at most 2/k². Thus

    |Hⱼ−E(tⱼ)| ≤ 2.5/k²+.0001/j                              (1)

for every measured maximum Hⱼ.

## Recovering the local slope

Since E(1.38)>.501 and E(1.4)<.497, (1) excludes
any stop at tⱼ≤1.38 and ensures a stop by the
first tⱼ≥1.4. That swing including its following
low point ends by 1.401, since 1.5π/(.999999k)<.001.
Thus 1.38<tⱼ<1.401 at stopping and .43k<j<.46k.
By (1), |H−E(tⱼ)|<.00025/k. Put T̂=−2 log H.
Since E(1.401)>.49,

    |T̂−tⱼ|<.0011/k,       |jπ/T̂−jπ/tⱼ|<.001.

But jπ/tⱼ=k+Δ(tⱼ)/tⱼ−c(tⱼ)/(ktⱼ). The last
term has magnitude below .000002. To average
the middle term at sites with **different** tⱼ,
use

    Δ(t)/t = (1/2)∫₋₁¹ d(x+vt) dv.

At a common time 1.39 the three nominal sites shifted
by any fixed v·1.39 are still a uniform grid. Thus
the average of these three integrals has magnitude
below .185 by [471](../471-early/PLAN.md#why-averaging-three-works).
Because |d′|≤1/4, the position error costs .005/4
and the change of time costs at most .011/8 per
site. The total count error is below

    R(.185+.005/4+.011/8+.000002+.001)<.472.

### Precision limit

Use [483's aligned pure launches](../483-drift/PLAN.md#match-the-oscillations)
at n,n+1. Even the whole raw records can differ by
less than .368/n for all time after a change of rate.
So their midpoint fits both with errors of .184/n.
This is below .0001. The preceding event and stopping
windows still hold with that uniform error, so
through stopping m≤.46(n+1)/R. Consequently even
the decreasing budget .05/(m+1) would allow the
same record and same answer. This gives the order
of error that matters here, without a sharp constant.

## Checks before scoring

Use T=2 log 2. For r=18,24,32,40,58 let J=2ʳ and
n be the nearest integer to RJπ/T. For each n take
profiles a=0,…,4 in order. These add to the initial
angle at θ=x/R

    0,   .6 sin θ,   −.6 sin θ,   .1 sin(3θ),   −.1 sin(3θ).

Use nominal sites at θ=0,2π/3,4π/3. Both families
meet the smoothness bounds by [471's derivative
table](../471-early/PLAN.md#two-sites-at-opposite-ends).
For each profile use s=−1,0,1 in order.
For the controls below use the pure launch, s=0,
and counts n−1,n−2. Always take k for the current
count. At j=J and J+1 supply the synthetic maximum

    Hⱼ=exp(−Pⱼ/2),    Pⱼ=[jπ−Δ(T)+.0002s]/k.

Use exact reports on the earlier swings. We can
skip evaluating those returns by the proof. Indeed
−1.387<kT−Jπ<.278 in all cases and |Δ(T)|<.347.
Hence Z(T)−(J−1)π>1.4 so all earlier tⱼ are more
than 1.39/k before T. Their maxima exceed .5 by
(1), using .43k<j if tⱼ>1.38.

At the two candidate swings |Pⱼ−T|<4.9/k.
Thus |Z(Pⱼ)−jπ|≤.0002+(1+4.9/4)/k and
|Pⱼ−tⱼ|<.00021/k. Both swings lie within
[1.38,1.401] and j<.46k. The reported height
differs from the true maximum between low points
by at most .000105/k+2.5/k²<.0001/(j+1).
This covers the tighter budget at the .1 crossing.
Use a constant additive error of that signed
difference on |Z−jπ|≤π/4, tapering it linearly
to zero by π/2 on either side. Outside this central
part even the report is below .26. The true peak
and the adjusted one therefore lie within the
central part. Since the rising .3 hit precedes
tⱼ and the following .1 hit follows it, any
excluded portions have brightness below .31 by
the half-swing comparison. This realizes the
synthetic maxima by continuous reports.

In `tests.csv` give 75 rows in this order

    r,n,a,s,j0,j1,shift,first,call,alone

Give the stopping indices at the first two sites
(the third matches the second), the three-site
estimate minus n, and the first estimate minus n.
Round shift and first down in units of 10⁻⁹.
Give both nearest integer calls from the unrounded
estimates. Predict

* each index is J or J+1, j0 always J+1 for
  a=1 and J for a=2,
* call always n, |shift|<.181, alone=n+1 at
  a=1 and n−1 at a=2, n otherwise.

In `controls.csv` give five rows in r order

    r,n,j0,j1,call0,call1,gap,bits

Use the pure counts n−1,n−2 respectively. Give
the stopping indices and rounded calls. Predict
**both stop at J** and both calls are correct.
For gap take n times the difference in H at J,
larger count first, rounded down in the same units.
Predict (.346,.347), even for the true maxima
without detector errors. Allow 6nR²/(n−2)² on
either side since for pure launches
|tⱼ−jπ/k|≤1/k². Give the least integer bits
with 2^(−bits)≤.0001/(J+1). Predict r+14.

Use independent standard Python calculations.
The driver uses Machin's formula, the odd series
for log 2 with argument 1/3, direct sine series
and the synthetic Pⱼ for the logarithmic inverse.
It computes the gap by two exponentials. The checker
uses arctangents of 1/2 and 1/3, bisection against
the exponential for log 2, a triple-angle identity,
height comparisons with .5 and the equivalent
estimate in terms of the residual angle. Use a
factored difference for the gap. Check scalar
guards and all decisions by rational enclosures.
Keep misses and leave disagreement or inadequate
precision open. Verify all rows by default with
extra reporting under `--details`.
