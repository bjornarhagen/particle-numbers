# 489 · If both scales can bend, what survives?

[483](../483-drift/) kept brightness calibrated.
[486](../486-gain/) allowed an unknown positive gain.
Now allow both the response to brightness and the
clock to be **arbitrary** continuous strictly increasing
bijections. The first maps [0,1] to itself, fixing
zero and one. The second maps [0,∞) to itself, fixing
launch. They each stay fixed throughout the record.

For pure counts m>n≥10⁶, keep the [original damping,
gain before remapping, and inward push](../483-drift/).
Write Iₙ for the raw squared length at any point.
We predict **exact interchangeability**

    Iₘ(τ(t)) = φ(Iₙ(t))   for all t≥0.                        (1)

The two explanations may use different calibrations.
With one shared brightness response on both launches,
the order of the first return heights should always
reveal which count is larger, even on different clocks.
Within a single record, ordering alone loses even
Fibonacci and prime membership. As in 483 take n
Fibonacci or an odd prime and m=n+1.

## The landmarks of a pure wave

Put R=5/2, q=1/√[(n/R)²−17/16], h defined using
m, δ=q−h, r=h/q, M=1.001 and u=t/q. From the
[energy and integral in 483](../483-drift/PLAN.md#match-the-oscillations)

    Iₙ(qu)=exp(−qu/2)Yₙ(u)²,    |Yₙ|≤M,
    |Yₙ−cos u|, |Yₙ′+sin u| ≤ 3.01q,
    1 ≤ Yₙ²+Yₙ′² ≤ 1+1.5q².

The derivative uses the same integral with cosine
kernel. For the last lower bound, the initial energy
1+1.5q² loses at most M⁴q²/2 to the decreasing
coefficient, and the fourth-power term is also at
most M⁴q²/2. Replace n,q by m,h for the other wave.

Thus Yₙ has exactly one zero within 4q of each
(j+1/2)π, j≥0, and none elsewhere. The signs at
the two ends differ and the derivative has fixed
sign there. A nonzero brightness turning point
requires Yₙ′−qYₙ/4=0, hence lies within 4q of
some jπ. There is exactly one between each pair
of consecutive zeros. Indeed the physical amplitude
f satisfies

    f″+f′/2+[(n/R)²−1+f²]f=0.

On any interval of constant nonzero sign, at each
stationary point |f| has strictly negative second
derivative. This excludes multiple stationary
points there. Before the first zero it excludes
any, since |f| starts decreasing.

Number the brightness peaks j=1,2,… taking the
launch as j=0. Write Pₙⱼ for the height and
Eₙⱼ=exp(−jπq/2). At u=jπ use the
[peak bound in 483](../483-drift/PLAN.md#can-another-clock-do-much-better).
For the upper bound allow 4q displacement. Thus

    1−39q² ≤ Pₙⱼ/Eₙⱼ ≤ exp(2q²)(1+1.5q²) ≤ 1+4q².            (2)

The first peak lies below one and all later peaks
decrease strictly to zero. Indeed the energy

    f′²+[(n/R)²−1]f²+f⁴/2

decreases strictly between stationary points.
At such points it increases as a function of f².

### Larger counts have brighter returns

In [483's field comparison](../483-drift/PLAN.md#a-comparison-uniform-in-time)
the bound |Yₘ−Yₙ|<3.6δ holds for any m>n.
The derivative in q of the weight q² exp(−qu/2)
has magnitude at most 2q for all u≥0. Using
the same sine kernel gives

    |Yₘ−Yₙ−δ sin u| ≤ u(2qM³δ+3M²q²·3.6δ) < 2.1u qδ         (3)

for u>0. At the phase u of peak j≥1 of n we have
u>3, |sin u|≤4q and Yₘ²>.99 by the cosine estimate.
Hence the raw difference at that phase, divided by
exp(−qu/2), is at least

    (exp(δu/2)−1)Yₘ²−2M(4+2.1u)qδ > 0.

Both waves attain their jth maximum on the common
phase interval |u−jπ|≤π/4. Consequently Pₘⱼ>Pₙⱼ.

## Match the entire record

Interpolate φ linearly between successive points
(Pₙⱼ,Pₘⱼ) and set φ(0)=0. By (2) this is an
increasing homeomorphism. Match successive monotone
branches of the two waves. On each use the inverse
of the larger count's brightness on that branch
applied to φ of the smaller count's brightness.
The time map τ so obtained is continuous, strictly
increasing and onto, since it matches all the
successive peaks and zeros. This proves (1).

Any exact match must pair the ordered landmarks.
So the smallest uniform distance of φ from the
identity is precisely the largest gap Pₘⱼ−Pₙⱼ.
The interpolation attains it. Despite fixing zero
and one, φ has no finite Lipschitz bound at zero
because Pₘⱼ/Pₙⱼ grows like exp(jπδ/2) up to the
fixed factors in (2). This concerns the direction
n to m in (1).

Neither can τ be a constant rate. Taking the limit
of corresponding zero times divided by their index
forces that rate to be r. But (3) gives Yₘ>0 at
the phase of the first zero of Yₙ. This also means
the first zero alone orders the counts with a
shared time scale.

### A sharp distance

Now take m=n+1 and J=⌊2/(πq)⌋.
The uniform aligned-clock bound in 483 on each
common phase interval gives Pₘⱼ−Pₙⱼ<.368/n for
every j and an upper bound tending to 1/e after
multiplication by n. For any j≥J both envelopes
are below .4 since πhJ>r(2−8/n)>1.99. Thus
the error in the unscaled gap from (2) is at
most .4·(39+4)q²<260/n². At J the gap times n is
at least

    n[Eₘ(J)−Eₙ(J)]−260/n
        ≥ n(1−r)(1−4/n)/e−260/n > .367,                       (4)

since 2−8/n<πqJ≤2. This lower bound also tends
to 1/e. So the best possible detector change in
(1) is asymptotic to 1/(en).

With calibrated brightness the same asymptotic
holds for the smallest uniform record gap under
**arbitrary** time maps. Use the aligned clock
for the upper bound. For the lower bound suppose
the gap is below .001. Every peak of m through J
exceeds .3 by (2). In n's record, their matched
times lie in distinct excursions above .2, counting
launch as index zero, since intervening zeros of m
force readings below .001. At the Jth of these
peaks n can thus be no brighter than Pₙ(J). This gives
(4) again. It extends to any larger count by
the strict ordering of peak heights, using the
same J for n and the adjacent gap as a lower bound.

### How far the exact clock must bend

For m=n+1 the constructed match satisfies

    .45/n² < sup |τ(t)−rt| < 440/n².                          (5)

For the lower bound, any match must carry the first
descent through level Pₙⱼ at j=J to level Pₘⱼ.
This happens at t<4/n on the smaller wave. At rt
the larger wave is still within 4.51/n² of the
smaller by [483](../483-drift/PLAN.md#near-launch).
Its physical brightness derivative is bounded by
2.01/h by the energy estimate. So this change of
time costs at least (.367/n−4.51/n²)h/2.01.

For the upper bound note |φ(x)/xʳ−1|≤47q²
for 0<x≤1. At the knots use (2) to get 44q².
Neighboring knot ratios are below exp(2q), so
yʳ⁻¹/xʳ⁻¹ differs from one by at most 2q² for
any x,y between those knots since 1−r<q/2.
The ratio φ(x)/x is a weighted mean of the two
endpoint ratios. This proves the claim.

Write v=τ(t)/h, D=|u−v|, X=Yₙ(u)², Z=Yₘ(v)².
The two phases lie within 4q of the same interval
between consecutive multiples of π/2, so D<2.
By (1) the value Z equals Xʳ exp[h(v−u)/2]
times a factor within 47q² of one. Hence

    |Z−Xʳ| ≤ 50q²+2qD.

Use w(x)=arccos√min(x,1) for x≥0.
For any nonnegative x,y,

    |w(x)−w(y)| ≤ (π/2)√|x−y|,   |w(xʳ)−w(x)| ≤ (1−r)/(2r).

The first follows by taking the difference of
cosine squares, at least the squared sine of the
angle difference after clipping. For the second
differentiate in the exponent b from r to 1 at
0<x<1. The derivative magnitude is
s/[2b√(exp(s)−1)] with s=−b log x. Use
exp(s)−1≥s² by the cubic lower bound.

Write W(u)=arccos|cos u|. Then |w(X)−W(u)|≤9q
since the two points on the quarter circle
differ in first coordinate by ≤3.01q and second
by ≤(3.01+√1.5)q using |Yₙ′| and the energy.
Angle distance costs at most π/2 times chord.
The same holds for v,Z. Projecting both phases
onto the ideal common interval costs at most
4q each. There W preserves distances. Hence

    D ≤ |W(u)−W(v)|+16q
      ≤ 47q+2.3√(qD).

This forces D<70q, giving the upper bound in (5).

## Checks before scoring

Use n=Fⱼ for j=31,…,40 in order, followed by
1000003 and 10¹² as in [483](../483-drift/).
Use m=n+1 and check both label examples.
For each n take peak index i=1,J,2J,n in order.
Save 48 rows in `tests.csv`

    n,i,center,low,high

For i=1 use center=n²πδ/2 and radius 50n²qδ.
Indeed evaluate the raw difference at either
maximizing phase |u−π|<4q. By (3) the squared
field difference costs ≤25qδ. Replacing the
damping gap by πδ/2 costs ≤6qδ by the mean
value theorem. Multiplying that gap by Yₙ²
instead of one costs ≤14qδ since |Yₙ²−1|≤7q.
These two comparisons bound the actual peak
difference on both sides.

Otherwise use center=n(Eₘᵢ−Eₙᵢ), radius 260/n
by (2). Give center and center minus radius
rounded down, and center plus radius rounded
up, all in units of 10⁻¹². Predict both limits
inside the following intervals, respectively

    (3.926,3.928), (.367,.369), (.270,.271), (.077,.078).

In `controls.csv` give one row per n in order

    n,ratio,clock,zero

Give the following values rounded down in units
of 10⁻¹².

* At peak i=n² give ratio=exp(πn²δ/2). Predict the
  actual ratio Pₘᵢ/Pₙᵢ in (50,51) allowing relative
  error 44q².
* For the clock bound give
  clock=nh[n(Eₘ(J)−Eₙ(J))−264.51/n]/2.01.
  Predict (.45,.46). This is a lower bound on the
  scaled time deviation in (5).
* Give zero=(n²δ)². Predict n⁴ times the raw
  brightness of m at the aligned first zero of n
  in (6.249,6.251). By (3) the ratio to zero is
  between (1−8q²−3.36q)²(1−.8h) and
  (1+3.36q)² since the phase differs from π/2
  by less than 4q.

Use independent standard Python calculations.
Driver uses Machin's formula, integer roots,
Fibonacci recurrence, trial remainders and direct
exponential series. Checker uses arctangents of
1/2 and 1/3, root bisection, Fibonacci doubling,
a small sieve, rationalized frequency differences,
reciprocal exponential and factored differences.
Verify scalar guards, all rounding and decisions
with rational enclosures. Keep misses and leave
disagreement or inadequate precision open. Check
every row by default with additional reporting
under `--details`.
