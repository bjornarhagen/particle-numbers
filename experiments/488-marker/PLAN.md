# 488 · Can two peaks give the Fibonacci label?

[452](../452-native/) supplies the golden angle through
an observation time. We supply it through **a brightness
level**. Can one camera give the same label without
timestamps, counting returns or estimating the count?

## The detector

Use 452's **evenly wound** launch and equation,
R=5/2, n≥100,000 with no upper limit, k=n/R. The
initial field is exp(i[kx+φ]) with constant φ.
Its velocity is −5/4 times itself. Set

    α=(3−√5)/2,      T=πRα,      F=exp(−T/2).

Keep F and the processing exact. At one point watch
the raw squared length continuously from launch,
with continuous report error ≤.1/n². This is a
precision requirement in terms of the actual input.
There is no positive fixed allowance for all counts
in our guarantee. Allow any continuous strictly
increasing change of clock covering these events.

1. Wait for .05. Then wait for .15 and back to .05.
   Use first hits. The peak is the maximum report
   between the .15 and following .05.
2. Repeat the .15 to .05 observation until a peak
   is strictly below F. Call it l and the previous
   peak h. Discard older peaks as we go.
3. Predict **Fibonacci exactly when**

       1/4 < F(h−F)/(h−l)² < 4/5.                             (1)

The spacing of the two heights supplies the scale
for comparing h to F. The rule uses only these two
heights and the marker F. There can be arbitrarily
many earlier returns. We supply the golden constant
in F and the wave supplies the oscillation and decay.

## The height of a return

Write the true brightness as A(t)y(t)² with
A(t)=exp(−t/2). The real oscillator from
[452](../452-native/PLAN.md#a-single-oscillator)
has y(0)=1, y′(0)=−1. For t≤3.001 set

    c(t)=−1+17t/32−3(1−A(t))/4,    P(t)=1+5(1−A(t))/16,
    κ(t)=P(t)−c(t)/2+1/16.

Use [452's bounds](../452-native/PLAN.md#why-this-push-and-radius)
with M=1.001,

    |y|≤M,    |y−cos(kt)|≤4.2/k,
    |y′+k sin(kt)−c(t)cos(kt)|≤12/k.

They imply |B−P|≤9/k for the energy term B of
452. Indeed replace y by the cosine in the integral
of Ay⁴/4. This costs at most
M³[3.001+17M·3.001²/32]/k using 452's time-dependent
bound. The constant part of cos⁴ is 3/8. Integration
by parts for the two oscillating terms costs at
most (4+1/2)/(32k).

Consider a full swing centered at tⱼ=jπ/k, between
kt=jπ±π/2, j≥1. Write Aⱼ=A(tⱼ) and Hⱼ for the
true maximum on this swing. We claim

    |k²(Hⱼ/Aⱼ−1)−κ(tⱼ)| < 20/k.                               (2)

Any maximizing point t is interior with y≠0, since
A>.222 here and y is within 4.2/k of the cosine.
Thus y′=y/4. Write v=k(t−tⱼ). By the derivative
bound and |c|≤1 we get

    k|sin v|≤1+M/4+12/k<1.251,     |v|<2/k.

Remove the common sign (−1)ʲ. In the derivative
formula replace k sin v by kv, c(t)cos v by c(tⱼ)
and the signed y by one. Using |c′|≤17/32, the
additional errors are at most

    8/(6k²),     (2·17/32+2)/k²,     (4.2/k+2/k²)/4

respectively, including the factor 1/4 on y. So
|k²(t−tⱼ)−c(tⱼ)+1/4|<14/k. The peak is shifted
by damping even compared with a return of y.

At this maximum the energy identity of 452 reads

    (y²−1)[k²−1+A(1+y²)/2]=B−1/16.

The bracket differs from k² by at most one. Since
|P′|≤5/32, we have
|k²(y²−1)−P(tⱼ)+1/16|<10/k. The exponential
gives |k²(A/Aⱼ−1)+c(tⱼ)/2−1/8|<8/k since
|t−tⱼ|≤2/k². The cross term costs <4/k² on the
k² scale. This proves (2).

## Which peak is the last one above F?

Let m be nearest to nα. All swings through m+1
finish by T+2π/k<3.001. The detector does not
compute m. Even with absolute error 1/n² the
report differs from A cos²(kt) by less than .00023.
Each cosine minimum gives a reading below .05
and each center exceeds .15. On a descending half
the comparison curve decreases, so after .05 the
report cannot reach .15 again on that half. On
a rising half the decay changes by a factor below
1.001, so after .15 there is no further .05 there.
The excluded parts before .15 and after .05 have
reported and true heights below .151. This proves
that each measured maximum comes from its intended
swing and differs from Hⱼ by at most the noise.

For any such measured maximum hⱼ, even at 1/n²
error, |k²(hⱼ/Aⱼ−1)|<3 by (2) and |κ|<2.
For j≤m−1 we have Aⱼ≥F exp(π/(4k)), hence hⱼ>F.
At m+1 we have Aⱼ≤F exp(−π/(4k)), hence hⱼ<F.
There are exactly two possibilities for the pair.

* If hₘ≥F, take j=m.
* If hₘ<F, take j=m−1. A near return just **below**
  the marker makes the previous swing the high one.

Then h=hⱼ, l=hⱼ₊₁. For all three nearby swings
.9999<Aⱼ/F<1.0001. Thus

    |k(h−l)/F − (Aⱼ/F)k[1−exp(−π/(2k))]| < 6.01/k,
    2.46 < [k(h−l)/F]² < 2.48.                               (3)

## Why Fibonacci?

Return to .1/n² error. For either candidate j put

    X=k²(T−tⱼ)=πk(nα−j),    Y=k²(hⱼ/F−1).

Whenever |X|≤11,

    |Y−κ(T)−X/2|<.074,     1.29<κ(T)<1.31.                  (4)

Indeed Aⱼ/F=exp(X/(2k²)). Its linearization error
times k² is below 16/k². Use |κ′|≤.5, |κ|<2, and
|Aⱼ/F−1|≤6/k². The remaining costs are bounded by

    5.5/k²+12/k²+1.0001·20/k+.1/(R²F).

By [452's arithmetic gap](../452-native/PLAN.md#why-fibonacci),
a Fibonacci input has |X|<.566 at j=m. Thus
.93<Y<1.67, so j=m is indeed the high peak and
(3) gives (1).

Conversely suppose (1) holds. At the **selected**
j, (3) gives .615<Y<1.984. By the height bound
above k²|Aⱼ/F−1|≤1.984+3·1.0001<5.01. Taking
logs gives |X|<11. Then (4) implies |X|<1.55.
Every non-Fibonacci count has |X|>2.2 for every
integer j by the same arithmetic gap. This also
excludes false positives on the previous swing.

## Checks before scoring

Use i=26,…,37 and d=1,2,3 in order. Put n=d Fᵢ
where Fᵢ is a Fibonacci number. Only d=1 gives a
Fibonacci count. For d=3 one has
Fᵢ₊₂<3Fᵢ<Fᵢ₊₃ here. Take m nearest to nα. Test
constant detector biases u/n² for u=−.1,0,.1.

At each of m−1,m,m+1 form the interval for hⱼ
with center Aⱼ(1+κ(tⱼ)/k²)+u/n² and radius
20 Aⱼ/k³. Select the high and low peaks as above.
For the score in (1), use the smaller numerator
and largest denominator from the intervals as
lower bound, and the reverse for the upper bound.
Use unrounded values including strict inequalities
for decisions. Give −1 for an inconclusive call
and leave the corresponding bounds blank if peak
selection is unresolved.

Save 108 rows in `tests.csv` in the order given

    i,d,n,b,offset,low,high,call

Here b=10u, offset=j−m and low,high enclose
the score, rounded outward in units of 10⁻⁹.
Predict call=1 at d=1 only, otherwise 0. Predict
offset=0 except −1 for odd i at d=3. Predict
both score bounds within these intervals.

| d | even i | odd i |
| --- | --- | --- |
| 1 | (.60,.68) | (.37,.46) |
| 2 | (.94,1.03) | (.03,.11) |
| 3 | (1.51,1.60) | (.63k,.65k) |

In particular either edge of (1) alone should
fail on half the doubles.

In `controls.csv` use i=26,27,36,37 and d=1,2,
then u=−1,1 in order. Save 16 rows

    i,d,n,u,offset,low,high,call,bits

Use the same quantities. Predict both counts
rejected for u=(−1)ⁱ, both accepted otherwise.
Predict offset=−1 only at odd i,d=2,u=−1 and
zero elsewhere. For bits give the least integer
r with 2⁻ʳ≤.1/n² for the original allowance.
Predict that doubling n adds exactly two bits.

Use two independent standard Python calculations
with rational enclosures. Driver uses Machin's
formula, integer roots, Fibonacci recurrence,
direct times and exponential series. Checker uses
arctangents of 1/2 and 1/3, bisection for √5,
the alternating Fibonacci error identity in 455,
reciprocal exponentials, and the scaled excess
and spacing from (3)–(4) using the exact centers.
Check scalar estimates, every decision and both
outward rounding cells. Compare both tables by
default with extra reporting under `--details`.
Keep forecast misses and leave disagreements or
insufficient precision open.
