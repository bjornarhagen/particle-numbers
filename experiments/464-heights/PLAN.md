# 464 · Can the entire brightness pictures match?

[463](../463-masking/) can hide a
Fibonacci count at many chosen sites.
Try two **whole** pictures at the same
time T on [457's ring](../457-nodes/PLAN.md).
Let one count be Fibonacci and the
other an outsider. Give the launches
independent smooth added phases, both
obeying 457. Compare brightness J
after removing the common damping.
Take both counts at least one million.

## Predictions

Order the counts n < m and write
k=n/R, K=m/R, R=5/2. Put
D=1/k²−1/K².

1. **Smaller count Fibonacci.** For
   m−n ≥ 200,000, somewhere the
   smaller count is brighter by more
   than D/6, hence more than
   2(m−n)/m³. This allows the two
   phase profiles to vary with the
   counts.
2. **Larger count Fibonacci.** For
   a gap at most D/6 everywhere the
   larger count's corrected angle
   must take **both signs**, with
   quantitative bounds below. If
   m−n ≥ 200,000 the smaller count's
   angle cannot change sign. These
   are necessary conditions only.
3. **Two fixed phase profiles.** In
   either order, keep one profile
   for the Fibonacci launch and one
   for the outsider as the two counts
   tend to infinity. Predict

       liminf k² max |Jₙ−Jₘ| ≥ B−(f+c)².                    (A)

   Predict the constant is sharp.
   Both the maximum and all averages
   below refer to position around
   the ring. This is an eventual
   result with no uniform starting
   count for the fixed profiles.

These are separation claims. No
algorithm for inferring the unknown
phases from one picture is assumed.

## Each picture has a height bound

Use 457's quantities at T=πRα,

    α=(3−√5)/2,    A=exp(−T/2),    B=1+5(1−A)/16,
    c=−1+17T/32−3(1−A)/4,    f=π/(R√5).

We have .222<A<.224, 1.242<B<1.244,
0<c<1/64 and .56<f<.566.
For count n and phase ψ in physical
position x put

    P(x)=[ψ(x+T)−ψ(x−T)]/2,
    rₙ=π(nα−nearest integer),     a=rₙ−c/k+P.

Thus P has mean zero and magnitude
at most T/4 < .75 by 457's first
derivative bound. Define b similarly
for m. We claim

    |Jₙ−(1+B/k²−sin²a)| ≤ 81001/k³ + (2/k)sin²a.          (1)

Indeed write s=sin(a+c/k), w=cos(a+c/k).
In [457's formula](../457-nodes/PLAN.md#what-the-camera-sees)
we can change the signs of s and w
together. The displacement c/k
absorbs the speed correction, since

    |ks−cw−k sin a| ≤ c²/(2k)+c³/(6k²) < 1/(8000k).

On the scale k² the change in the
square costs at most |sin a|/4000
plus 1/(8000k)². Apart from 81000/k
the remaining errors cost at most
1.31 s²+|s|/128, using the incoming
slope bound. Since |s|≤|sin a|+1/(64k)
these costs together fit inside

    3 sin²a + .01|sin a| + .001/k ≤ 2k sin²a + 1/k,

by 2|sin a|≤k sin²a+1/k. This gives
(1). The same argument applies at m.
At a zero of a the smaller count
therefore beats **every** value for
the larger one by at least

    G=B D−81001(1/k³+1/K³).                                 (2)

When m−n≥200,000 we have G>D/6.
Indeed the ratio multiplying 81001
after division by D is

    1/(K−k)+1/k−1/K ≤ 1/80000+1/400000−1/480000,

decreasing in K−k at fixed k and
in k at fixed K−k.

## When there is no zero

From [452's arithmetic](../452-native/PLAN.md#why-fibonacci)
the absolute mean of a, meaning
|average(a)|, is below .582/k on
Fibonacci counts and above 2.18/k
on outsiders. Use |krₙ|<.566 on
the list and |krₙ|>2.2 off it.
These estimates also hold at m
with K. On a Fibonacci count the
angle has magnitude below .7501
everywhere.

We use a no-wrap observation.
Either corrected angle v has
|v|≤π/2+.7501. If |sin v|≤.684
then |v|<.76 and |v|≤1.11|sin v|.
Use sin(.76)>.684, cos(.7501)>.684
and the cubic sine bound up to .76.
Also sin(.7501)<.683.

### The smaller count is Fibonacci

For m≤2n we claim

    max (Jₙ−Jₘ) ≥ G                                           (3)

even without the size condition on
m−n. If the difference everywhere
were below G, a would never vanish.
Subtract (1) at both counts to get

    (1−2/K)sin²b ≤ (1+2/k)sin²a.

Thus |sin b|≤1.001|sin a|<.684.
Since a has a fixed sign, averaging
gives

    |average(b)| ≤ 1.11·1.001 average(|a|)
                 < .65/k < 2.18/K,

impossible. If m>2n, instead take
a point where P=0. By 457 we have
k²(Jₙ−1)>.5 and K²(Jₘ−1)<1.466
everywhere for the latter bound.
Here .5−1.466(k/K)² exceeds
[1−(k/K)²]/6. This proves the first
prediction since D≥2R²(m−n)/m³.

### The larger count is Fibonacci

Suppose max |Jₙ−Jₘ| ≤ D/6.
If m−n≥200,000, (2) already
excludes a zero of a. Regardless
of separation, by (1),

    (1−2/k)sin²a ≤ (1+2/K)sin²b
                     +(1.244+1/6+2·81001/400000)/k².

Taking square roots gives
|sin a|≤1.001|sin b|+1.35/k<.684.
Since |average(a)|>2.18/k,

    average(|b|) > (2.18/1.11−1.35)/(1.001 k) > .61/k.

Yet |average(b)|<.582/K. Thus
the positive and negative parts
of b **each** have mean above
.014/k. This leaves room for a
match that uses sign changes on
the Fibonacci side.

## Two fixed profiles

Now label the wave numbers u for
the Fibonacci count and v for the
outsider, in either order. Write
ε=max(1/u,1/v)=1/k. Put

    a_F=P+s,       s=r_F−c/u,
    a_out=Q+r_out−c/v.

Here P and Q are the **fixed**
half differences of added phases.
By [455's Fibonacci identity](../455-onlytime/),
along index j of either parity
u r_F−(−1)ʲ f tends to zero.

To disprove (A) one would need a
sequence with maximum difference
at most C ε² for some fixed
C<B−(f+c)². Take a subsequence
on which r_out converges to r.
At leading order (1) gives

    sin²P=sin²(Q+r),     hence |P|=|Q+r|                     (4)

by the no-wrap observation. If
P vanishes identically then so
does Q by averaging. At every
point u²(J_F−1)≥B−(f+c)²+o(1)
by (1), and v²(J_out−1)<−2.8
by 457. This is already impossible.

Otherwise put t=r_out−r−c/v.
At any fixed point with P≠0
write Q+r=σP with σ=±1. Use the
sharper estimate in the proof of
(1), before bounding the squared
sine term by a multiple of k.
The error in J is at most
[81000/k+3 sin²a+.01|sin a|+.001/k]/k²,
uniformly O(1/k²), and similarly
at K. Thus

    sin²(P+s)−sin²(P+σt)=O(ε²).

Both s,t tend to zero, and the
derivative sin(2P) is nonzero
there. Hence s−σt=O(ε²), in
particular t=O(ε). Choose now
a fixed zero of P, which exists
by averaging. There Q+r=0 too.
The squared sines of s and t
differ by O(ε³), so by (1)

    J_F−J_out=B(1/u²−1/v²)+O(ε³).

Because B−(f+c)²<3B/4, the two
wave numbers must eventually
lie within a factor of two.
Now |s| is bounded below by a
positive multiple of ε. Two fixed
points with different σ would
force s=O(ε²), impossible. With
one common σ, averaging (4) in
its signed form Q+r=σP gives r=0.
But |t|>2.18/v and |s|<.582/u
contradict s−σt=O(ε²). This proves
the fixed-profile bound.

For sharpness take both profiles
zero and counts Fⱼ and 2F₂ⱼ along
odd j. Then u²(J_F−1) tends to
B−(f+c)². The doubled count has
bounded v²(J_out−1) and u/v tends
to zero. Thus (A) is attained in
the limit.

## Checks before scoring

In `tests.csv` take j=32,…,51
then l=25,…,30. Use n=Fⱼ,
d=Fₗ, m=n+d. All m are outsiders
with m<2n. Give 120 rows

    j,l,n,m,first,gap

Here first is the smallest integer
offset in [1,n] making (2) positive
for this n, without imposing an
outsider condition. Give gap=n³G/d
rounded down in units of 10⁻⁹.
Predict first strictly between
162000 and 165000, gap negative
for l≤26, between 0 and 3 at l=27,
between 5 and 13 thereafter.
Negative values mean this bound
does not certify a positive gap.

In `controls.csv` take j=32,…,51
with both profiles zero and
n=Fⱼ, m=2F₂ⱼ. Give 20 rows

    j,n,m,center,low,high,call

Use [463's small-angle bound](../463-masking/PLAN.md#what-shift-is-needed)
for the center of k²(Jₙ−Jₘ),

    B−(krₙ−c)²−(k/K)²[B−(Krₘ−c)²].

The derivation there of (1) needs
only wave numbers ≥400000 since
17/400000+.5·2.3/64<1. Here
|krₙ|<.566 and |Krₘ|<4·.566.
Allow 81001[1/k+k²/K³] on either
side. Round center and low down,
high up in units of 10⁻⁹. Use
the full intervals for call, +1
above the midpoint B−f²−c² of
the two limits, −1 below, 0 if
the allowance includes it. Predict
0 through j=36 then +1 at even
indices and −1 at odd indices.

Use independent standalone standard
Python calculations. Check the
scalar guards by rational bounds.
The driver uses Machin's formula,
integer square root, exponential
series and direct reduction nα.
Find first by bisection. The
checker uses the arctangents of
1/2 and 1/3, root bisection,
reciprocal exponential, Fibonacci
phase errors and a polynomial sign
test at first and its predecessor.
Certify all rounding and decisions.
Leave disagreements or inadequate
precision open. Keep every miss.
Check all rows by default with
additional output under `--details`.
