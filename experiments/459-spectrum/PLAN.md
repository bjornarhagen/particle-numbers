# 459 · Can the two neighboring frequencies rescue a dark picture?

Use [456's rippled launches](../456-ripple/).
Take **one picture of the complex field**
at T. Can we read the starting winding
even when the main Fourier peak disappears?
Our prediction is yes over a known range,
with a sharp order of accuracy. The ring
can pass through zero on the way.

## What we measure

Keep R=5/2, α=(3−√5)/2, θ=πα, T=Rθ,
k=n/R. Use x in length units modulo
2πR and ξ=x/R in radians. The equation
and launch are

    u_tt+u_t/2=u_xx+(1−|u|²)u,
    u(0,x)=p(x)=exp(i nξ+iφ+iδ sin(ξ+ψ)),
    u_t(0,x)=−5p(x)/4.

Both angles φ,ψ are arbitrary and unknown,
as is 0≤δ≤1/4. Read y=exp(t/4)u at T.
Assume exact time, position, scaling,
orientation of the ring and processing.
Allow any complex error of magnitude

    ε=.01 max(δ,1/N)

at each sampled site. For the original
field multiply ε by exp(−T/4). Errors
can act together. Assume

    32,768≤B≤n≤N,       J≥max(5,N−B+1).

Take J equally spaced samples starting
at ξ=0. Compute the J Fourier averages,
each with normalization 1/J. For bin
h multiply by exp(−ihξ) before taking
the mean. Use cyclic bin indices.

1. Pick a bin of largest length P.
2. Look **two bins away** in both
   directions. If a partner exceeds P/2,
   return the bin halfway to that partner.
   Otherwise return the peak bin.
3. Read the sole count in [B,N] with
   that residue modulo J.

We predict exact recovery on every
input. This costs J complex samples
with shared phase and J² complex products
for a direct transform. A Fourier transform
algorithm can reuse work. The result
also gives Fibonacci membership with
a separate comparison to the sequence.
The first two steps alone should give
n modulo J for **any** J≥5.

## Two bounds from the equation

Write z=(p(x+t)+p(x−t))/2. Subscript
zero denotes δ=0, with the same n and φ.
For the pure launch y₀=e^{i(nξ+φ)}a(t).
At T write

    C=17/16,      c=−1+CT/2−3(1−exp(−T/2))/4.

Then 0<c<1/64 and

    |a(T)−cos(nθ)−c sin(nθ)/k| ≤ 12/k².                  (1)

Use [452's calculation](../452-native/PLAN.md#why-this-push-and-radius)
for the amplitude instead of its derivative.
Here a is the amplitude **after removing
damping**. Its integral formula is

    a=cos(kt)−sin(kt)/k+
      ∫₀ᵗ sin(k(t−s)) F(s,a(s)) ds / k,
    F(s,v)=Cv−exp(−s/2)|v|²v.

On [0,3], |a−cos(kt)|≤(1+1.064t)/k.
Replacing a in the integral by cos(ks)
costs at most 10/k² by the same absolute
bound in 452. In the linear term the
constant frequency gives Ct sin(kt)/(2k)
and the remaining integral of sin(k(t−2s))
vanishes. Expanding cos³, the constant
part gives −3(1−exp(−t/2))sin(kt)/(4k).
The other three terms cost at most
[3/8+(1+1/2)/8]/k² by integration
by parts. This proves (1), including
the initial velocity term.

For the ripple we need the sharper
**difference** estimate, uniform in x,

    |(y−z)−(y₀−z₀)| ≤ 1625 δ/n       (0≤t≤3).           (2)

The [characteristic formula in 456](../456-ripple/PLAN.md#a-bound-uniform-in-position-and-phase)
gives |y|≤9/8. A common phase rotation
preserves that proof. Subtract the pure
formula. First integrate the velocity
difference and the force difference
F(s,z)−F(s,z₀) against the same triangles.
Removing exp(ikx) leaves these bounds on
the amplitude and its x derivative

    p−p₀                δ,    δ/R
    F(s,z)−F(s,z₀)     2δ,   2δ/R.

Indeed the carrier-free z₀ is constant
in x, both z fields have length at most
one and the derivative of F in its
complex argument has norm at most two
there. Integration by parts against the
carrier therefore costs at most

    [1+t/R+2t+t²/R] δ/k.

Put D(t)=sup_x |(y−z)−(y₀−z₀)|.
For the remaining force compare y with
z+(y₀−z₀) first. The latter stays in
the disk of radius 9/8 by the pure
estimate. On this disk F has first
and second derivative norms at most
3 and 7, since the second derivative
norm is bounded by 6|v|. Thus the
additional integrand is bounded by

    3D(s) + 7δ(1+1.064s)/k.

For the second term take the mixed
difference with increments z−z₀ and
y₀−z₀. The whole parallelogram is
in the disk by convexity.

Integrating yields

    D(t) ≤ δ/k [1+2.4t+7.8t²/2+7.448t³/6]
             +3∫₀ᵗ(t−s)D(s) ds.

Iterate as in 456. Each monomial
tʲ/j! becomes a series with terms
3ˡ t^(j+2l)/(j+2l)!, bounded by
100/(√3)ʲ since cosh(3√3)<100.
Using √3>1.73 gives

    100(1+2.4/1.73+7.8/3+7.448/(3·1.73))<650.

The total is below 650δ/k for δ>0,
giving (2). At zero ripple D=0.

## Why the peak rule works

Apart from the common phase, the
following five Fourier coefficients
give a useful approximation at T.
Write r=nθ.

| Bin relative to n | Coefficient |
| ---: | --- |
| 0 | (1−δ²/4)cos r + c sin r/k |
| +1, −1 | ±(δ/2)exp(±iψ)cos(r±θ) |
| +2, −2 | (δ²/8)exp(±2iψ)cos(r±2θ) |

Expand the launch ripple through
degree two before forming z. Each
spatial frequency l then acquires
cos(lθ) by the two translations.
Add the pure correction from (1)
and bound the remaining difference
by (2). All five bins are distinct
modulo J. The measured coefficients
differ from this table, zero elsewhere,
by at most

    q = 12/k²+1625δ/n+δ³/6+ε.                              (3)

This follows already pointwise for the
field error, including the Taylor tail.
A normalized Fourier average does not
increase this bound.

For the uniform argument keep the
exact pure correction a(T)−cos r at
bin zero instead of c sin r/k. Its
magnitude is below .042/n. The error
in (3) now drops to

    e=1625δ/n+δ³/6+ε ≤ .061δ+.01H,   H=max(δ,1/n).

All bins except the center and its
two nearest neighbors have length
less than .103H, since δ²/8≤δ/32.
We use sin θ>.92 and |cos θ|<.4.

* If δ≤1/n, let m be the nearest
  odd integer to 2nα and d=|2nα−m|.
  Since α solves X²−3X+1=0,
  the nonzero integer norm gives
  d(2√5 n+1)≥1. Thus d>.222/n and
  |cos r|=sin(πd/2)>.345/n by the
  cubic lower bound for sine at
  .222π/(2n). The center is above
  (.984·.345−.042−.071)H>.22H.
* If δ>1/n and |cos r|≥.45δ, the
  same center argument gives P>.22H.
  Otherwise |sin r|>.99. The stronger
  neighbor is at least
  (.99·.92/2−.071)δ>.22H.

Thus P>.22H and all bins outside
the three are below P/2. If one
neighbor wins, P≤δ/2+e implies
δ>.298H and e<.095δ. Also

    .984 |cos r| ≤ P+e+.042/n ≤ .684H.

Hence |cos r|<.18 and |sin r|>.98.
Even the weaker neighbor is above

    [(.98·.92−.18·.4)/2−.095]δ > .30δ > P/2.

The peak rule now succeeds whichever
bin wins a tie. It never needs a local
phase at a zero of the field.

## How can it fail?

**One fewer sample on this grid.**
Take B=Fⱼ≥32,768, N=2B, J=B and
δ=0. At both counts B and 2B the
sampled spatial factors are identical.
One count is Fibonacci and the other
lies strictly between the next two
terms. By [452](../452-native/PLAN.md#why-fibonacci)
the distances of their angles to πℤ
are at most 2/B and 4/B. By (1)
their scaled lengths differ from one
by at most 78/B² and 27/B² respectively.
Both are below .01/N. Choose the
unknown phases to make the arrows
point right. Constant unit reports
then fit either input. This does not
rule out nonuniform sites.

**Even the whole continuous complex
picture.** Take n=F₃ⱼ/2≥32,768 and
N=F₃₍ⱼ₊₁₎/2. Here subscripts denote
3j and 3(j+1). These are integers,
since the Fibonacci parity repeats
every three terms. For β=(√5−1)/2,

    αFₗ=Fₗ₋₂+(−1)ˡβˡ,    √5 Fₗβˡ=1−(−β²)ˡ.

Thus |cos(nθ)|≤πβ^(3j)/2<.36/n
because F₃ⱼ₋₂ is odd. The same
bound holds with N. At zero ripple
both fields have length below .41
divided by the respective count.
Since N<5n, their midpoint is a
common picture within 1.23/N of
each at every position. For a fixed
positive δ the length of each field
can grow by at most 1.05δ, by (2)
and |z−z₀|≤δ. Thus errors at most
2.3 max(δ,1/N) already suffice for
an ambiguity on this family. The
order of the guaranteed error in N
and δ cannot be improved uniformly
for the count. These pairs need not
have different Fibonacci labels.

## Finite checks

Use j=9,…,16 in order. Put L=F₃ⱼ/2.
Within each j take n=L+l, l=−8,…,8,
B=L−8, N=L+8 and J=17. For each n
use s=0,1,2,3 in order for the four
ripples 0, 1/(2n), 1/n and 1/8.
In `tests.csv` give 544 rows

    j,l,n,s,center,minus,plus,tail,q,leader

Give the absolute values of the
first three entries of the five-bin
table, the common bound δ²/8 on the
remaining two, and (3). Round these
five numbers down in units of 10⁻¹⁸.
Use full bounds for decisions. Give
leader=0 if the center exceeds each
other entry by more than 2q. Give
one if the larger side exceeds both
center and tail by more than 2q.
Use −1 otherwise. Test every possible
peak in the resulting error intervals,
including the unfavored side in a tie.
Check modulo 17 and the final count.
Predict **leader=1 exactly at l=0,
s=2 or 3**, zero elsewhere.

In `controls.csv` give eight rows

    j,L,N,dark,short,long

Here N=F₃₍ⱼ₊₁₎/2 for the dark pair.
Use D(n)=|cos r+c sin r/k|+12/k².
Give dark=N[D(L)+D(N)]/2. Predict
this is between .95 and .98 for odd
j, .86 and .89 for even j. With
B=2L take short=2B·78/B² and
long=2B·27/B² from the grid test.
Predict both below .01. Round these
three bounds down in units of 10⁻¹⁸.

Use integer or rational enclosures.
The driver computes π by Machin,
√5 by integer root, c by exponential
series, reduces nθ directly, and
tests the bin decisions from component
bounds. The checker uses π from the
arctangents of 1/2 and 1/3, bisection
for roots, reciprocal exponential,
and reduces the angles via the Fibonacci
error above. It builds side entries by
angle addition and verifies the cyclic
decisions separately. Certify all
floors and comparisons, including
the bounds on c, sin θ and cos θ.
Keep all misses. Any disagreement or
unresolved calculation leaves that
claim open. These tests check bounds
on solutions, not simulated pictures.
Use standard Python only. Verify all
rows by default and give additional
reporting under `--details`.
