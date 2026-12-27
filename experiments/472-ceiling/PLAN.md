# 472 · One early picture with only an upper count

[471](../471-early/) assumes the
count lies between N/2 and N.
Keep the same early time and allow
the smallest counts as well. The
brightness curve flattens there.
We predict that the **number of
cameras can stay at three** for
positive counts. The measurement
precision has to change.

## What to measure

Use [457's ring](../457-nodes/PLAN.md).
Write R=5/2, θ=x/R, k=n/R.
The launch is P(x)=exp(i[kx+ψ(x)])
with velocity −5P/4. Keep ψ real,
smooth and periodic. Each of the
first four derivatives of exp(iψ)
in physical distance has magnitude
at most 1/4. Let d=ψ′. Assume
N≥10⁶ known, 0≤n≤N and

    t=πR/(4N),     J=exp(t/2)|u(t,x)|².

Use a uniform grid with exact
positions and time. Allow independent
absolute errors ≤.001/N² on J.
Any common rotation of the grid
can be absorbed in ψ and a constant
phase. Define

    C(v)=cos v,   S(v)=sin(v)/v with S(0)=1,
    G(v)=5S(v)/32−C(v)S(v)²/8,
    W(τ,p)=C(pτ)−τS(pτ)+τ²G(pτ),
    F(τ,p)=W(τ,p)².

For each reading take p≥0 in
[0,N/R+.25] giving the closest
F(t,p). Write h for the average
of these estimates. Use exact
arithmetic.

* **Positive counts.** Use three
  sites and round Rh to the nearest
  integer. Predict recovery of
  every n=1,…,N. Two opposite
  sites can fail at n=1,2 even
  with exact readings.
* **Allowing zero.** Use four
  sites. If h<.26 give zero.
  Otherwise round Rh. Predict
  recovery of every n=0,…,N.
  We make no minimality claim here
  for this second version.

Both predictions allow mixtures
of arbitrary frequencies subject
to the derivative bounds above.

## Keep the force in the first picture

For |τ−t|≤1/N² we have
1.96/N<τ<2/N. We claim

    |J(τ,x)−F(τ,k+d(x))| < 8τ³ < 64/N³,                    (1)

where J uses the actual time τ.
The model is even in its second
argument. In this derivation
p=k+d(x) can have either sign.

For y=exp(τ/4)u, the initial
velocity is −P. The characteristic
formula in [456](../456-ripple/PLAN.md#a-bound-uniform-in-position-and-phase)
gives three terms for y(τ,x).

1. Average P(x±τ).
2. Subtract half the integral of
   P(x+r) for |r|≤τ.
3. For 0≤s≤τ integrate half the
   integral of
   H(s,y)=(17/16−exp(−s/2)|y|²)y
   over |r|≤τ−s at x+r.

On the disk of radius 5/4, H has
length below four and Lipschitz
constant below six. Since
1+τ+2τ²<1.01, there is no first
exit before this observation time.
The same local construction and
continuation as in 456 apply.

Freeze the phase slope at the
camera. Write U(r)=P(x) exp(ipr).
By differentiating exp(iψ) we get

    |d|,|d′|≤1/4,       |d″|≤1/4+1/64

from the imaginary parts of its
first three derivatives after
removing the phase. Then
|P(x+r)−U(r)|≤r²/8, and

    P(x+r)=U(r)[1+i d′(x)r²/2]+error,
    |error|≤(1/4+1/64)|r|³/6+r⁴/128<.05|r|³

for 0<|r|≤τ. In the first term
the curvature correction after
averaging is purely imaginary
relative to P(x). It disappears
from the squared length through
order two. In the second term
the plane replacement costs at
most τ³/24.

Inside the triangle replace y(s,x+r)
by Z=U(r)cos(ps). The same three
terms give

    |y−Z|≤τ²/8+τ+2τ²<1.01τ.

Indeed both shifted endpoints are
within τ of x. Hence replacing
H(s,y) by H(0,Z) costs less than
7τ in the integrand, including
1−exp(−s/2)≤τ/2. This costs at
most 3.5τ³ after integration.

Remove P(x) from the resulting
force integral and write v=pτ.
The spatial integral gives
sin(p(τ−s))/p. The temporal factor is

    (17/16)cos(ps)−cos³(ps)
        = (5/16)cos(ps)−cos(3ps)/4.

Against cos(ps) the integral
is τ²S(v)/2. Against cos(3ps) it
is τ²[cos v−cos(3v)]/(8v²),
by direct integration, extended
at zero by continuity. The total
is τ²G(v). Consequently

    |y/P(x)−W(τ,p)−i d′(x)τ² C(v)/2| < 3.6τ³.

Both lengths before that subtraction
are below 1.02. Squaring and adding
the imaginary term's square ≤τ⁴/64
proves (1).

## Invert in squared slope

Always |v|<.8. As functions of
z=v² the derivatives satisfy

    C′=−S/2,       −1/6≤S′≤0,
    S>.89,         |G|<.29,        |G′|<.14.

Use S(v)=∫₀¹ cos(vr)dr and the
cubic sine bound. Therefore

    .67<W<1.01,     .444<−∂W/∂z<.501.

It follows that the derivative
of −F with respect to p² lies
strictly between 2.25/N² and
4.1/N². In particular the search
has a unique result even at p=0.
Projection to the range followed
by inversion costs at most

    (.001+64/N)/2.25 < .0005

in squared slope. For positive n
the true local slope is at least
.4−.25=.15, so the slope error
is below .0034. By [471's three-site
bound](../471-early/PLAN.md#why-averaging-three-works)
the mean of d at three uniform
sites has magnitude below .185.
The resulting error in turns is
less than 2.5(.185+.0034)<.5.

At four sites the mean of d has
magnitude below .131. Indeed
|d‴−6d²d′|≤1/4 from the fourth
phase derivative, so |d‴|≤11/32.
Only multiples of four survive
the average. As in 471, use the
sum of squared Fourier coefficients
of d‴ and Cauchy–Schwarz to bound
the retained sum of d by

    (R/4)³ (11/32) √[2(1+1/5)] < .131,

where the sixth-power tail is
bounded by its integral. Thus
h>.4−.131−.0034>.26 at positive
counts and rounding again works.
At zero the slope can reverse sign
but its magnitude is at most .25.
Then every estimate is below
√(.25²+.0005)<.26.

## Ways to fail

### Two opposite sites

At n=1,2 take respectively +δ sin(2θ)
and −δ sin(2θ), .24≤δ≤.26.
Use [471's symmetry and derivative
bounds](../471-early/PLAN.md#two-sites-at-opposite-ends).
At both sites 0 and π the two
slopes are .4+.8δ and .8−.8δ.
The difference of their squares
runs from −.0192 to .0192. Since
2.25·.0192>128/N, the actual
brightness differences exchange
sign by (1). The waves depend
continuously on δ. The two
readings on either ring are equal
by half-turn symmetry. Thus at
some δ both pictures match exactly
on this grid. A subset covers one
camera. This proves minimality for
uniform grids for positive counts.

### Even a full picture

With no ripples, n=1,2 give constant
brightnesses on the ring. Their
difference is below 2/N² by (1)
and 4.1(.8²−.4²)+128/N<2.
Both can give the same midpoint
reports within 1/N². Thus the
order of the accuracy requirement
is necessary at this time.

There is also a timing ambiguity.
For |p|≤1, (1) gives

    |J−[1−2τ+(17/16−p²)τ²]| < 10τ³.                          (2)

Indeed C differs from 1−v²/2 by
at most τ⁴/24, |1−S|≤τ²/6 and
G differs from 1/32 by ≤.14τ².
This gives error below .17τ³
in W before squaring and below
2τ³ afterward. The same estimates
apply to the model with G omitted,
using 1 in place of 17/16 in (2).

Read the second count at τ=t−1/N².
The difference J₁(t)−J₂(τ), scaled
by N², is now bounded above by

    −2+.48(πR/4)² + 2t + 160/N < −.14.

The second raw brightness is also
higher then, due to the shorter
wait. At the nominal time it is
lower by (1) and the derivative
bound. Thus with an unknown timing
error up to 1/N² an intermediate
time gives exactly the same raw
picture. We do not need a clock
error in the midpoint example.

### Drop the force

With n=1 and ψ=−.1 sin(3θ), all
three local slopes are .28.
Omitting G in the inverse makes
the estimate round to **zero** even
at exact readings. In fact the
brightness exceeds the simplified
model at p=.2 by (2), because

    (1/16−.28²+.2²)(πR/4)² > 160/N.

That model is also decreasing in
p² by the same derivative bounds.
Its estimates are therefore below
.2, including any clipped ones.

## Checks before scoring

Use N=10⁶, 2·10⁶, 10⁸ in order.
At each use the following cases.

| a | sites | n | added phase |
| ---: | ---: | ---: | --- |
| 0 | 3 | 1 | −.1 sin(3θ) |
| 1 | 3 | 1 | .26 sin(2θ) |
| 2 | 3 | 2 | −.26 sin(2θ) |
| 3 | 3 | 832040 | zero |
| 4 | 3 | N−1 | .1 sin(3θ) |
| 5 | 3 | N | .26 sin(2θ) |
| 6 | 4 | 0 | .26 sin(2θ) |
| 7 | 4 | 0 | zero |
| 8 | 4 | 1 | −.26 sin(2θ) |

For b=−1,0,1 in order report
F(t,k+d)+.0009b/N² at each site,
which fits the allowed error by
(1). In `tests.csv` give 81 rows

    N,a,b,sites,n,average,first,call,raw,clips

Give Rh−n and the same shift from
the first camera alone. Round these
down in units of 10⁻⁹. Use exact
slopes when b=0. Give the count
decision and the rounded estimate
without the zero gate. Count how
many readings fell strictly outside
the model range. Predict all counts
correct. Predict raw=n except at
a=6 when raw=1. Predict no clipping
except all four at a=7,b=1.

In `controls.csv` give three rows

    N,left,right,pure,clock,force

Use the differences of the models
in the failure examples, smaller
count first for δ=.24, δ=.26,
both pure and second pure early,
respectively. Normalize each at
its own time. For force use the
full model at .28 minus the model
without G at .2. Multiply all by
N² and round down in units of
10⁻⁹. Include 128/N on either
side for the decisions. Predict
the five quantities in (.073,.075),
(−.075,−.073), (1.84,1.86),
(−.16,−.14), (.092,.094).

Use two independent standard
Python routes with outward rational
bounds. The driver uses Machin's
formula, cosine and sinc series
and bisection in p. The checker
uses π from the arctangents of
1/2 and 1/3, small-angle series
and doubling, the equivalent
cosine difference for the third
harmonic, bisection in p² and
root bounds. Check all scalar
inequalities, decisions and
rounding. Retain all misses and
leave inadequate precision or
disagreement open. Compare all
rows by default and display extra
detail under `--details`.
