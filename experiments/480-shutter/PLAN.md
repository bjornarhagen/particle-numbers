# 480 · Can three weighted exposures count the turns?

[471](../471-early/) took three
brightness readings at a time
chosen from an upper count.
Try an exposure of **fixed duration
and shape** instead. Let the cameras
weight the beginning more heavily
and taper smoothly to zero.

## Predictions

Use [457's equation, unit lengths,
push and launch bounds](../457-nodes/PLAN.md).
Let R=5/2, k=n/R, θ=x/R, with
integer n≥10¹² and no upper limit.
Start the exposure exactly at
launch. Set

    T=10⁻⁴,   w(s)=4(1−s)³,   J(t,x)=exp(t/2)|u(t,x)|²,
    I(x)=∫₀¹ w(s) J(Ts,x) ds.

This is a weighted mean of the
normalized brightness. It is one
real number at each of θ=0,2π/3,4π/3.
Use exact positions, time, weights
and processing. Define

    A(s)=exp(−Ts/2),   B(s)=1+5(1−A)/16,
    C₁=∫₀¹ w(B/2−A/32) ds,
    C=3/(2T²)−2/T+C₁.

Predict recovery of the exact
starting count as follows.

* At each site use
  p̂=√[Ĉ/(reported I−1/2)].
  Round R times the average of
  the three estimates.
* Allow absolute error .01 C/k³
  per integrated reading, and
  .001 C/k in the numerical value
  Ĉ used for the constant. These
  are **separate** bounds. The
  first concerns the final scalar
  exposure. Neither allows changing
  the shape of the shutter.
* Without knowing k, use successive
  refinements below. Three distinct
  integrals suffice. This assumes
  access to finer digits of a stored
  integral or identical replays.
  We do not assume a fixed number
  of readout bits suffices.

Predict two opposite sites can fail
exactly. With ideal weights even
whole integrated pictures can be
ambiguous for noise of order k⁻³
with a larger constant. A small
miscalibration of the shutter can
also cause an exact ambiguity.

## How the local slope survives the average

Write d=ψ′ in physical distance,
p=k+d(x), and a=2pT. We will show

    |I−1/2−C/p²| < 220000/k³.                                (1)

The two key terms in C come from
the first derivative and value of
the weight at the **start**. The
cubic taper makes three boundary
terms vanish at the end.

Use s throughout for relative
time. Define

    Δ=[ψ(x+Ts)−ψ(x−Ts)]/2,      S=d(x+Ts)+d(x−Ts),
    c=−1+17Ts/32−3(1−A)/4,      z=kTs+Δ.

By [457's camera formula](../457-nodes/PLAN.md#what-the-camera-sees),
after expanding its square we have

    J = 1/2 + cos(2z)/2 + c sin(2z)/k
        + [B/2−A/32 + Re(U exp(2iz)+V exp(4iz))]/k² + E,
    U=B/2−c²+i c S/2,    V=A/32,     |E|≤81000/k³.

The derivatives of exp(iψ) give
|d|,|d′|≤1/4, |d″|≤17/64 as
in 472. Write r=Δ−Ts d(x) and
H=exp(2ir), so exp(2iz)=exp(ias)H.
From here primes on time functions
are in s. The first three values
r(0),r′(0),r″(0) vanish. Since
|r‴|≤17T³/64, we have

    |r^(j)| ≤ (17/64)T³ s^(3−j)/(3−j)!    for j=0,…,3.

Differentiation gives |H−1| and
the first three derivative magnitudes
of H below T³. Also |c|≤1 with
its first three derivatives bounded
by T, and |S|≤1/2, |S′|≤T/2.
Write ρ=k/p. Both ρ and its
reciprocal lie between .999999
and 1.000001.

### The leading cosine

Direct integration gives

    (1/2)∫₀¹ w cos(as) ds = 6/a²−12(1−cos a)/a⁴.

Its first term is 3/(2T²p²).
On the k³ scale the second has
magnitude at most 1.5ρ⁴/(kT⁴)
below 37501.

For the remaining integral with
factor w(H−1) the first three
boundary terms vanish at both
ends. Integrate by parts three
times. The integrals of the
absolute derivatives of w at
orders 0,1,2,3 are 1,4,12,24.
Thus the integral of the absolute
third derivative of the product is
at most (1+3·4+3·12+24)T³=73T³.
With the half factor, the error
on the k³ scale is at most
73ρ³/16 < 5.

### The velocity term

Use g=wcH. Then g(0)=−4 and
g′(0) is real. The first three
derivatives of cH have magnitude
below one by the preceding bounds.
Integrate exp(ias)g by parts
three times. The term in g′(0)
is real, so

    |Im ∫₀¹ exp(ias)g ds + 4/a|
         ≤ [|g″(0)|+∫₀¹ |g‴| ds]/a³ ≤ (52+73)/a³.

After dividing by k the error on
the k³ scale is at most
125ρ³/(8kT³)<41. Replacing
−4/(ak)=−2/(Tpk) by −2/(Tp²)
costs at most ρ²/(2T)<5001
on that scale.

### The second-order terms

We have |U|<2, |V|≤1/32 and
|(UH)′|, |(VH²)′|<1 by the
product rule. Integrate each
oscillating term once by parts.
The absolute integrals including
the weight are bounded by

    (4·2+4·2+1)/a,    (4/32+4/32+1)/(2a),

respectively. Their sum is below
18/a, costing less than 90001 on
the k³ scale after division by k².
The mean contributes C₁/k² with
0<C₁<1. Changing k² to p² in the
denominator costs less than one
on the k³ scale, since
|2d+d²/k|ρ²<1.

The original residual costs at
most 81000 on this scale since
w≥0 has integral one. Adding all
the allowances proves (1).

## From exposures to the count

We have 149980000<C<149980001,
so 220000<.0015 C. Under the
stated tolerances, reported I>1/2
and

    |p²(reported I−1/2)/Ĉ −1| < .013/k.

Indeed the integrated error and
noise contribute at most
.0115(p/k)²/k relative to C, the
constant error .001/k, and the
denominator costs at most a factor
1/(1−.001/k). Since the derivative
of the reciprocal square root
has magnitude below .51 in this
neighborhood, |p̂−p|<.0067.
By [471's quadrature bound](../471-early/PLAN.md#why-averaging-three-works),
the three-site mean of d has
magnitude below .185. Thus

    R(.185+.0067)<.48

turns of error remain, enough
for rounding.

### How many digits?

At each refinement b=1,2,… request
the three integrals with absolute
errors η=2^(−b). Let y be the
first report minus 1/2 minus η.
When y>0 put

    K=√(160000000/y).

By (1), 140000000/k²<I−1/2
<160000000/k² at every site.
Hence k≤K. Stop when
η≤10⁶/K³ and compute C to
absolute error ≤10⁵/K. Both
tolerances suffice. When η≤10⁵/k³
we have y>10⁸/k² and K<2k,
so this always stops.

For the numerical constant use

    C₁=21/32−(3/16) ∫₀¹ wA ds,
    ∫₀¹ wA ds=24 Σ_{j≥0} (−T/2)ʲ/(j+4)!.

Integrate the exponential series
term by term, using three integrations
by parts for the polynomial moments.
The first omitted term bounds the
remainder. A fixed number of terms
need not suffice across counts.

## Where can it break?

### Two opposite sites

Compare n and n+1 with respectively
+δ sin(2θ) and −δ sin(2θ) at θ=0,π.
For .24≤δ≤.26 these meet the
[launch bounds of 471](../471-early/PLAN.md#two-sites-at-opposite-ends).
The two readings within either
launch coincide by symmetry.
The two p values differ by 1.6δ−.4,
which is −.016 then .016 at the
two endpoints. Both p values lie
in [k,1.000001k]. Hence the two
centers C/p² in (1) differ by more
than .031 C/k³ with opposite
signs in the two cases. The errors
allow less than .003 C/k³. By
continuity some δ gives exact
agreement. This also covers one
camera. Other placements of two
cameras remain open.

### Insufficient reading precision

For pure launches at n and n+1 write
h=k+1/R. The normalized pictures
are constant around the ring. By
(1) their cubic weighted difference
is positive and lies between
.79 C/h³ and .81 C/h³. Indeed the
central value on this scale in
units of C is (h/k)(1+h/k)/R.
Since h/k<1.000001 the two errors
fit these bounds. Errors of .5 C/h³
let both give the same midpoint
everywhere. This rules out a
uniform improvement in the order
of the precision at this shutter.

### An imperfect shutter

Keep T fixed. Replace w by the
normalized nonnegative mixture

    (1−δ)w(s)+δ·5(1−s)⁴,     0≤δ≤4/n.

On a pure wave of frequency h the
quartic weight gives I₄ with

    I₄−1/2 > 2.49/(hT)².

In fact the leading half cosine
has integral 10/(2hT)² with error
at most 30/(2hT)³, since the weight
has derivative −20 at zero and
integrated absolute third derivative
60. The velocity term costs less
than 11/(2h²T) by one integration
by parts. The remaining terms
including the residual cost below
4/h² by the expansion above.
The nominal cubic reading at h
has excess below 1.501/(hT)².

Thus at δ=4/n the increase exceeds
.989·4/[n(hT)²], larger than
.81 C/h³ since h/n≥1/R. Somewhere
between the endpoints a pure n+1
launch with this unknown shutter
gives **exactly** the nominal pure n
reading everywhere. The two cases
use different calibrations. In
each case all cameras share one
shape. Fixed duration and total
weight alone cannot replace knowing
the shape.

## Checks before scoring

Use n=10¹², 10¹³, 10¹⁴, 10¹⁵, 10¹⁶,
10¹⁸ in order. For each use a=0,…,4
then b=−1,0,1. For a use these
added phases in order,

    0,  .26 sin(2θ),  −.26 sin(2θ),  .1 sin(3θ),  −.1 sin(3θ).

These meet the 471 bounds. At
each site use the synthetic report
and numerical constant

    1/2+C/p²+.008 b C/k³,       Ĉ=C(1−.0008 b/k).

These fit the true wave by (1).
In `tests.csv` give 90 rows

    n,a,b,shift,first,call,alone

Give the shift from n for the
three-site and first-site estimates
before rounding, down in units of
10⁻⁹. Use exact values at b=0.
Round the two unrounded estimates
to the nearest integer for call
and alone. Predict all calls correct,
|shift|<.312, and alone correct
except n+1 at a=1 and n−1 at a=2.

For each n also give one row in
`controls.csv`, six rows

    n,bits,order,leading,velocity,start,tail

Give the least b≥0 with
2⁻ᵇ≤.01 C/k³, and least j≥0
where truncating C₁ after term j
meets .001 C/k by its first omitted
term bound. Predict bits
96,106,116,126,135,155 respectively
and order one except two in the
last row.

Use a pure wave, its center from
(1), and no measurement error.
Give the shift from n using three
incomplete values of C in turn,

* leading, 3/(2T²) alone,
* velocity, also include −2/T,
* start, also include C₁ evaluated
  by freezing A at its initial
  value one, i.e. add 15/32.

Round these shifts down in units
of 10⁻⁹. In judging the predictions
allow .002 turns either way for
(1). This suffices by the .51
derivative bound since each
square root ratio is below 1.001
and R·1.001·.51·.0015<.002.
Predict leading misses high by
more than 10⁷ turns and velocity
low by more than 1000 throughout.
Predict start rounds correctly only
on the first two rows, then misses
low. Finally give

    tail=−12 k³[1−cos(2kT)]/[(2kT)⁴ C]

rounded down in units of 10⁻¹⁵.
This isolates the end term of the
leading half cosine. Predict it
negative with magnitude below
.000251·10¹²/n throughout.

Use independent standalone standard
Python calculations. The driver
uses the moment series above,
integer roots, the reported
exposures, Machin's formula,
direct phase reduction and cosine
series. The checker integrates
the exponential against the cubic
by parts, uses root bisection,
cancels the constant algebraically
in the stress tests and uses the
arctangents of 1/2 and 1/3,
half angles and doubling for the
oscillating end term. Verify scalar
guards and use rational enclosures
for all rounding and signs.
Retain misses and leave disagreement
or inadequate precision open. Check
all rows by default and give extra
reporting under `--details`.
