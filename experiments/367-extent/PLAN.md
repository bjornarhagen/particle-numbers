# 367 · Does a bound on cloud size limit the photon cost?

[364](../364-photons/) gives three-turn and four-turn
clouds that need more photons as they grow wider.
How bad can this get if at least half the light
has to stay inside a known radius H?

## Predictions

Use the [smooth steady family of 361](../361-disks/PLAN.md#prediction-and-assumptions)
with known axis, unknown absolute winding m=3 or
4 and global coefficient bound K>0. Take
g=K+2. As in 364 allow prescribed backgrounds.
Require at least half the light in the centered
disk of radius H in the view down the axis.
In space this means the cylinder over that disk.
A strict outer edge would be inconsistent with
the assumed positivity off the axis.

Each photon gives its exact position. Positions
are independent with density proportional to
brightness. For fixed 0<ε<1/2 let T_ε be the
least number of photons for which **one rule**
can keep its error probability at most ε on
every allowed cloud. The rule knows the bounds.
The particular wave and background remain unknown.
Allow randomized measurable decisions. One may
use the full 3D positions or just the projected
image. Neither instrument sees the other field
or phase.

Put X=√K H. In both models predict

    log T_ε = 2X + O_ε(log X),        X→∞,                    (1)

with natural logarithms. Thus the mass restriction
restores a uniform photon guarantee but the worst
cost is exponential in the allowed size. We give
finite bounds for X≥1024. We will also distinguish
a known fraction of light in a small disk from
lower bounds on unnormalized brightness.

## A uniform rule using just two counters

Write n=2m+2, so n is eight or ten. Use the
dimension change in [361](../361-disks/PLAN.md#move-the-radius-power-into-the-dimension).
If A(r,z) is the amplitude at radius r and height z,
then D(r,z)=A(r,z)/r^m is positive, radial in the
first n of n+1 coordinates and satisfies

    |ΔD|≤K D,       ∫ D² < ∞.

The disk total is

    S(R) = 2π ∫₀ᴿ r^(n−1) ∫ D(r,z)² dz dr.

As in [the Gaussian argument of 361](../361-disks/PLAN.md#a-height-estimate-from-positive-gaussian-averages)
first replace D by its Gaussian average at time
δ>0. The bounds persist and the disk totals tend
to the original ones as δ decreases to zero. For
the regularized function use

    exp(−Kt)D ≤ H_t D ≤ exp(Kt)D,

where H_t is convolution with the Gaussian kernel

    h_t(x)=(4πt)^(−(n+1)/2) exp(−|x|²/(4t)).

For any positions x,y at distance at most H and
0<t<T, completing the square in w gives

    h_t(x−w)/h_T(y−w)
       ≤ (T/t)^((n+1)/2) exp(H²/[4(T−t)]).

Integrate against D(w) and apply the two Gaussian
bounds. Taking t=1/K and T=t+H/(2√K) gives

    D(x) ≤ exp(2+X) (1+X/2)^((n+1)/2) D(y).

Compare radius r≤H with radius rR/H at the
same height in the same direction, for R≤H.
Square and integrate, changing the radial
variable in the second integral. Letting δ
decrease to zero yields

    S(R) ≥ S(H) (R/H)^n exp(−4−2X) (1+X/2)^(−n−1).

Use inner radius R=1/(2√K) and outer radius 2R.
Since K(2R)²=1≤n/8 the ratio rule of 361 works
with 10% relative error on both disk totals.
Take the nearer of the two allowed answers on
the logarithmic scale. Fix arbitrary answers for
ties or zero counts. When H≥R the inner fraction
is at least

    P = exp(−4−2X) / [2 (2X)^10 (1+X/2)^11].                (2)

For H<R use P=1/2 by inclusion. Each counter
at true fraction p has mean Tp and variance
Tp(1−p). The probability either counter misses
the 10% allowance is at most 200/(TP) by
Chebyshev's inequality and addition. Thus

    T_ε ≤ ⌈200/(ε P)⌉.                                      (3)

This gives the upper estimate in (1). No knowledge
of the vertical profile or absolute brightness
is needed.

## A bright ring can hide two different cores

Suppose X≥1024. Use

    b=128/√K,   α=√(K−2/H²),    L=H−2b−2/α,
    U=√(b²+r²),     d=√(b²+(U−L)²),
    h(r)=√(b/U) exp(−αd),     f(z)=1/(1+(z/H)²).

Thus 127<αb<128 and L>5b. The ring is centered
at U=L. Put s=r²/b² and take the smooth cutoff

    ξ(s)=exp(−s/(1−s)) for s<1,     zero for s≥1,
    B(s)=s+ξ(s),      c_m(r)=[s/B(s)]^(m/2).

At s=1 all one-sided derivatives of the
exponential vanish since each is a polynomial
in 1/(1−s) times that exponential. Outside
r=b both core factors c_m are exactly one.
Inside they vanish at the required orders.

Use azimuth φ and prescribe

    A_m=C_m c_m h f,       V_m=A_m exp(imφ),
    v=exp(iωt)V_m,         ω=3/4.

Take C_m=1/8 initially. We can decrease one
of the constants to give equal total brightness
without changing the position laws. The phase
times r^m is a Cartesian polynomial, so these
profiles are smooth. They are positive in
magnitude off the axis and have finite mass and
gradient integrals by exponential radial decay
and the rational height factor.

### Check the global bound all the way to the axis

Write L_m=∂rr+∂r/r−m²/r². We prove

    |G|≤α²,        G=L_m(c_m h)/(c_m h).                    (4)

Then F=−G−f″/f, extended by continuity, has
|F|≤K since |f″/f|≤2/H². Prescribe the other
field's brightness as

    1+(ω²−1−16A_m²−F)/g.

This is bounded, continuous and positive since
g=K+2 and 0≤A_m≤1/8. It gives the required
equation ΔV_m+F V_m=0. The prescribed field
need not solve its own equation.

Use radial derivatives in the next identities.

    U′=r/U,    U″=b²/U³,
    d′=(U−L)U′/d,   d″=b²(U′)²/d³+(U−L)U″/d,
    L₀h/h = α²(d′)² − α[d″+(1/r−U′/U)d′]
              + 3(U′/U)²/4 − (U″/U+U′/(rU))/2.

In particular |d′|≤r/U, |d″|≤2/b and
1/r−U′/U=b²/(rU²). The bracket has magnitude
at most 3/b. It is also bounded **below** by
−2b²/U³, since d″≥−b²/U³. The square root
factor √(b/U) in h lets us keep this last bound
small even where |d′| is near one. For r≥b
we have G=L₀h/h−m²/r². Hence

    −3α/b−17/b² ≤ G ≤ α²(1−b²/U²)+2αb²/U³+3/(4U²).

This lies in [−α²,α²] since αb>127.

For r≤b we have (d′)²≤1/2. We also need
the core derivatives. Write p(s)=B(s)^(−m/2).
For 0≤s<1 set y=1/(1−s). Then

    ξ′=−y² exp(1−y),      ξ″=(y⁴−2y³) exp(1−y),

with primes now denoting s derivatives. Each
y^j exp(1−y) has maximum j^j exp(1−j) for
y≥1 and integer j≥1. Thus |B′|≤1, |B″|≤22
using 8/3<exp(1)<3. Also B≥1/3 by using ξ
up to s=1/2 and s from then on. It follows
by differentiation that

    |p′/p| ≤ 6,       |p″/p| ≤ 2·3·9+2·3·22=186.

Returning to radial derivatives and using
c_m=(r/b)^m p(s), we get

    |c_m′/c_m| ≤ 16/r,
    |L_m c_m/c_m| = 4 |(m+1)p′(s)+s p″(s)|/(b² p(s))
                  ≤ 864/b².

Since |h′/h|≤r(α/b+1/(2b²)), the cross term
2(c_m′/c_m)(h′/h) costs at most 32α/b+16/b².
Adding these estimates to the bound on L₀h/h
gives

    |G| ≤ α²/2+35α/b+882/b² < α².

Every term extends continuously to the axis
by the formulas in s and U, including the
cross term since h′/h is r times a smooth
function of r². This proves (4).

### How rarely does a photon see the difference?

After canceling common factors in radial
probabilities, r dr=U dU leaves just the measure

    c_m(r)² exp(−2αd) dU,       U≥b.

The band L≤U≤L+1/α lies outside the core.
Its integral is at least exp(−2αb−2)/α since
d≤b+1/α there. At r>H we have U>H, d≥U−L.
The integral there is at most exp(−2α(H−L))/(2α).
The ratio to the band is at most

    exp(−2αb−2)/2 < 1/2.

Thus both waves meet the size constraint.

In the core r≤b we have b≤U≤√2 b<2b and
d≥L−2b. The core integral is at most
b exp(−2α(L−2b)). Dividing by the band
bound shows that for either label the core
fraction is at most

    p = β exp(−2Z+10β+6),    Z=αH=√(X²−2),   β=αb=128 Z/X. (5)

This is below one for X≥1024. Conditional on
all T photons missing the core, the two laws
are identical even in 3D. The density shapes
agree everywhere outside the core and the
different constants cancel on conditioning.
For either label the event has probability at
least (1−p)^T≥1−Tp. If both error probabilities
are at most ε their sum is at most 2ε. But the
conditional probabilities of error on this
event sum to one. Hence

    T_ε ≥ (1−2ε)/p.                                        (6)

Since X−Z=2/(X+Z) and β is bounded, (6)
gives a constant times exp(2X) as a necessary
budget. This proves (1) together with (3).
The polynomial gap between the two finite
bounds remains open.

## Which brightness floors help?

A known positive fraction of all light in
the inner disk gives an immediate uniform
budget by using that fraction for P in (3).
Any known fraction in a fixed larger disk
also works by the same Gaussian argument,
replacing 1/2 by the known fraction. For
example, a bound on the mean squared radius
implies a half-light radius by Markov's
inequality. A known positive lower bound
on the brightness integral of a fixed band
plus a known upper bound on total brightness
gives a positive fraction in a fixed disk
containing that band.

An **absolute** lower bound in a fixed off-axis
band alone need not give a uniform photon
budget without any size information. Take the
profiles of [364](../364-photons/PLAN.md#two-smooth-waves-under-the-same-bounds)
at b=8, L→∞, K=3, with g=5 as here. Omit
the normalization 1/(L√Z_m) and retain the
factor 1/8. The bound on the spatial coefficient
is unchanged and A_m≤1/8 still holds. Throughout
8≤r≤16 and |z|≤1, for L≥16,

    A_m ≥ (1/√2)^4 (1/2)(1/2)/8 = 1/128.

This gives a positive brightness floor even
throughout a finite volume. The total light
grows like L² and the normalized position laws
are unchanged. Thus the obstruction of 364
still applies. The observer here sees a fixed
number of photons and no absolute flux reading.

## Challenges before scoring

Use standard Python integers and rational bounds.
No pilots or input tables. Test X=2^j for every
j=10,…,24 in order, with ε=1/100. Report the
budgets by their exponents, avoiding construction
of the large photon counts.

Put U₀=log(200/(ε P)), V₀=log((1−2ε)/p).
Use the actual P and p of (2) and (5). Compute

    c=⌈U₀/log 2⌉,   f=⌊V₀/log 2⌋,
    v=f log(2)/X,   u=c log(2)/X.

Require strict comparisons at both cutoffs,
so 2^f<T_ε≤2^c. Require 0<v<2<u. These tests
concern the quantitative bounds. We give no
measurement of the true least photon count.

* In `upper.csv` save j, X, −log P, U₀, c, u.
* In `rings.csv` save j, X, Z, −log p, V₀, f,
  v and the integer difference c−f.

Save j,X,c,f and c−f as integers and all other
quantities rounded down in billionths. Compare
all fields, row order and both counts of 15.
Predict u decreases strictly and v increases
strictly, with u<2.01 first at j=15 and v>1.99
first at j=17. At each doubling predict c−f
grows by 20, 21 or 22. The 21 comes from the
two powers in (2). Test unrounded comparisons.
Keep all missed forecasts.

Use at least 160 fractional bits with outward
rounding. Tighten bounds at uncertain comparisons.
Leave any remaining uncertainty or disagreement
open. In the driver use integer square roots
and the series for log x in powers of
z=(x−1)/(x+1) after reducing x by powers of
two. For the odd series 2 Σ z^(2i+1)/(2i+1)
bound the tail by the next term in absolute
value divided by 1−z². In the checker use
bisection on the root, and for 1≤x≤2 use
Σ (1−1/x)^i/i from i=1 with the tail at
most twice the first omitted term. Both
expansions follow by integrating geometric
series. Check each integer exponent at the
adjacent multiples of log 2. In the driver
combine the rational factors inside logarithms
before evaluating, in the checker take their
logs separately.

Check the numerical margins in the heat kernel
comparison, the disk rule and the core and
exterior bounds for (4). Include the bounds
on ξ and its derivatives and on p(s), using
the exponential series to bracket exp(1) with
8/3 and 3. Check the inequalities for the
band, core and tail including 127<β<128,
L>5b and p<1, and the fixed-band floor for
the profiles of 364. The Gaussian and radial
identities and the uniform statistical
conclusions also require proof review.
