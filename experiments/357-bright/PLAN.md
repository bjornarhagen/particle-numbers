# 357 · When does brightness give the number of turns?

[298](../298-carrier/) supplies clouds with different
winding and identical brightness at launch. The
prepared waves in [09](../09-turns/) have more
structure. They approximate pure rotations in time.
Does that condition change what a camera can see?

## Predictions

Use the undamped second equation of [04](../04-core/)
on three-dimensional space,

    v_tt = Δv + [g(1−|u|²)−1−16|v|²]v,        g>0.

Take a classical solution v=exp(iωt)V with unknown
real ω. Write ρ for radius from a known vertical axis,
φ for azimuth, z for height. Assume

* V is bounded, twice continuously differentiable
  and has finite integral of |V|²+|∇V|²,
* the amplitude A=|V| depends only on ρ,z and is
  **positive everywhere off the axis**,
* B=|u|² is bounded and continuous.

This includes any full coupled solutions satisfying
these assumptions. We only need the v equation.
We also allow a prescribed first-field intensity B.
We make no existence or stability claim for full
coupled waves.

Predict all of the following.

1. The phase of V has the form mφ+constant. No
   extra vertical or radial changes are possible.
2. The brightness |v|² alone determines **l=|m|**.
   Two weighted measurements near the axis suffice
   if a bound on the coefficient in the equation
   is known. Relative errors up to 5% on each
   amplitude measurement are allowed. For smooth V,
   |v|² has exact order 2l at every axis point
   along the horizontal radius.
3. With B as well, two disjoint radial bands away
   from the axis suffice to recover m² and ω². This
   avoids very weak signals near the axis when the
   bands themselves are bright.
4. Neither sign can be determined from these
   brightness movies alone.

All readings below take the **square root of
brightness at each point before averaging** to obtain
an amplitude measurement. They presume volume data
and include a weight extending to all heights. A
line integral of intensity alone is a different
observation. The finite controls use exact synthetic
profiles, with no pilots or input tables.

## Why the extra phase must vanish

The spatial equation is

    ΔV + F V=0,      F=ω²+g(1−B)−1−16A².

Off the axis, F is time independent by this equation.
All horizontal circles about the axis have the same
integer winding m by continuity. On unwrapping φ the
domain is simply connected, so write the phase as
mφ+ψ with ψ real, single-valued and periodic in φ.
For example integrate Im(∇V/V), a locally exact
form, on the unwrapped domain. Increasing φ by 2π
adds 2πm.

Take the imaginary part after multiplying the
equation by the conjugate of V. Since A is
axisymmetric, div(A²∇φ)=0, so

    div(A²∇ψ)=0,       ∫ A² |∇ψ|² d³x < ∞.

For the bound use |∇V|²=|∇A|²+A²|m∇φ+∇ψ|².
The cross term integrates to zero on each circle.

Test the divergence equation with χ² atan ψ, with
χ supported away from the axis and infinity. Use
cutoffs between zero and one tending to one there.
The resulting integral of χ² A²|∇ψ|²/(1+ψ²) is
bounded by

    π (∫ A²|∇ψ|²)^(1/2) (∫ A²|∇χ|²)^(1/2).

For radius N→∞ cut off from distance N to 2N from
the origin, with slope 1/N. Multiply by a cutoff
from zero at ρ=exp(−2N²) to one at ρ=exp(−N²),
linear in log ρ between these cylinders. These
piecewise smooth cutoffs work by integration by
parts on the pieces. The first cutoff contributes
at most ∫A²/N² before a constant factor. The
second has derivative 1/(ρN²) in the transition,
giving O(N/N²) by boundedness of A and the vertical
extent at most 4N. Thus ∇ψ vanishes on every compact
set off the axis. This proves the phase assertion.

The remaining real equation is

    L_l A + A_zz + F A = 0,
    L_l = ∂ρρ + (1/ρ)∂ρ − l²/ρ².

In particular F and B are automatically
axisymmetric. Conjugating V alone changes the
sign of m. Changing the sign of ω alone also
preserves the equation. Both preserve the first
equation of 04 if imposed with the same u. This
explains the sign ambiguity even with all times
observed.

## Use two apertures near the axis

Put

    f(z)=1/(1+z²),     W(ρ)=(1/π)∫ A(ρ,z) f(z) dz.

This uses ∫ f=π. Take K≥2+sup |F|. In fact the
supremum is only needed in the cylinder used below.
Since |f″/f|=|(6z²−2)/(1+z²)²|≤2 we have

    |L_l W| ≤ K W.

Indeed integrate by parts twice in height to transfer
the derivatives to f. To justify this first use
smooth radial tests off the axis and truncate f at
height ±N, cutting off smoothly by ±2N with first
and second derivatives of the cutoff O(1/N) and
O(1/N²). The omitted integrals vanish by boundedness
and integrability of f,f′,f″. The radial equation
holds weakly with continuous right side by dominated
convergence. Integrating the equation for (ρW′)′ on
compact subintervals gives classical derivatives.
Also W is bounded and ∫₀¹ ρ|W′|² dρ is finite by
Cauchy–Schwarz applied to the averaged radial
derivative, using the finite gradient integral.

Compare W to

    p_±(ρ)=ρ^l exp(±cρ²),     c=K/[2(l+1)].

For KR²≤1 and 0<ρ≤R,

    L_l p_± / p_± = ±2K+4c²ρ²,

at least K for the plus sign and at most −K for
the minus sign. Integrate

    [ρ(W′p−W p′)]′ = ρp [L_l W−W L_l p/p].

The expression in brackets on the left tends
to zero along a sequence approaching the axis.
Indeed ρW′→0 on such a sequence by the weighted
gradient integral, and ρp′→0. Thus W/p₊ decreases
and W/p₋ increases, allowing equality. It follows
that for 0<r<s≤R,

    |log(W(s)/W(r))−l log(s/r)| ≤ c(s²−r²).              (1)

In particular W(ρ)/ρ^l has a positive finite limit
at the axis, by the Cauchy criterion for its log.
This identifies l even without knowing K if exact
data are available down to arbitrarily small radii.

For **KR²≤1/2**, pair any r≤R/2 with 2r. The
ratio W(2r)/W(r) is within a factor exp(3/16)
of 2^l. The same holds for the ratio of averages
of W(2r) and W(r) with any common probability
weight on 0<r≤R/2, by integration of the two
inequalities. With relative errors at most 5%
on each average the total factor is bounded by

    exp(3/16) · 21/19 < (16/13) · 21/19 < √2.

Here exp(x)≤1/(1−x) for 0≤x<1 by the series.
Round the base-two log of the measured ratio to
the nearest integer. This recovers l. The required
radius depends on K. Relative precision can require
very small absolute errors when l is large.

### At a single height for smooth fields

Assume now V is smooth. For fixed z, rotation
by angle θ multiplies V by exp(imθ). In the
Taylor expansion in horizontal coordinates,
monomials in x+iy and x−iy therefore have
exponents differing by m, by comparing each
homogeneous degree under all rotations. Along
the positive x-axis remove the constant phase.
Then

    A(ρ,z)=ρ^l [a(z)+b(z)ρ²+O(ρ⁴)].

The quotient D=A/ρ^l extends to a twice
continuously differentiable function of a vector
of dimension 2l+2 with length ρ, and z. Indeed
the Taylor remainder estimate holds locally
after up to two derivatives in z and up to two
in ρ, losing one power per radial derivative.
The displayed constant and quadratic terms are
smooth in the vector and the remainder derivatives
through order two tend to zero.

In these 2l+3 variables |ΔD|≤K D by the radial
equation off the axis and continuity. D≥0. If
D vanished at an axis point, the spherical
average h centered there would satisfy

    (s^(n−1)h′)′ ≤ K s^(n−1)h,      n=2l+3,
    h(0)=0,      h′(0)=0,

by the divergence theorem. Integrating twice
gives max h≤[K s²/(2n)] max h on [0,s]. For
small s this contradicts positivity off the axis.
Thus a(z)>0 at each height, proving the claimed
order.

## Use two bands away from the axis

For a nonnegative nonzero radial weight w with
compact support in 0<ρ<∞, set P=w(ρ)f(z). Use
continuous first derivatives and piecewise smooth
second derivatives for w. For each band form three
readings, all divided by M=∫P d³x,

    q = ∫ A P / M,        s = ∫ A P / (ρ² M),
    h = ∫ A [ΔP + (g(1−B)−1−16A²)P] / M.

Integrate the real equation against P. Transfer
the derivatives to P, truncating in height as
before. This gives

    h = m² s − ω² q.                                      (2)

Take a second band at strictly larger radii.
For each let T=s/q, Y=h/q. Then T₁>T₂ because
these are weighted means of 1/ρ². Hence

    m² = (Y₁−Y₂)/(T₁−T₂),     ω²=m² T₁−Y₁.

The two regions need resolved brightness. The
integrals include nonlinear functions of that
brightness. There are no derivatives of the data.

## Exact profiles for testing both methods

Use all signed integers m from −15 through 15.
Put l=|m|, p=l+1, g=9/2, ω=3/4 and

    y=(ρ/32)²,     H=(ρ/16)^l/(1+y)^p,
    A=H f/8,       V=A exp(imφ),
    G=4p(y−p)/[32²(1+y)²],
    F=−G−f″/f,     B=1+(ω²−1−16A²−F)/g.

Direct differentiation gives L_l H=G H. The
phase times ρ^l is a power of the first Cartesian
coordinate plus or minus i times the second.
Thus V is smooth at the axis and solves the v
equation everywhere. The rational factors decay
at least as fast as ρ^(−l−2) horizontally at
large radius and z^(−2) vertically, giving finite
mass and gradient integrals. We prescribe B,
without imposing the u equation on these controls.

The inequality ρ/16≤1+y gives 0≤A≤1/8. Since
|y−p|≤p(1+y) and p≤16, we have |G|≤1. Therefore
|F|≤3 and 0≤B≤2, with a positive lower bound
for B. Use K=5 in (1). The amplitude projection
is W=H/16 by ∫ f² dz=π/2 from z=tan θ.

### How small are the signals?

Use uniform radial averaging over [1/16,1/8]
and [1/8,1/4]. Thus R=1/4 works in the two
aperture comparison. For a band [a,b], put

    J = (b^(l+1)−a^(l+1)) / [16^(l+1) (l+1) (b−a)].

Bound the average of W from below by
J/(1+(b/32)²)^p and above by J/(1+(a/32)²)^p.
Use the resulting intervals to test the ratio
rule with two kinds of errors, separately.

* With independent relative errors up to 5%
  on the two averages, predict success for every m.
* With independent absolute errors up to ε=10⁻⁸
  on the two averages, predict guaranteed success
  only for l≤2. At l=3 predict that adding ε
  to the inner reading and subtracting ε from
  the outer makes the rule fail. For l≥4 predict
  both apertures could read zero. In fact check
  even the largest pointwise amplitude there is
  below ε for l≥4, using A≤(1/64)^l/8.

For success require positive readings throughout
their enlarged intervals and squared ratio strictly
between 4^l/2 and 2·4^l, using the lowest possible
numerator with highest denominator and conversely.
For the l=3 failure require the upper possible
squared ratio after the specified shifts below
4^l/2 and the shifted readings positive.

### Can the outer bands tolerate this absolute error?

For centers c=26,38 use |ρ−c|≤2 and

    b=(1−((ρ−c)/2)²)²,      C=ρ²(1+y)^18,     w=C b,

with w zero outside. The supports lie in [24,28]
and [36,40]. Test pointwise errors up to ε on A
and B separately. Clip to the known ranges
[0,1/8] and [0,2] before using (2). The derivative
of A[g(1−B)−1−16A²] in A has magnitude at most
5.5+48/64, and in B at most 9/16. Their sum
is below 7.

Throughout the bands,

    |C′/C| ≤ 2/24+18/32 < 2/3,
    |C″/C| ≤ (2/3)²+2/24²+36/32² < 1/2,
    |b′|≤2,    |b″|≤2.

The first two follow by differentiating log C.
Consequently |w″+w′/ρ|≤6C. Require the exact
polynomial integrals to verify

    ∫ ρ C dρ < 4 ∫ ρ w dρ

on each band. With |f″|≤2f, this gives
∫|ΔP|≤26M. We therefore have the following
absolute error allowances on the normalized
readings in **each** band,

    |Δq|≤ε,       |Δs|≤ε/24²,       |Δh|≤33ε.               (3)

Here Δ on a reading means its measurement error.
To see the stability, put λ=m² and number the
bands from inside to outside. Let hats denote
the measured readings and the resulting estimate.
Provided both measured q values are positive,
the nonnegative measured amplitude gives

    T̂₁−T̂₂ ≥ d₀=1/28²−1/36².

At the true λ the residual in the measured
equation (2) is at most (33+ω²+λ/24²) ε in
each band. Subtracting after division by the
respective measured q gives

    |λ̂−λ| ≤ (33+ω²+λ/24²) ε (1/q̂₁+1/q̂₂) / d₀.

For these profiles q≥(24/25)^15/41>1/100
since (ρ/16)/(1+y)≥24/25 and 1+y≤41/16
on both bands. Thus even replacing the first
factor by 35 the bound is below 1/2. Rounding
to a whole number gives the true m². No rounding
of ω² is needed.

In addition test the **entire independent box**
(3), including corners that might not be attainable
by actual pixel noise. Predict every estimate has
positive q values, positive denominator and absolute
error below 1/2 in λ. Check the 64 corners by exact
arithmetic. Indeed for positive q values and
positive s₁q₂−s₂q₁ the two strict comparisons
against λ±1/2 reduce to positivity of polynomials
affine in each reading separately, so these tests
suffice throughout. As a control predict that
increasing the box size a hundredfold permits
an error above 1/2 for every m by changing h₁
upward and h₂ downward by 3300ε alone. This
last test concerns independent readings only.

## Checks before scoring

Use standard Python integers and fractions. Require
the profile identities, ranges and numerical margins
used above, including the exponential comparison
via its rational upper bound. For the radial identity
with H proportional to ρ^l(1+y)^(−p), check both
coefficients of the numerator of L_l H/H after
clearing 32²(1+y)². Check f″ and the bounds on
f″/f. Use the power difference in the aperture
formula in the driver and a geometric sum in
the checker.

For the outer tests let N=∫ρ w dρ on the band.
After height integration use

    q = ∫ ρ H w dρ / (16N),     s = ∫ H w dρ/ρ / (16N),
    h = ∫ H [(ρ w′)′−ρ(G+9/16)w] dρ / (16N).

In h the f″ term in ΔP cancels the corresponding
part of F. All integrands here are polynomials
of degree at most 43. The factor ρ² in C removes
the division in s. At least 16 powers of 1+y in
w survive two derivatives or multiplication by G.
Use polynomial products and antiderivatives in the
driver and interpolation at equally spaced rational
points with exact integration in the checker.
Independently verify both equations (2), recovery
of m² and ω², the 64 corners and the enlarged-box
failure control.

Write two tables of 31 rows each in increasing
order of signed m, saving exact fractions and
0 or 1 for test outcomes. Check every field and
row count independently. Require identical readings
for opposite signs.

* In `apertures.csv` save m, the two pairs of lower
  and upper bounds on the clean averages, success
  for relative and absolute tests separately and
  whether both clean upper bounds are at most ε.
* In `bands.csv` save m, the two triples q,s,h,
  whether all corners passed and whether the
  enlarged-box shifts gave error above 1/2.

Report missed forecasts separately. A disagreement
or unresolved comparison leaves the affected result
open. No release, measured profile or simulation of
the full coupled equations is used for these checks.
