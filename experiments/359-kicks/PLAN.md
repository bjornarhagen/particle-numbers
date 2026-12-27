# 359 · Opposite kicks at the same dip

[355](../355-dip/) gives a rule for the final
winding below an energy E*. Can a camera use
the same rule just a little above E* if it
also knows the speed at every point?

## Predictions

Take the stationary one-turn dip Q of 355 with
positive winding on the ring of length L=8π.
Use coordinates −4π≤x≤4π. Put its minimum at
zero, turn its phase so Q(0)=a>0, and write

    r=|Q|,    ρ=r²,    A=a²,    e=Q/r.

Use the continuous equation and energy in 355,

    u_tt + γu_t = u_xx + (1−|u|²)u,     γ>0,
    E = ∫ [ (|u_t|²+|u_x|²)/2 + (1−|u|²)²/4 ] dx.

All norms use integrals without dividing by L.
Complex fields are pairs of real components.
Take d=2⁻¹⁴ and the following unit L² velocity,

    K(x) = 1_{|x|≤d} e(x) / √(2d).

Start at the **same field Q**, with velocities
+εK and −εK, where ε>0. Predict different
outcomes for every sufficiently small ε, for
each fixed damping γ.

| Direction | Final winding | Must the field hit zero? |
| --- | ---: | --- |
| Outward | +1 | No, it stays away from zero |
| Inward | 0 | Yes |

Both start with winding +1 and energy E*+ε²/2.
The whole initial field, pointwise speed, local
energy density and power at every frequency of
the initial velocity agree. Both initial momenta

    ∫ iQ · u_t dx,      ∫ Q′ · u_t dx

vanish. The first integrand is zero and the
second is proportional to r′ on a symmetric
interval about the minimum. The signed radial
velocities do differ.

* Predict the same final counts even with
  u_t(0)=±ε(K+h) for **any** ‖h‖₂≤2⁻¹⁶.
  These errors can differ for the two launches.
  The initial agreements and zero momenta above
  refer to the unperturbed pair.
* At γ=1/2 and 0<ε≤2⁻¹⁰²⁴ predict the two
  outcomes are decided by time **128**. Both
  energies are then strictly below E*−2⁴⁰ε².
  The shortest arrow is longer than a+2¹⁴ε
  in the outward case and shorter than a−2¹⁴ε
  in the inward case. Neither wave has hit
  zero by that time.
* For every γ>0 predict the first zero of
  the inward wave takes arbitrarily long as
  ε decreases to zero. In particular it takes
  longer than log(1/(64ε)) for small ε, with
  natural logarithm.

All conclusions concern the continuum equation.
We use the exact dip and E* of 355, without
rounding them to numerical estimates. The
finite challenges below test constants and
the range of the bounds. No pilots or input
tables.

## There is exactly one negative direction

Write V for the energy with zero velocity. Its
second variation at Q is the quadratic form

    m(w)=∫ (|w′|² + w · H w),     H=(ρ−1)Id+2Q⊗Q.

The eigenvalues of H are ρ−1 and 3ρ−1, both
in [−1,2]. The following facts are from the
[dip construction](../355-dip/PLAN.md#which-stationary-waves-can-cost-at-most-125).
We have .19<a<.21. The minimum of r is unique
and nondegenerate. The squared radius ρ is
even and increases on [0,L/2] to B, with

    (ρ′)²=2(ρ−A)(B−ρ)(C−ρ),
    .89<B≤1,    C=2−A−B>B,    j=√(ABC/2),

where the phase derivative is j/ρ. In particular
BC≤(1−A/2)²≤1.

### Pin the shortest arrow

The real linear condition Re w(0)=0 gives
m(w)≥0. To see this first take smooth periodic w.
The minimum of |Q+s w| stays near zero in x
by uniqueness. It is a smooth function of s
for s near zero by the simple critical point
and the implicit function theorem. Its derivative
at zero is Re w(0), so its value is a+O(s²).
Scale Q+s w by a divided by that minimum.
This changes the curve by O(s²) in H¹, keeps
winding one, and gives minimum a exactly.
The [neck inequality](../355-dip/PLAN.md#why-a-neck-of-exactly-this-radius-matters)
gives V≥E* along this curve. Since V′(Q)=0,
its second order term is s²m(w)/2. Approximate
any H¹ variation by smooth ones and subtract
the real value at zero to keep the constraint.
Point evaluation is continuous in H¹. This
proves the assertion, excluding a two-dimensional
space on which m is strictly negative away from
the origin.

### A trial field with strictly negative energy change

Write y=Re Q. We claim

    ρ+2y² ≤ 3A+x²/2.

For x≥0 differentiation gives

    (√(ρ−A))′ = √((B−ρ)(C−ρ)/2) ≤ 1/√2

on the open half ring. Thus ρ≤A+x²/2.
The equation y″=−(1−ρ)y, y(0)=a, y′(0)=0
makes y even. For positive x the derivative
of y′²+(1−ρ)y² is −ρ′y²≤0. Hence |y′|≤a.
Until the first zero y is concave and at most
a. There is no zero before π/2, as seen from

    y(x)=a cos x + ∫₀ˣ sin(x−s) ρ(s)y(s) ds.

From the first zero through √6 the slope bound
gives |y|≤a since √6−π/2<1. For |x|≥√6 use
ρ+2y²≤3. This proves the claim.

Use the real trial w=exp(−x²/(2√2)) on the
chosen interval. The endpoint values match,
as required in H¹. Since w′=−xw/√2, integrating
(xw²)′ gives

    ∫ (w′²+x²w²/2) = ∫ x²w²
                     = (∫ w²−L w(L/2)²)/√2.

Thus m(w)/‖w‖₂² < −1+3A+1/√2 < −.16.

Minimize m at unit L² norm. A minimizing
sequence is bounded in H¹ and has a weak H¹
and strong L² subsequential limit. The derivative
term is weakly lower semicontinuous, giving a
minimizer p with

    −p″+H p=−σ²p,     ‖p‖₂=1,      .4<σ≤1.

The equation follows by taking variations and
gives smoothness. On the L² orthogonal complement
of p, m is nonnegative. A negative value there
would give a negative two-dimensional space
since the cross term vanishes. Thus the negative
eigenvalue is simple.

### How much of the kick acts in this direction?

Choose the sign of p to make p₀=Re p(0)>0,
possible by the pinned inequality. Apply that
inequality to p−p₀ with p₀ a real constant.
The eigenvalue equation and H≤2 Id give

    0 ≤ m(p−p₀) ≤ −σ²+2p₀σ²√L+2L p₀²,
    p₀ > σ/(4√L) > 1/60.

Indeed at or below the proposed lower bound
the positive terms sum to at most 5σ²/8.
Also ‖p′‖₂≤1 from m(p). We use

    ‖w‖∞² ≤ ‖w‖₂²/L + ‖w‖₂ ‖w′‖₂.                       (1)

Integrate the variation of |w|² along both
arcs from a minimum to a maximum and use
Cauchy–Schwarz. Hence ‖p‖∞<2. Since
|e′|=j/ρ≤1/(√2 a)<4, on |x|≤d we have

    e(x)·p(x) > 1/60−√d−8d > 1/128.                       (2)

Here |p(x)−p(0)|≤√d by Cauchy–Schwarz.
In particular ⟨K,p⟩>√(2d)/128>2⁻¹⁴ and

    c=⟨K+h,p⟩>2⁻¹⁵,         ‖K+h‖₂≤2.

Away from this interval r−a>d²/8=2⁻³¹.
Indeed on [0,d] we have ρ≤A+d²/2<.06, so
the derivative of √(ρ−A) is greater than
1/2. Use ρ(d)−A>d²/4, r+a≤2 and monotonicity.

## The two kicks at a fixed time

Let z be the linear response to the positive
velocity K+h at Q, with zero initial displacement,

    z_tt+γz_t−z_xx+H z=0,     q(z)=‖z_t‖₂²+m(z).

The equation preserves the splitting along p
and its L² orthogonal complement. Write

    λ=(√(γ²+4σ²)−γ)/2,     μ=γ+λ,
    b(t)=(exp(λt)−exp(−μt))/(λ+μ),
    z=c b p+Y,     ⟨Y,p⟩=⟨Y_t,p⟩=0.

In fact b solves b″+γb′−σ²b=0 with b(0)=0,
b′(0)=1. By integration by parts

    q(Y)′=−2γ ‖Y_t‖₂²,    0≤q(Y)≤4.

Thus ‖Y_t‖₂≤2, ‖Y‖₂≤2t and ‖Y_x‖₂²≤4+4t².
By (1) this implies ‖Y‖∞≤4t at t≥1. Since
b′=λb+exp(−μt) and λ≤1, we also get

    q(z) = q(Y) + c²(b′²−σ²b²)
         ≤ 4 + c²(−γλ b² + 2b + 1).                       (3)

### Bound the nonlinear remainder

Use W(w)²=‖w_t‖₂²+‖w_x‖₂²+‖w‖₂². By (1)
we have ‖w‖∞≤W(w). Write the left side of
the linear equation above as D w. If D w=f,
then

    (W²/2)′ = −γ ‖w_t‖₂² + ⟨w_t,(Id−H)w+f⟩
              ≤ W²+W ‖f‖₂.

Here the pointwise operator norm of Id−H is
at most two. Thus

    W(w)(t) ≤ exp(t) W(w)(0) + ∫₀ᵗ exp(t−s) ‖f(s)‖₂ ds.

One can smooth the norm at zero by adding
a positive constant inside the square root
and then taking it down to zero. These linear
energy identities and estimates apply in H¹×L².
Indeed the mass-one solution formula and local
contraction argument of [355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier)
apply also to the bounded coefficient Id−H and
continuous L² forcing. Approximation by smooth
data and forcing gives the integrated identities
by continuity in those norms.

For w=u−Q we have

    D w=−2(Q·w)w−|w|² Q−|w|² w.

Its L² norm is at most 4W(w)² while W(w)≤1.
For either sign, throughout ε exp(t)≤1/64,

    W(z)≤2 exp(t),       W(w)≤4ε exp(t),
    W(w∓εz)≤64ε² exp(2t).                                (4)

Indeed assume the middle bound through time t.
The integral estimate with zero initial difference
gives the last bound since ∫₀ᵗ exp(s)ds<exp(t).
This improves the middle bound to 3ε exp(t),
closing it by continuity. For h=0 the same
argument using initial norm one gives 2 and
16 in place of 4 and 64 for these last two
estimates. The field stays within 1/16 of Q
throughout the interval in (4), keeping winding
+1. This gives the stated waiting time bound
whenever the final winding is zero.

The energy at a fixed T within this interval
satisfies

    |E(T)−E*−ε²q(z)(T)/2| ≤ 512 ε³ exp(3T).              (5)

In expanding at Q the linear terms vanish and
the terms above degree two are

    ∫ [(Q·w)|w|²+|w|⁴/4].

These cost at most (5/4) W(w)³. The bilinear
form for q has norm at most two relative to W,
so changing w to ±εz in q/2 costs at most
W(w∓εz)(W(w)+ε W(z)). This gives (5).

### The explicit time at damping 1/2

Here λ>.22 by λ(λ+1/2)=σ²>.16. Also
λ+μ<3 and log 2<.7 by the exponential series.
At T=128, exp(λT)>2⁴⁰, hence b>2³⁸ and
c b>2²³. Thus (3) gives

    q(z) < 4−(c b)²/10 < −2⁴².

Take ε≤2⁻¹⁰²⁴. The bound exp(T)<2²⁵⁶
gives ε exp(T)<1/64 and 512 ε exp(3T)<1.
Equation (5) proves E(T)<E*−2⁴⁰ε².

On |x|≤d, equations (2) and (4) give for
the signed radial change

    ±e·w ≥ ε(c b/128−4T−64ε exp(2T)) > 2¹⁵ε.            (6)

For the positive kick, |Q+w|≥r+e·w there.
Outside this interval we have r−a>2⁻³¹
and 4ε exp(T)+2¹⁴ε<2⁻³¹. Thus the minimum
is above a+2¹⁴ε. For the negative kick, use
the center only. There

    |Q+w|² < A − 2a · 2¹⁵ε + 16ε² exp(2T)
           < (a−2¹⁴ε)²,

with a−2¹⁴ε>0. This proves the two radius
statements. Both waves still have winding +1.
The [strict rule of 355](../355-dip/PLAN.md#reading-the-winding-below-the-threshold)
protects the positive kick forever and forces
the negative kick to finish with no turn.
Since the limiting wave in that case has unit
radius, a zero at a finite later time is
unavoidable.

### A sufficient time for any positive damping

Fix γ>0 and take any lower bound 0<l≤λ.
At an integer T≥1 take any lower bound 0<B₁≤b(T).
The following three strict comparisons suffice,

    γl B₁²/2 > 2B₁+1,                                     (7)
    γl (2⁻¹⁵B₁)²/2 > 12,                                  (8)
    2⁻¹⁵B₁/128 > 4T+2.                                    (9)

All hold eventually when B₁ grows exponentially
in T. They imply q(z)<−8 by (3), dividing (7)
by B₁² to see it still holds at any higher b.
Take 0<ε≤2^(−6T−40). Since exp(T)<2^(2T),

    ε exp(T)<1/64,            512ε exp(3T)<1,
    64ε exp(2T)<1,            4ε exp(T)<2⁻³¹.

Thus (5) gives E(T)<E*−3ε². The first bound
in (6) is now greater than ε. For the positive
kick this and the outer radius estimate give
minimum above a. For the negative kick the
squared radius at the center is below A since
16ε exp(2T)<1/4<2a. The same proof gives the
predicted final counts. For example take l equal
to the positive root of l(l+γ)=.16, and

    k=⌊10 l T/7⌋,       B₁=(2^k−1)/(γ+2).

This works at sufficiently large T since
log 2<.7, μ+λ≤γ+2 and exp(−μT)≤1.

The conclusion also holds for a smooth pair
of opposite kicks with zero initial momenta.
Replace the scalar factor in K by an even
smooth nonnegative cutoff in the same interval,
equal to the old factor except near the ends.
Normalize to unit L² norm after this change.
The new direction tends to K in L² as the
removed widths tend to zero, so the tolerance
for h applies. The radial and reflection
arguments for the two momenta persist.

## Finite challenges before scoring

Use standard Python with integers and fractions.
Independently test the numerical margins used
above, including the Gaussian bound, the pinned
direction and radial estimates, all coefficients
in (4) and (5), and the energy and two radius
comparisons at γ=1/2. For these checks take
.19≤a≤.21 and 25<L<26. The latter needs only
25/8<π<22/7. Use 1/√2<7072/10000 by squaring.
For log 2<.7 use the first five terms of
exp(.7), and for exp(1)<4 bound the factorials
by 2^(j−1) for j≥1.

### How narrow can the kick be in this proof?

Vary the half width of the unit kick only,
keeping the observation region in (2) fixed.
For s=4,…,50 put w=2⁻ˢ. Applying the first
estimate of (2) with this new width gives the
following lower bound on the projection before
allowing the velocity error,

    P(w)=√(2w)(1/60−√w−8w).

The estimate is allowed to be negative. After
allowing for h, it suffices to have
P(w)>3·2⁻¹⁶ for the proof with c>2⁻¹⁵.
Predict this passes **exactly at s=13,…,17**.
Also predict a unique largest lower bound at
s=14. Use unrounded comparisons. A failed bound
gives no counterexample to the winding prediction.

In `margins.csv` store s, ⌊2⁴⁰P(w)⌋ and the
pass indicator 0 or 1. The driver encloses
the square roots by integer square roots at
at least 128 fractional bits. The checker uses

    P(w)=√(2w)(1/60−8w)−w√2

and brackets roots independently by bisection.
Require strict bounds on both sides of each
floor and tighten as needed. Require the same
ordering for the maximizing comparison.

### How does the sufficient time vary with damping?

Take γ=2^j for j=−6,…,6. Use

    l=i/2²⁰ with i the largest integer for
    which l(l+γ)≤4/25.

Use k and B₁ from the formula above with this l.
For each damping search integer T=1,…,16384 in
increasing order. Take the first passing (7)–(9)
together. In `times.csv` keep j, i, T, k,
6T+40 and the three separate pass indicators
in order **at T−1**, with 1 for pass and 0 for
failure. At T=0 use the same formulas. If no
time passes, use T=k=−1 and exponent −1 and
the indicators at the last time tested.

Predict every damping tested gives a time.
Predict the times increase strictly in this
order, with T<112 for γ=1/2 and 12000<T<15000
for γ=64. These are times to decide the final
winding by the estimates, with an amplitude
restriction that depends on the time. They
are neither first loss times nor predictions
for any fixed larger kick.

The driver uses bisection in i and fractions
in (7)–(9). The checker verifies adjacent i
inequalities, then tests every earlier integer
time and the saved time by clearing denominators
in the three comparisons. Recheck every field
of both tables, in increasing s and j, and the
counts of 47 and 13 rows. Preserve missed
predictions. Any unresolved rounding or
disagreement leaves the affected result open.
The analytic inequalities require proof review.
