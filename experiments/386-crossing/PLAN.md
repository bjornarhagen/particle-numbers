# 386 · An exact critical shape

[382](../382-transition/) gives one number
R per cell. Alternation is fastest on every
closing even ring exactly when R≤0. The
linear growth gap on long rings changes
from order 1/m² to order 1/m⁴ at R=0.
Is there just one such transition?

## Predictions

* At fixed phase advance Φ>π per cell,
  predict a **unique shape with R=0**,
  apart from shifts and rotations. The
  crossing is transverse. We will give an
  algebraic test for its two sides.
* Give a single integral to recover the
  value of R everywhere on the branch.
  We leave open whether R varies monotonically
  away from zero. A particular even ring
  size m can switch winner at R=4 sin²(π/m),
  which is a different level.
* For Φ=2π predict that the critical cell
  has length between 1.58 and 1.60 laps
  of length 2π. Give bounds also for
  2,…,16 whole turns in one cell.

Use the smooth positive-current stationary
waves with positive nonconstant length of
[376](../376-periods/). As before use only
closed rings to speak of actual winners in
the linear damped wave. The scalar equation
and R make sense on an individual cell too.
These calculations leave nonlinear slips
and subsequent turn counts open.

## Normalize the stationary roots

Use A₀,B₀,C₀ for the three roots of 376,
H₀=(A₀+C₀)/2 and −y₀ for the alternating
spatial eigenvalue −y_B. Define

    l=(3H₀+y₀)/3,     (A,B,C)=(A₀,B₀,C₀)/l,
    H=H₀/l,    y=y₀/l,    c=1/l=(A+B+C)/2.

Divide the stationary field and its
alternating eigenfield by √l and multiply
the spatial coordinate by √l. From here
on Q,P and primes use these normalized
units. The scalar equation of 382 is
rescaled as well. Its transfer matrix on
value and derivative changes by conjugacy
with a constant diagonal matrix, so R is
unchanged.

From [376's eigenvalue identity](../376-periods/PLAN.md#the-two-columns-for-every-root)

    3H+y=3,     H−y=AC=D,     u=1−D>0,
    A+C=(3+D)/2,             y=3u/4.

Since A<H<1 write

    q=1−A,      a=q/(1+q),     C=1+a,
    u=2q²/(1+q),        B=1+b,        −q<b<a.

Here 0<q<1. The formula for C follows by
solving 2(A+C)=3+AC. Define

    ρ=|Q|²,      x=1−ρ,      −b≤x≤q,
    x′²=P₀(x)=−2(x+b)(x−q)(x+a)
               =−2x³+(u−2b)x²+u B x+u b.                  (1)

Then x″ is half the derivative of P₀ in x,
including the turns by continuity. Let
θ=arg Q, j=ρ θ′ and p=j/B, so 2Bp²=D.
The stationary and alternating equations are

    Q″=(ρ−c)Q,
    P″=(ρ−c+y)P+2(Q·P)Q.

In the formulas for P of [379](../379-fastest/PLAN.md#start-with-the-alternating-direction)
the two coefficients p and r now coincide
since 3H+y=3. Equivalently the original p
was √l times our p and the original r was
our p divided by √l. Consequently

    (Q·P)²=(B−ρ)p²x²,
    W=4B |P|²=−2D x²+2B u x+B u.                           (2)

Expand the squared length in 379 to obtain
the last expression. Throughout the cell
W>0 since P never vanishes.

## A polynomial identity for the scalar test

Write φ=arg P and h=|P|. The normalized
[scalar operator of 382](../382-transition/PLAN.md#one-cell-and-all-possible-angles)
is

    L=−∂²+V,      V=3ρ−c+y−2(Q·P)²/h²−3φ′².

Use h″/h=φ′²+ρ−c+y+2(Q·P)²/h² and
|P′|²=h′²+h²φ′². Substituting e/√W into
L gives

    −W√W L(e/√W) = W e″−W′e′+J e,
    J/W = 2|P′|²/h²−4ρ+2c−2y.

Taking the second derivative of (2) and
using the equation for P removes |P′|².
With (1) this gives

    S=(2+u)B−2D,
    J=W″−(6ρ−4c+4y)W−8D(x+b)x²
     =S[2x²−u(2−B)].                                        (3)

Already at S=0 we see a positive periodic
solution of Lψ=0, namely 1/√W. To decide
the sign throughout the family, the bracket
in (3) presents a problem. It takes opposite
signs at the two ends of the range of x.

### A cubic with a constant remainder

Take

    F=S[2x³+(2b+3u)x²+3Bu x]+3B²u²,
    Δ=3 S u [3u(B+2)−2b²].

Then

    W(F′)²−2W F F″+2W′ F F′−4J F² = Δ W³.                  (4)

All entries are polynomials after using
F′²=F_x² P₀, F″=F_xx P₀+F_x (P₀)_x/2
and W′F′=W_x F_x P₀. Here subscripts
denote differentiation in x. Check (4)
by direct expansion as specified below.
One way to look for F is to differentiate
the left side divided by W³ and remove
the common factor involving F. This gives
a linear third order equation. The cubic
above only needs verification in (4).

We have b²<q²<u, so Δ has the sign of S.
For **S≥0** we have, identically,

    F = 2S x²(x+b)+3S u x(x+B)+3 B²u².

Since 2x+B≥1−b>0 and x≥−b, we have
x(x+B)≥−b. Thus

    F ≥ 3u(B²u−Sb) = 6u(a−b)(q+b) > 0.

For **S<0** a zero of F is impossible by
(4), whose right side would be negative
while its left side was nonnegative. For
each fixed q the value

    B_c=2D/(2+u)=(1−q)(1+2q)/(1+q+q²)

lies strictly between A and C. Indeed
B_c/A>1 since q>q², and B_c<1<C. Vary
B continuously from B_c down to B at fixed
q. At x=q the value of F starts positive
and cannot vanish. Now vary x through the
cell. This proves F>0 over the whole
range including both turns. This argument
does not require closure along the variation
in B. Every interior choice gives a cell
by the stationary construction of 382.

Consequently ψ=√(F/W) is a smooth positive
periodic function. Substituting e=√F into
(3) and using (4) gives

    Lψ/ψ = Δ W²/(4 F²).                                     (5)

## Exactly one transition

Integrating by parts for periodic b₀ gives

    ∫ (|b₀′|²+V|b₀|²)
      = ∫ ψ² |(b₀/ψ)′|² + ∫ (Lψ/ψ)|b₀|².

Thus for S>0 the lowest periodic scalar
eigenvalue is positive. For S=0 its kernel
is spanned by ψ. For S<0 the test ψ gives
a negative value. This proves the sign of
the lowest eigenvalue, using only (5).

### A quadrature for R

Let s be the normalized spatial coordinate,
T₀ the normalized period and

    τ(s)=∫₀ˢ W/F,           I=τ(T₀).

Write b₀(s)=ψ(s) v(τ(s)). Because
τ′=ψ⁻², the first derivative term drops
out and L b₀=0 reduces to

    d²v/dτ² = (Δ/4) v.

The map of values and derivatives to
b₀,b₀′ has the same invertible matrix at
both ends by periodicity of ψ,ψ′. Therefore
the transfer trace is unchanged. With R
equal to two minus the trace we get

    R=2−2 cosh(√Δ I/2)      for Δ>0,
    R=0                    for Δ=0,
    R=2−2 cos(√(−Δ) I/2)    for Δ<0.                        (6)

For Δ<0 on a closing wave, √(−Δ) I/2<π.
Indeed the same integration by parts holds
for b₀ with endpoint factor −1. The form
is strictly positive there by [382](../382-transition/PLAN.md#exclude-hidden-faster-branches).
In τ the form is ∫ (|v_τ|²+Δ|v|²/4) dτ.
Use v=exp(iπτ/I) to get the bound. For
nonclosing waves the weak bound ≤π follows
by continuity, since closing cells are dense
as shown below. In both cases the angle is
positive and R>0. Thus R always has the
opposite sign to S when S≠0.

### Fix the phase advance

Use the shape parameters of [382](../382-transition/PLAN.md#a-continuous-family-of-one-turn-cells),
writing d for the parameter called a there,

    d=A/(C−A)=(1−q²)/(q(2+q)),    t=(B−A)/(C−A).

We have 0<t<1 and d decreases with strictly
negative derivative from infinity to zero
as q increases from zero to one. As in 382

    Φ=2√(d+1) ∫₀^(π/2) [1−d t sin²v/(d+t cos²v)]^(−1/2) dv.

Both partial derivatives in d,t are positive.
Differentiate on the compact interval for
interior parameters. For each fixed t, Φ
ranges from π to infinity. Thus cells with
Φ/(2π) rational are dense. All quantities
in (6) are continuous there and throughout
the interior. Indeed in (1) set
x=q−(q+b) sin²v with v from 0 to π to write

    ds/dv=√(2/(C−A))/√(1−t sin²v).

The positive denominators and a compact
interval also give smooth dependence of I
on any interior parameters. This avoids
singular integration at both turns.

For any fixed Φ>π, q(t) has strictly positive
derivative by implicit differentiation.
The zero S=0 occurs precisely at

    t_c(q)=(B_c−A)/(C−A)
          =(1−q)²(1+q)/[(1+q+q²)(2+q)].                    (7)

This decreases from 1/2 to 0 with negative
derivative since the numerator decreases
and denominator increases. Substitution of
d(q) and t_c(q) into Φ therefore gives a
strictly decreasing function of q, with
limits infinity and π. For the second limit
use t_c→0 in the integrand. This proves
existence and uniqueness of the critical
shape for each phase advance. The roots
also fix the scale since their unnormalized
sum is two. The stationary equation then
fixes the wave up to shifts and rotation.

On the fixed-Φ curve

    S=(2+u)(C−A)[t−t_c(q(t))].

It is negative before the crossing and
positive after it. At the zero the bracket
has derivative 1−t_c′ q′>0. Hence S and Δ
have positive derivative in t there. From
either side of (6),

    R=−Δ I²/4+O(Δ²).

Since I remains finite and strictly positive,
the derivative of R at the crossing is
strictly negative. We do not differentiate
the vanishing square root at zero.

## One or many turns per cell

Set Φ=2πn for positive integer n. Let q_n
be the critical q and t_n=t_c(q_n).
Use d=d(q_n), t=t_n and

    r=t/d=q_n(1−q_n)/(1+q_n+q_n²).

With X=sin²v, use brackets for averaging
uniformly over 0≤v≤π/2. Define

    K(t)=⟨(1−tX)^(−1/2)⟩,
    P(t,r)=⟨(1−tX)^(−1/2)/(1+rX)⟩.

Here P(t,r) is an integral, separate from
the earlier eigenfield. The original phase
integral of 382 before its tangent change
and the original cell length T_n give

    2n = √((d+1)(1+r)) P(t,r),
    T_n/(2πn) = √(3d+t+1) K(t)/(2n).                        (8)

Indeed the difference of the outside
unnormalized roots is 2/(3d+t+1), since
the three sum to two.

As n→∞ we have q_n→0, t_n→1/2, r→0.
The integrands are uniformly bounded, so
both averages tend to K_*=K(1/2). Since
qd(q)→1/2 and t_c′(0)=−5/4, (8) gives

    4n² q_n → K_*²/2,
    4n² (1/2−t_n) → 5K_*²/8,
    T_n/(2πn) → √3.                                         (9)

### Two ways to enclose the integrals

Write c_j=binomial(2j,j)/4^j. These are
the coefficients of (1−X)^(−1/2) by the
binomial series, and also ⟨X^j⟩ by integration
by parts. For K sum c_j² t^j. For P use

    f₀=1,    f_j=c_j t^j−r f_(j−1) for j≥1,
    P=Σ c_j f_j.

Indeed multiply the series for the integrand
by 1+rX and compare coefficients. On (7)
we have 0<t≤1/2, 0≤r≤1/4. Thus the omitted
tail starting at k in either sum is bounded
in absolute value by

    Σ_(j≥k) (j+1)2^(−j) = 2(k+2)2^(−k),

using the geometric convolution for f_j.

As an independent route, use the tangent
change of 382. Put

    α=r/(1+r),      β=(r+t)/(1+r),
    G(X)=√((1−αX)/(1−βX)).

Then Φ/π=√(d+1) ⟨G⟩. For K use α=0, β=t
in ⟨G⟩. In both cases 0≤α≤β≤2/3. Expand
G in powers of X with coefficients g_j.
The identity

    (1−αX)(1−βX)G′=(β−α)G/2

gives g₀=1, g₁=(β−α)/2 and

    (j+1)g_(j+1)=[j(α+β)+(β−α)/2]g_j
                      −(j−1)αβ g_(j−1)    for j≥1.

All g_j are nonnegative since G′ is
(β−α)/2 times the product of powers
(1−αX)^(−1/2) and (1−βX)^(−3/2).
Also g_j≤c_j β^j because all nonconstant
coefficients of √(1−αX) are nonpositive.
Thus ⟨G⟩=Σ c_j g_j with omitted tail from
k at most 3(2/3)^k.

## Checks and challenges before scoring

Use standard Python integers and fractions.
No pilots or input tables. Compare all
fields in order, including row counts.
Retain every miss including equality on
a strict forecast. Unresolved comparisons
or disagreements leave the affected result
open. The operator comparison, continuation,
derivatives and limits require proof review.

### Polynomial checks

Check the following by coefficients in the
driver. For (1) and the formula for W use
A+C=2−u/2, AC=1−u and expand in x,b,u.
For W use 4B times the formula of 379 with
2Bp²=D. Check J in (3) by substitution
with 4c−4y=2B+4D. Check the full polynomial
(4), including every power of x. Also check
the factorization in the positivity argument
for F, the critical B and (7), the expression
for r and t_c′(0) by substitution with q,
clearing denominators. The checker can use
an integer grid with at least ten distinct
values per independent variable, since the
degrees are at most nine in each variable.
Use positive q for the cleared expressions.
These are algebraic checks, so grid values
need not be physical parameters.

### Critical values and limits

Find q_n on (0,1) by bisection, using the
strictly decreasing phase at t=t_c(q).
For each interior trial q compare the
squared right side of the phase equation
to 4n² with outward bounds. The driver
uses P and the checker uses G. For a final
bracket of q use the proved monotonicity
of d and t_c for their endpoints. Bound K
at the two endpoints of t using its
increasing series in t or the integral.
Use integer square roots in the driver,
and bisection for square roots in the
checker. Use at least 128 fractional bits
of working precision, with outward rounding
when limiting denominators. Refine the
series and brackets until every comparison
and output rounding is determined.

Save each quantity as two integers in
trillionths, rounded outward. Require
positive ordered bounds. Use the stored
bounds for the following comparisons. Check
adjacent output grid points in the checker.

* In `roots.csv` give one row for K_* and
  the three limits in (9) in order. Predict
  the limit of 4n² q_n between .696 and .697.
* In `levels.csv` save 16 rows by n from
  one through 16, giving n then bounds on
  q_n, t_n, 4n² q_n, 4n² (1/2−t_n) and
  T_n/(2πn). Require q_n<1 and t_n<1/2,
  with q_n strictly decreasing and t_n
  strictly increasing.
* For one turn predict 1/6<q₁<1/5,
  .28<t₁<.32 and 1.58<T₁/(2π)<1.60.
  Predict that on these 16 rows 4n² q_n
  decreases strictly toward its limit from
  above. Predict that 4n² (1/2−t_n) and
  T_n/(2πn) increase strictly toward their
  limits from below. At n=16 predict all
  three scaled values within .001 of
  their respective limits. The monotonicity
  forecasts concern only the tested rows.
