# 246 · Does the center actually split?

[241](../241-branch/) found a numerical change from one to three spacetime
zeros. Try to prove the **local** change, its direction and the loss of the
pair under a cosine perturbation for the continuous equation. Use x modulo
8π, θ=x/4 and

    u_tt + u_t/2 = u_xx + f(u),      f(u)=(1−|u|²)u,
    u(0,x)=1,     u_t(0,x)=i [2 sin θ + b sin(2θ) + c cos θ].

Write u=R+iI. The sign convention is J=R_t I_x−R_x I_t.

## Prior evidence and new tests

The grids in 241 suggested b★ near 1.1722992, time near 4.39213549 and
the signs and magnitudes below. They also missed four accuracy forecasts
at positive distances from this point. Those observations motivated the
center and the numerical targets. The integer methods and earlier bounds,
including the size of the growth multipliers in [213](../213-symmetry/),
informed the choice of precision and window. There was no new pilot on
this launch.

The new tests ask for *uniform enclosures* in b, a unique critical point
in a specified box, and derivative bounds at the true solution. No
positions, times or sampled counts from 241 can pass these tests. Include
two controls that hold time fixed. How much does this change the cubic
coefficient? How much does it change the slope response to b?

Take b₀ to be 1.1722992 rounded to the nearest multiple of 2⁻⁴⁰,
t₀=4.39213549, β=b−b₀, δ=2⁻²⁶ and r=2⁻²⁰. The proof box has |β|≤δ,
|t−t₀|≤r, x=c=0. Predict the following.

* For each b in the box there is just one axial zero T(b) in the time
  window, with v=R_t<0. The slope s(b)=I_x(T(b),0,b,0) is positive on
  the left b face and negative on the right. It decreases strictly.
* Its unique zero b★ lies in (1.17229919,1.17229921) with
  T(b★) in (4.39213543,4.39213555). Try for enclosure widths below
  10⁻¹⁰ in each. Widths and locations are separate tests.
* Use the following open targets for derivatives and scales at that zero.
  A magnitude miss need not lose the sign or the local result.

| Quantity | Definition | Target |
|---|---|---|
| v | R_t | (−.386,−.382) |
| T′ | −R_b/v | (−2.4,−2.3) |
| A | −I_xb−I_xt T′ | (.54,.57) |
| H | −R_xx/(2v) | (−.626,−.595) |
| B | I_xxx/6+H I_xt | (.0148,.0156) |
| D | I_c | (−.055,−.053) |
| X | √(A/B) | (5.95,6.16) |
| G | −H X² | (21.5,23.4) |
| C | −2AX/(3√3 D) | (23,25) |
| L | 2HXD/A | (.68,.75) |

For the controls predict (−I_xb−A)/A between .03 and .06 and
H I_xt/B between .41 and .44. Also predict that freezing time in both
derivatives gives a position coefficient √(−6I_xb/I_xxx) more than
1.30 times X. Retain both signed terms of each comparison.

## Follow the event through the box

Smooth dependence on b,c and position on short finite time intervals
follows from the wave integral as in [199](../199-imaginary/PLAN.md).
On a common bounded disk the cubic and its derivatives are bounded.
Parameter differentiation gives a linear wave with coefficient Df(u)
and sources made of lower derivatives. Subtraction of its solution from
the difference quotient leaves a source tending to zero. Iteration in
each fixed spatial norm gives all the finite derivatives needed below.
The equation supplies the time derivatives. The bounds below give a
common disk for c=0. Continuous dependence on the compact interval
extends this to sufficiently small c.

Reflection and uniqueness give u(t,−x,b,−c)=conj(u(t,x,b,c)). Hence at
x=c=0 the field is real, I_t=R_x=0. Enclose v strictly below zero
throughout the box. At t₀ use |R(t₀,0,b,0)|<r inf(−v) to certify the
two opposite time signs. The implicit function theorem gives T′ as
above and **−s′=A along that graph**. At β=0 bound

    Δ₀=T(b₀)−t₀ ∈ −R(t₀,0,b₀,0)/[v],
    s₀=s(b₀) ∈ I_x(t₀,0,b₀,0)+[I_xt] Δ₀,

where brackets enclose the indicated derivative throughout the box.
Require [A]>0 and the intervals s₀+δ[A], s₀−δ[A] respectively positive
and negative. The mean value theorem then gives

    β★=b★−b₀ ∈ s₀/[A],     T(b★) ∈ t₀+Δ₀+[T′] β★.

## Enclose the continuous wave and two tangents

Follow [156](../156-persist/PLAN.md) and [189](../189-perturb/PLAN.md)
through 71 full steps at rate 16. Set h=1/16, S=2⁸⁰. Use degree 16 in
σ=16t−j+1 on step j, with coefficients divided by S and spatial basis
exp(iℓθ). Use modes ±128 including every intermediate index for w,
±80 for the two tangents p,z. The wave w starts with field 1 and
velocity for b₀,c=0. For p,z the initial fields are zero and velocities
are i sin(2θ), i cos θ respectively. The time-degree-one rows represent
h times these velocities exactly. Remove a common i from the stored z
rows. All three arrays then use real integers.

Construct coefficients by nearest cancellation, ties up, of the
residual of the wave equation for w and of the equation

    ξ_tt+ξ_t/2−ξ_xx−Df(w)ξ=0,    Df(w)ξ=(1−2|w|²)ξ−w² conj(ξ)

for each tangent. Removing i from z reverses the sign of the conjugate
term. At joins transfer the field and its σ derivative exactly. Keep
the full residual through time degree 48 and modes ±384 for w and
±336 for p,z. Write I_w,I_p,I_z for the upper bounds on step integrals
of RMS residual from 156, using the sum over time degrees k of the
upward integer square root of the spatial sum of squares divided by
16 S³ ·16(k+1), with residual integers in units 1/(16 S³).
The integral of the spatial supremum of residual derivative of order m
is at most 28·96ᵐ times the corresponding I by Cauchy–Schwarz.

Use the 156 upper and lower bounds U,V on |w|² from the full coefficient
sum of |w|² and twice its constant term less that sum, clipped below at
zero for V. For any reference, bound its derivatives by absolute
coefficient sums including factors (|ℓ|/4)ᵐ for m physical spatial
derivatives and falling factorials times 16ᵃ for a time derivatives.
Write Wₘ,Pₘ,Zₘ for these sums for purely spatial derivatives of w,p,z.

### Why use a reference that changes with b?

Apply the following bounds at d=0 and d=δ for all |β|≤d. The reference
F=w+βp matches the initial data exactly. The terms linear in β in its
residual are already controlled by I_p. The remaining terms are

    β²(2w|p|²+conj(w)p²)+β³p|p|².

For derivatives of orders m=0,1,2 let Nₘ be m! times the coefficient
of yᵐ in 3d² WP²+d³P³ where W=Σ Wₘ yᵐ/m! and P similarly. This bounds
their magnitude by the product rule. Define Xₘ=Wₘ+dPₘ.

Use the [156 energy estimate](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping)
for e=u−F, with

    Y²=RMS(e_t+e/4)²+RMS(e_x)²+(9/4)RMS(e)²,      sup |e|≤5Y.

Require U≤6, dP₀≤1/4096, Y<1/4096. The distance from w to each point
between F and u is then below 6/4096. Both radii are below three
and the squared radius changes by less than 1/64. Hence the same
growth estimate applies with

    λ=max(0,max(53/16−V+1/64,3(U+1/64)−53/16)/3−1/4),
    g=((128+λ)/(128−λ))⁴,    λ<128.

Starting at zero on the first step, advance by

    Y_new=g(Y_old+I_w+d I_p+h N₀),     E=5Y_new.

Round Y_new upward to multiples of 2⁻¹²⁸ before using it. It bounds
the whole step by continuity up to any proposed first exit.

### Derivatives through order three

For m=1,2,3 use both characteristic identities as in
[183](../183-slips/PLAN.md),

    (∂t∓∂x+1/4)(e_t±e_x+e/4)
        = e/16+f(u)−f(F)−residual(F).

Differentiate m−1 times in x. On the radius three disk take
‖Df‖+1/16≤27, ‖D²f‖≤18, ‖D³f‖≤6 from the cubic. The bounds on the
first two terms of the differentiated right side are

    K₀=27 E,
    K₁=27 d₁+18 E X₁,
    K₂=27 d₂+18 E X₂+18 d₁(2X₁+d₁)+6 E X₁².

Here dₘ bounds |∂xᵐ e| and both differentiated characteristic
combinations. Start at zero. Advance in increasing m on each step,
using the just updated values in the right sides,

    dₘ,new=dₘ,old+h(Kₘ₋₁+Nₘ₋₁)+28·96ᵐ⁻¹(I_w+d I_p).

Round each update upward to multiples of 2⁻¹²⁸. The damping kernel is
at most one. Half the difference of the combinations gives the spatial
derivative. The average gives |e_t|≤d₁+E/4 and |e_xt|≤d₂+d₁/4.

### Parameter derivatives throughout the box

For d=δ compare u_b to p and u_c to z at c=0. The exact parameter
derivative obeys the linear equation with coefficient Df(u). For
ξ=p,z bound the extra source (Df(u)−Df(w))ξ by

    M_ξ=18(E+d P₀) sup_bound(ξ)

using P₀ or Z₀ respectively. Starting at zero with the same upward
rounding, advance the energy and the first spatial derivative bound
needed for p by

    Y_ξ,new=g(Y_ξ,old+I_ξ+h M_ξ),     E_ξ=5Y_ξ,new,
    d_p,new=d_p,old+h(27 E_p+M_p)+28 I_p.

This uses the same shifted derivative bound and the same characteristic
identities with Df(u) acting on the error. In particular d_p bounds
the error in I_xb. No derivative of an amplitude error estimate is taken.

Evaluate the reference jets at t₀ on the last step by rational arithmetic.
For the full time window add r times each next time derivative bound.
For F add the β contribution using δ times the relevant p bound.
Apply the indicated errors for the wave and its parameter derivatives.
At t₀,β=0 use the sharper d=0 wave errors for Δ₀ and s₀. Use interval
arithmetic, rounding outward when storing bounds. Require the entire
time window to be inside step 71.

## From derivative signs to the local fold

Solve R=0 for t=τ(x,b,c) near the critical zero, then put
q(x,b,c)=I(τ(x,b,c),x,b,c). On this graph J=R_t q_x. Under simultaneous
reversal of x,c the time τ is unchanged and q changes sign. At x=c=0
we have q_x=s. At the critical point q_c=D and τ_xx/2=H. Thus
q_xxx/6=B, including the term H I_xt because neighboring positions reach
the imaginary axis at different times.

Require v<0, A>0, B>0, H<0 and D<0. Since q_c<0 locally, solve q=0
for **c=a(x,b)**. This graph contains every sufficiently nearby zero.
It is odd in x, with a_x(0,b)=−s(b)/q_c and a_xxx(0,b★)=−6B/D>0.
Consequently a_x is strictly increasing for small positive x, since
a_xx(0,b)=0. Fix small symmetric spatial endpoints with a positive
value of a at the right endpoint for b=b★. Shrink the parameter
neighborhood to keep both endpoints beyond the tested c range.

For μ=b−b★≤0 there is one local solution. Only the critical center at
μ=c=0 is multiple. For μ>0 there is one positive critical position x_f
of a and its reflection. These give ordinary folds because a_xx is
nonzero there. Taylor expansion gives

    a(x,b)=(A μ x−B x³)/D+O(μ²|x|+|μ| |x|³+|x|⁵).

At c=0 the two outer roots are ±X√μ+O(μ³ᐟ²). The positive critical
position is x_f=(X/√3)√μ+O(μ³ᐟ²), by the corresponding expansion of a_x.
The fold magnitude −a(x_f,b) is C μ³ᐟ²+O(μ⁵ᐟ²). Below that magnitude
there are three local solutions, at equality a double and a simple one,
above it only one. At simple zeros the sign of J is opposite to that of
a_x, giving negative outer events and a positive middle event.

The event time h₀(x,b)=τ(x,b,a(x,b)) is even with h₀,xx=2H at the
critical point because a_x=0 and τ_c=0 there. Hence it decreases
strictly with |x| locally. At c=0 the pair occurs together, earlier than
the center by G μ+O(μ²). For positive c with three roots the right
outer root has moved farther out than its zero-c position, the left
one closer in. The middle root is closer still. The order is right,
left, middle even arbitrarily near a fold. Negative c reflects the
positions. At c=0 the derivative of each outer time in c is h₀,x/a_x.
There h₀,x=±2H X√μ+O(μ³ᐟ²) and a_x=−2A μ/D+O(μ²). The magnitude of
the difference of the two derivatives times √μ tends to L.

## Verification and limits

Save the residual summaries, coefficient bounds and step errors in
`steps.csv`, and the axial measurements, interval operations and
forecast checks in `bounds.csv`. Use deterministic in-memory candidates
from 156 and 189. A fast audit may assume the polynomial summaries.
A full replay must reconstruct the reference, check initial data and
joins, use independent bivariate multiplication to verify every residual
including both tails and the coefficient rounding rule, and independently
recompute all bounds and comparisons. Use exact integers and rationals,
with integer square roots enclosing any radical. Keep missed forecasts.
Failure of a proof bound withdraws the dependent claim.

This study asks about a neighborhood of the transition. It gives no
explicit range of validity for the asymptotic laws, no exclusion of
remote events, no first-event or all-time winding conclusion, and no
uniqueness claim over the full interval from b=1 to b=5/4.
