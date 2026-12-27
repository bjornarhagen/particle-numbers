# 379 · Which pattern wins on any number of 8π cells?

[376](../376-periods/) counts 2m−1 growing
motions on m copies of a stationary dip.
On two copies the fastest motion deepens one
dip as the other fills. On six copies of a
near-uniform wave a three-cell motion wins.
Here we ask what happens for **any number
of copies** of the 8π dip of [355](../355-dip/).

## Predictions

* On every even number of these cells one
  motion grows fastest. Its sign alternates
  from cell to cell.
* For odd m≥3 the closest available phases to
  alternation win. They give a two-dimensional
  real space of fastest motions. On doubling
  the number of cells, these same motions
  become the joint runners-up.
* Measure the difference from the alternating
  growth rate to the best other rate on even
  rings, or the best available rate on odd
  rings. At fixed damping it is bounded above
  and below by positive constants times 1/m².

For general cells we will give a necessary
and sufficient scalar test for the alternating
motion to be fastest on an even ring, allowing
ties. We apply it only to the 8π example.
We do not locate any transition as the cell
varies. All conclusions concern the linear
equation. They require excitation of the
corresponding growing solution to see that
growth. They leave nonlinear zeros and the
eventual turn count open.

## Start with the alternating direction

As in 376 let Q=R exp(iθ) be a stationary
wave with positive nonconstant length R
and positive current j. Take T the least
period of R and Φ the phase advance over T.
Only use m with mΦ a multiple of 2π. Write

    Q″=(ρ−1)Q,   ρ=R²,   θ′=j/ρ,
    ρ′²=2(ρ−A)(B−ρ)(C−ρ),
    0<A=min ρ<B=max ρ<C,   A+B+C=2,   2j²=ABC.

Use the real spatial operator and damped
linear wave

    M X=−X″+(ρ−1)X+2(Q·X)Q,
    X_tt+γ X_t+M X=0,       γ>0.

The lowest spatial eigenvalue gives the
fastest growth. A negative eigenvalue −y
has growth rate λ(y)=(√(γ²+4y)−γ)/2.

Use the [B direction of 376](../376-periods/PLAN.md#the-two-columns-for-every-root).
In this plan y always denotes y_B. Put

    H=(A+C)/2,    y=√(A²−AC+C²)−H,
    p=j/B,        r=3p/(3H+y),        t=B−ρ.

Take f²=t with f changing sign smoothly
at each maximum. Then M P=−y P where

    P=−r f Q−(iQ′+p Q)/f
     =exp(iθ)(u+i v),     u=f(p−rρ)/R,     v=−R′/f.

The division extends smoothly as proved in
376. Relative to Q, P reverses every cell.
It never vanishes. Indeed

    v²=(ρ−A)(C−ρ)/(2ρ)

is positive except at a minimum, and there
u≠0 since 3A<3H+y.

### The length and rotation of P

Write P=h exp(iφ) with h>0. Its squared
length w and phase derivative φ′ are periodic
over T. Put

    N=(B−A)(C−B)/(2B),      q(t)=r²(B−t)−2rp+1/2.

We claim

    w=N+t q(t),
    w φ′=r B N+t(rB−p−rt/2).                               (1)

For w expand u²+v² using 2Bp²=AC.
For the second identity use the oriented
area I=det(P,P′)=w φ′. Then

    I′=det(P,P″)=2(Q·P)det(P,Q)=ρ′(p−rρ).

At a maximum u=0 and f′=−RR′/f=Rv, so
u′=v(p−rB). There φ′=θ′−u′/v=rB and w=N.
Integrating I′ now gives (1).

## A test in the frame of P

Let U=(ρ−1+y)Id+2Q⊗Q in the orthonormal
frame exp(iφ), i exp(iφ). Write X in this
frame as the pair (h a,b). Here a,b are
real. Since P″=U P in physical coordinates,

    h″−h φ′²=U₁₁ h,      2h′φ′+hφ″=U₁₂ h.

Use these relations in the form of M+y.
Before integration by parts the derivative
terms are

    [(ha)′−φ′b]² + [b′+φ′ha]².

The a² terms cancel after integration of
the term in aa′. Integrate the term in ab′
to cancel the potential term in ab together
with the other undifferentiated products.
This leaves −4hφ′a′b as the mixed term.
Completing a square gives

    ⟨X,(M+y)X⟩ = ∫ |h a′−2φ′b|² + ∫ (|b′|²+V|b|²),
    ‖X‖² = ∫ (w|a|²+|b|²),
    V = U₂₂−3φ′²
      = 3ρ−1+y−2t(p−rρ)²/w−3φ′².                          (2)

The last line uses (Q·P)²=t(p−rρ)².

As in [376](../376-periods/PLAN.md#move-with-the-base-phase)
complexify the two real coordinates. In the
frame of Q let ζ be the phase factor for a
shift by one cell, ζ^m=1. In the frame of P
the coordinates a,b have factor

    ξ=−ζ,           ξ^m=(−1)^m.

Indeed the change of frame reverses sign
after T. Formula (2) holds on one cell for
each such ξ with both entries complex and
the indicated squared magnitudes. Boundary
terms vanish by periodicity of coefficients
and of products with a conjugate. The form
domain is H¹ with values at T equal to ξ
times those at zero. Smooth approximation
gives the integrations by parts on this
domain. Each phase gives a separate spectral
problem with discrete spectrum as in 376.
The complex dimensions add to the real
dimension, pairing conjugate phases.

### An exact criterion for general cells

Write L=−∂xx+V. Test L by its quadratic form
on the scalar b with the same endpoint rule.
For ξ≠1 this form is nonnegative exactly
when M+y is nonnegative in that phase.
Indeed we can always make the first square
in (2) vanish by prescribing a′=2φ′ b/h.
Choose a(0) equal to the integral of that
derivative divided by ξ−1. For ξ=1 we
already know from 376 that the bottom is
−y for M, simple in that phase.

The lowest scalar eigenvalue cannot decrease
when the absolute principal angle of ξ
increases from zero to π. To prove this
take any b at the larger angle. If b never
vanishes, write b=d exp(iψ) with d>0, using
a continuous argument over the interval.
The phase contribution ∫d²|ψ′|² is at least
the squared angle divided by ∫d⁻² by
Cauchy–Schwarz. At a smaller angle choose
ψ′ proportional to d⁻², integrating to
that angle. This gives no larger cost and
the same norm and potential. If b vanishes,
use d=|b| with |d′|≤|b′| almost everywhere.
Insert the desired phase change across a
zero, multiplying d on one side by a constant
of modulus one. The result remains H¹ by
continuity at the join. If the zero is at
an endpoint, d itself works for every phase.
Taking infima proves the assertion.

Thus for a fixed **even** m the alternating
motion is fastest, allowing ties, **if and
only if** L is nonnegative with scalar
factor exp(2πi/m). This is the first
available angle past zero.

If some even m closes the ring, alternation
is fastest for **every** closing even m
exactly when L is nonnegative for periodic
b. Sufficiency follows by the same comparison.
For necessity, a periodic negative test b
would stay negative after multiplication
by exp(2πix/(mT)) on a single cell for all
large m, by H¹ convergence. Arbitrarily
large even m close the ring by taking
multiples. The square cancellation in (2)
would then give a strictly faster motion.
These form comparisons apply to real waves
by taking real and imaginary parts in the
complexification.

## A strict gap for the 8π dip

From here on T=8π, Φ=2π, with the particular
dip of 355. The finite checks below use
[373](../373-span/) to certify

    A>.0398,    .98<B<.981,   .141<p<.1413,
    .213<r<.214,       y>.45.

Use 0≤t<1, A≤ρ≤B. Then

    q(t)≥1/2−2rp>.439,      |p−rρ|<.133,
    t(p−rρ)²/w < .133²/.439 < .041.

We have rB<.21 and |rB−p−rt/2|<.07.
Equation (1) expresses φ′ as a weighted
average of rB and (rB−p−rt/2)/q(t) with
weights N and t q(t). Hence |φ′|<.21.

### A positive test function

Put F=C−ρ. The identities for √F in
[373](../373-span/PLAN.md#verify-the-closure)
give

    (√F)″=(ρ−(A+B)/2)√F,
    [(√F)′]²=(ρ−A)(B−ρ)/2.

It follows that

    −F″/F=A+B−2ρ−(ρ−A)(B−ρ)/(C−ρ) ≥ 2A+B−3ρ,
    L F/F > 2·.0398+.98−1+.45−2·.041−3·.21² > .295.

This pointwise test controls the whole scalar
form. Indeed F is positive and periodic.
Expand and integrate by parts for any ξ,

    ∫ (|b′|²+V|b|²) = ∫ F² |(b/F)′|² + ∫ (L F/F)|b|².

This settles the general test strictly here.
For more detail set c=.62. Using
|x−z|²≥c|x|²−c|z|²/(1−c) in (2) gives

    ⟨X,(M+y)X⟩ ≥ c ∫ w|a′|² + .005 ∫ |b|²,               (3)

since .295−4·.21²c/(1−c)>.005. Thus equality
at eigenvalue −y requires b=0 and a constant.
This is possible only for ξ=1 and gives
just the direction P on each even ring.

### Which phase comes next?

All integrals in the next estimates run over
one cell unless indicated. Set

    J=(∫ w)(∫ 1/w) ≥ T² > 625

by Cauchy–Schwarz. Let Δ(ξ) be the bottom
eigenvalue of M+y in the part with factor ξ.
For ν=|arg ξ|≤π we claim

    4c sin²(ν/2) ≤ J Δ(ξ) ≤ ν².                              (4)

For the upper bound use b=0 and

    a(x)=exp(i arg(ξ) (∫₀ˣ 1/w)/(∫₀ᵀ 1/w)).

Its quotient is ν²/J. For the lower bound
apply Cauchy–Schwarz on each shifted cell,

    |ξ−1|² |a(x)|² = |a(x+T)−a(x)|²
                    ≤ (∫ w|a′|²)(∫ 1/w).

The integrands in the bound are periodic.
Multiply by w(x), integrate in x and use
(3), noting .005>4c/625. This proves (4).

Every part has **at most one** eigenvalue
below 4c/J for M+y, counting multiplicity.
Indeed impose the single condition a(0)=0.
Then a(T)=0 as well. For 0<x<T let H₁,H₂
be the integrals of 1/w to the left and
right of x. Estimate a(x) from each endpoint
by Cauchy–Schwarz and add,

    ∫ w|a′|² ≥ |a(x)|²(1/H₁+1/H₂) ≥ 4|a(x)|²/(∫ 1/w).

Consequently ∫w|a|²≤(J/4)∫w|a′|². Equation
(3) gives the lower bound 4c/J under this
condition. Any two-dimensional space contains
a nonzero vector obeying it. Apply this to
the span of any two orthogonal eigenvectors.

Define Δ_m as the lowest spatial eigenvalue
plus y for odd m, and the **second** spatial
eigenvalue plus y for even m. Thus on even
rings it is the gap above −y. The closest
available factors to ξ=1, excluding ξ=1,
have absolute angle

    ν_m=π/m for odd m,       ν_m=2π/m for even m.

When m≥3, ν_m≤π/2 and ν_m²<4c by π<22/7.
The two factors exp(±iν_m) give equal simple
lowest eigenvalues by conjugation, (4) and
the last dimension bound. Any other nonzero
angle, if present, is at least 2ν_m, so
its lower bound in (4) is at least

    4c sin²(ν_m) ≥ 16c ν_m²/π² > ν_m².

We used concavity of sine on [0,π/2].
The part ξ=1 on even rings has only the
alternating motion below 4c/J. Thus exactly
the two closest factors attain Δ_m. Together
they give two real directions. The original
cell factors relative to Q are −exp(±iν_m).

At m=1,2 the angle ν_m is π, with just
one factor ξ=−1. It corresponds to identical
changes in every cell. By [376](../376-periods/)
the eigenvalue −y_C is simple in that part.
At m=2 the other alternating negative
eigenvalue −y_A lies above it since y_A
is below 4·10⁻¹³ and y_C>.45 here.
Thus Δ₁=Δ₂=y−y_C and both are attained
only by the identical changes.

### Size and parity

For all m we have Δ_m=Δ(exp(iν_m)).
In particular Δ_m=Δ_(2m) **exactly for
each odd m** by equality of the factors
and the same one-cell problem. For even m,
(4) gives

    Δ_m/Δ_(2m) ≥ 16c sin²(ν_m/2)/ν_m² ≥ 16c/π² > 1.

Again use sin x≥2x/π on [0,π/2]. This
also shows by (4) that on each parity
the gap is bounded above and below by
positive constants times 1/m². For a
comparison that eliminates J, use (4)
twice to get

    4c sin²(ν_m/2)/π² ≤ Δ_m/Δ₂ ≤ ν_m²/(4c).                (5)

The spatial comparison transfers to time.
In all cases y−Δ_m>0 by the negative
directions counted in 376. Subtraction
of the two growth rates gives

    λ(y)−λ(y−Δ_m)
      = 2Δ_m / [√(γ²+4y)+√(γ²+4(y−Δ_m))].

For fixed γ>0 the denominator stays between
positive constants independent of m, which
proves the predicted time-rate scaling.

## Checks and challenges before scoring

Use standard Python, integers and fractions.
No pilots or input tables. Check every field,
order and row count. Retain every miss,
including equality on a strict prediction.
Disagreement or unresolved comparisons leave
the affected result open. The form arguments
and conclusions for arbitrary m need proof
review.

### Identities and strict margins

Check (1) algebraically. For w multiply by
2Bρ, substitute 2Bp²=AC in the expansion
and compare the two polynomials with t=B−ρ.
For I check the value at t=0 and the
derivative in ρ. Also check the expansion
and integration by parts coefficients of
(2). For example, use symbols for a,a′,b,b′,
h,h′,h″,φ′,φ″,U₂₂, substitute for U₁₁ h
and U₁₂ h and subtract the total derivative

    (h h′a²+2hφ′ab)′

from the expanded density. Check the resulting
square and V. For the latter check also
U₂₂ using the expression for w−u². Finally
check the square inequality of (3) by
completing the remaining square after
multiplication by 1−c. Use polynomial
coefficients in the driver and a grid after
collecting in a,a′,b,b′ in the checker.
In each independent variable use five distinct
grid values, enough for degree at most four.

Use the given brackets of 373

    k ∈ [151566170,151566898]/2³⁰,     δ ∈ [10⁻⁷,10⁻⁶],
    A=2k²,     B=1−k²−δ/2,     C=1−k²+δ/2.

Use interval arithmetic with opposite
endpoints on subtraction and division and
positive inputs to multiplication and division.
Compute p=k√(C/B), H,y,r in the displayed
order of operations, using A²−AC+C² as
written in y. Round each square root outward
to multiples of 10⁻³⁰, preserving any exact
endpoint. Use integer square roots in the
driver and bisection in the checker. Keep
other operations exact until storing.

In `criteria.csv` save one row with ordered
positive lower and upper bounds for A,B,C,
p,y,r in that order as integers in billionths,
rounded outward. Require separation A<B,
using δ for C>B. Check all the displayed
coarse bounds on A,B,p,r,y against this row
and then use only those coarse bounds to
check every numerical margin leading to (3).
Include the two endpoints in each absolute
value bound. Require T²>625, 4c/625<.005
and 4c>(π/2)².

### Phase comparisons and quantitative gaps

For m=1,…,128 in order compare the factors
ζ=exp(2πiℓ/m) for 0≤ℓ<m. Exclude the
alternating one when present. The driver
scans the angles of ξ=−ζ using integer
distances from ℓ to m/2. In each remaining
part use (4) to bound J Δ(ξ). At m≥3 require
the smallest upper bound strictly below 4c
and strictly below every lower bound from
a more distant angle. Retain ties at the
winning angle. At m=1,2 there is just one
remaining part and the comparison with
the other alternating rate uses 376 as
above. The checker uses the predicted
closest indices and compares to the next
angle if present, using monotonicity of
the bound on [0,π].

In `gaps.csv` save 128 rows. Give m, least
attaining index ℓ, number attaining Δ_m,
and the number of cells until the pattern
repeats. Compute the latter as m/gcd(m,ℓ)
in the driver and by successive multiples
in the checker. Follow with lower and upper
bounds on J Δ_m from (4), then on Δ_m/Δ₂
from (5). Use the exact ratio one at m=1,2.
Save these four numbers as integers rounded
outward in trillionths. Require positive
ordered endpoints, allowing equal ratio
bounds only at m=1,2.

Bound π by the two atan formulas of
[373](../373-span/PLAN.md) with the next
omitted terms, in the same order. For the
driver use the sine series at ν/2 and square,
and for the checker use (1−cos ν)/2.
Use the alternating remainder bound once
terms decrease. Bound endpoint arguments
by monotonicity, refining the π interval
if needed. For ν=π, π/2, π/3 use the exact
values 1, 1/2, 1/4 for sin²(ν/2). Use at
least 128 fractional bits of accuracy for
the π and trigonometric intervals, rounding
outward if using bounded precision. Refine
until the required output integers are
determined. In the checker compare adjacent
grid points with the unrounded bounds.

Test the following on the stored rows.

* Predict least index (m−1)/2 for odd m
  and m/2−1 for even m. Predict two attaining
  phases from m=3 on and one before that.
  Predict repeat length m except at m equal
  to 2 modulo 4, where we expect m/2.
* For m and 2m in range require identical
  gap bounds for odd m. For even m require
  the lower bound on J Δ_m strictly above
  the upper on J Δ_(2m).
* For m≥3 predict the upper bound on the
  ratio Δ_m/Δ₂ is less than eight times
  the lower bound. Predict this upper bound
  first falls below .01 at m=21 among odd
  sizes and at m=40 among even sizes and
  stays below it thereafter in each parity.
  These last thresholds refer to the given
  bounds. The true gap may fall below that
  fraction earlier.
