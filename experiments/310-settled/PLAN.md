# 310 · After the ripples fade

Take the two launches of [307](../307-forcing/). Both start
with n turns. For **all sufficiently large n** we predict
that both have zero winding from time 16 onward. The standing
launch settles to a single arrow pointing right. The traveling
launch settles to one pointing within O(1/n) radians of left.
We also predict an approximation valid at **all** times.
We give no explicit starting n.

## Keep the short waves small at late times

Use ψ=nx/4 modulo 2π, ω=n/4, α=1/4 and r=exp(−αt). Work
on a repeated cell, with averages denoted by brackets. Set

    u_tt + u_t/2 = ω²u_ψψ + (1−|u|²)u,
    u(0) = 1/2 + exp(iψ),
    u_t(0) = 0 standing,  (−α+iω)exp(iψ) traveling.

Write z=⟨u⟩ and v=u−z. Use the comparison fields

    U″+U′/2 = (1−U²−c r²)U,    U(0)=1/2, U′(0)=0,
    Z = r exp(iψ) cos(ωt) standing,    c=1,
    Z = r exp(iψ+iωt) traveling,       c=2.

For a scalar or complex path a let

    E(a)=|a′|²/2 + (1−|a|²)²/4.

The derivative of E(U)+c r² U²/2 is −U′²/2−c r² U²/4.
The initial value is at most 25/64. Hence |U|≤3/2 and
|U′|≤1 at all times.

Use normalized L² norms and put

    X(v)² = ‖v_ψ‖² + ‖(v_t+αv)/ω‖².

Initially X≤3/2 for ω≥1. The mean-zero condition gives
‖v‖≤X and sup |v|≤2X. Indeed the Fourier sum uses
∑_{k≠0} 1/k²=π²/3. While |z|≤3 and X≤2 we have |u|≤7,
and D(u)=(17/16−|u|²)u has Lipschitz constant ≤147 there.
The right hand side of

    [(∂_t+α)²−ω²∂_ψ²]v = D(u)−⟨D(u)⟩

has norm at most ‖D(u)−D(z)‖≤147X. Differentiate X² and
integrate by parts. The linear spatial terms cancel, giving
X′≤(−α+147/ω)X, with the same integral bound through X=0.
For ω≥1176 we get

    X(v) ≤ (3/2)exp(−t/8),
    X(v−Z) ≤ (1/4 + 221t)exp(−t/8)/ω.

For the second estimate Z solves the homogeneous equation.
The initial difference in X is at most α/ω. Use the bound
on the original source and the integrating factor exp(αt).

## Keep the average away from zero

The exact equation is z″+z′/2=(1−|z|²)z+f with

    f = −2z⟨|v|²⟩ − conj(z)⟨v²⟩ − ⟨|v|²v⟩
      = −2|Z|² z + R,    R=O((1+t)exp(−t/4)/ω).

Replace v by Z in each product. Every error term contains
a difference and at least one more decaying factor. Z has
constant modulus in space and a single nonzero harmonic.

Up to T=16 the estimate of [307](../307-forcing/PLAN.md)
gives z=U+O(1/ω), keeping |z| below 3 for large n. Also
z′=U′+O(1/ω). Integrate the difference of the two equations
with damping. For standing waves the extra term
−r² U cos(2ωt) has an integral of order 1/ω by parts.
These arguments keep the assumptions for the X bounds
through T by continuity.

Test E(U(T))<.09 and U(T)>1/2 standing, U(T)<−1/2
traveling. If these pass, E(z(T))<.09 for large n.
As long as 1/2≤|z|≤3/2 after T,

    dE(z)/dt = −|z′|²/2 + Re(conj(z′) f) ≤ |f|²/2.

Here |f|≤3r²+|R|. The remaining increase is at most
(9/2)exp(−T)+O(1/ω), so E(z)<.10 throughout. The lower
endpoint would need at least 9/64 and the upper one more.
This closes both bounds for all time. The same estimate
or the augmented energy gives 1/2<|U|<3/2 after T. Since
sup |v|≤3 exp(−2)<1/2 after T, the whole field can be
contracted to its mean without touching zero. Its winding
is zero.

## Direction and an all-time estimate

Since E(z)′≤−|z′|²/4+|f|², the integral of |z′|² is
finite. Bounded z″ then implies z′→0. Along any sequence
of times tending to infinity with z→a, the entire next
unit interval has z→a uniformly. Integrating the equation
there gives (1−|a|²)a=0, so |z|→1. Likewise |U|→1.

For q=Im(conj(z) z′) we have q(0)=0 and

    q′ + q/2 = Im(conj(z) R).

Thus q=O((1+t)exp(−t/4)/ω). The angular velocity q/|z|²
after T is integrable with total absolute travel O(1/ω).
At T the mean already points within O(1/ω) of the sign
of U(T). Hence it converges in the stated direction to
this accuracy. The standing mean is exactly real by
reflection in ψ and conjugation, so its limit is +1.
Uniform decay of v transfers the conclusions to u.

In fact **u=U+Z+O(1/ω) uniformly over all t≥0**. Choose
a fixed S≥T so |U| stays within .01 of 1 from S on.
Put ρ=|z|, a=|U|, d=ρ−a. The finite-time argument applies
through S to give |d(S)|+|d′(S)|=O(1/ω). Thereafter

    d″ + d′/2 + 2d = (3−ρ²−ρa−a²−c r²)d
                      + (c r²−2|Z|²)ρ
                      + q²/ρ³ + Re(conj(z)R)/ρ.

Convolve with g(t)=r sin(√31 t/4)/(√31/4) for t≥0.
The homogeneous response is O(1/ω). The second term on
the right vanishes for traveling waves. For standing waves
it is −r²ρ cos(2ωt). Its convolution is uniformly O(1/ω)
by one integration by parts, since g and g′ are integrable
and ρ and ρ′ stay bounded. The last two terms also give
O(1/ω). While |d|≤.01, the coefficient of d on the right
has size below .13. As ∫|g|≤16/√31<3, the supremum
inequality closes with |d|=O(1/ω), keeping |d| below .01
for large n. Combine this with the angular bound and X(v−Z).

Consequently the [305](../305-movies/PLAN.md) noisy camera
argument extends here to finite measures even over **unbounded
times**. The uniform error integrates to O(1/n) for a fixed
weight, while Z is a sum of two waves with n multiplying
fixed angles. A terminal value also fits by taking Z=0 and
U equal to its limit there. This holds for these two preparations
with uniformly bounded expected observation count under 305's
error model. A noiseless test of eventual winding itself also
cannot separate primes and composites, since both groups have
the same winding for all sufficiently large counts.

## Tests before scoring

No numerical pilot or saved input. The [307 results](../307-forcing/waves.csv)
through 2π suggested the two signs and a near crossing for
the traveling wave. The time 16 makes the elementary tail
estimate small. The following computations certify the real
slow equation only. The full nonlinear result requires the
estimates above.

Use standard Python, integers scaled by 2³⁸⁴ and 256 equal
steps to T=16. Write (U,V,W)=(U,U′,r²), with derivatives

    (V, U−U³−c W U−V/2, −W/2).

* In `settled.py` predict a polynomial on each step of
  degree 64 by Taylor recurrence with rounded coefficients.
  Work in local time s from 0 to 1, multiplying the right
  hand side by 1/16. Substitute the actual polynomial in
  this equation and sum absolute coefficients of the exact
  residual to bound its size. Bound all three polynomial
  components by two in the same way. In the norm
  max(|δU|,|δV|/4,|δW|) a Lipschitz constant for the
  unscaled vector field on this box is six, by taking row
  sums with these weights. The true solution stays in this
  box by energy. Hence propagate the error bound as
  (3/2)(previous error + residual), rounded up, since
  exp(6/16)<3/2. Evaluate endpoints exactly.
* In `check.py` start afresh from exact launch values.
  Enclose the first 64 Taylor coefficients (orders 0 through
  63) in intervals by rounding recurrence operations outward.
  Enclose the order 64 remainder by bounding the corresponding
  coefficient at any intermediate center. Use absolute values
  in the recurrence with initial bounds (2,1,1) for this
  universal estimate. Taylor's theorem then justifies each
  interval through its endpoint. The checker uses no driver
  routine.
* In `capture.csv` save outward enclosures of U,V,E(U)
  at every positive even integer through 16 for both launches.
  Use units of 10⁻⁸ and include one extra unit each side.
  Require widths at most 5 units and the independent enclosures
  to lie inside. At t=6 predict U>.5 standing and U<−.1
  traveling. At 16 require both sign and energy tests above.
* In `bounds.csv` compare the sufficient residual energy
  bounds at T=6 and 16. Save each upper bound on E(U(T))
  and add (9/2)(3/8)^T to bound the leading tail cost
  conservatively, using exp(−1)<3/8. Also test
  3 exp(−T/8)<1/2 using lower and upper Taylor estimates
  for exp(T/8) through degree 16 with a geometric bound
  on the tail. Expect only the later time to pass the
  short-wave bound. Include the energy barrier 9/64 as
  a separate comparison. Cross-check these decisions by
  exact rational arithmetic.

Reject each failed prediction separately. Any inconclusive
enclosure leaves its comparison open. If the T=16 proof
conditions cannot be certified, leave the associated
all-time claim unconfirmed. No finite list of simulated
launches can establish that claim.
