# 299 · How many turns can hide between reliable ticks?

[293](../293-forecast/) guarantees the eventual winding and
its value every 4π time units. At any other prescribed time
after 12, some launches can leave the winding undefined.
Can a hidden change make a **different well-defined integer**
at a very late time? Can we bound its size?

## Predictions

Keep the equation of [156](../156-persist/), x modulo 8π,

    u_tt + u_t/2 = u_xx + (1−|u|²)u,     u(0)=1,
    u_t(0) = i [2 sin(x/4) + sin(x/2) + P_x(x)].

Here U is the solution at P=0. Keep every frequency through
any fixed finite d≥2 exactly as in that solution **at launch**.
Use smooth real periodic P with (mean |P|³)^(1/3) arbitrarily
small, always ≤2⁻⁴². The guaranteed answer at every positive
multiple of 4π is −1. Each launch eventually keeps −1 continuously.

1. For every sufficiently large integer k, at time
   **T=8πk+1−2π**, we predict that **every integer** occurs
   among those launches. The perturbation can depend on T,
   d, the error budget and the chosen integer.
2. More generally try T=8πk+τ for a fixed τ outside 2πℤ.
   We will test first for at least one suitable residue, then
   for the specific residue above, then for **all** such fixed
   residues. The last is a more speculative forecast. The lower
   bound on k can depend on τ. No numerical starting k is
   implied. Times with τ an odd multiple of 2π require a
   separate argument and are left open.
3. As a competing possibility, fast vertical motion can swing
   through zero at a point but the real part could remain
   strictly increasing near the event. That would prevent
   repeated loops. We test whether two incoming waves can
   make its slope have either sign.

No new trajectory or numerical pilot was run. We chose the
specific time to put the two initial pulse centers near the
two symmetry axes of [183](../183-slips/). All forecasts concern
the continuous equation. Tiny spatial scales and large velocities
are allowed.

## Where the pulses meet

For large T the wave U(T) approaches

    −√(15/16) exp(−ix/4)

in C¹. [170](../170-settle/) gives H¹ convergence to this
twist up to phase. The phase follows because U(t,0) stays
real by symmetry and is negative after the only crossing
in 183. To get C¹, apply the energy estimate of 170 for the
linear equation with a mass term to U_x, with forcing
∂_x(U+f(U)), f(U)=(1−|U|²)U. This forcing stays bounded in
L² by the energy bound and the resulting uniform bound on U.
The smooth data thus give a uniform H² bound. Apply the
one-dimensional estimate of 156 to the derivative difference,
using its L² convergence and bounded next derivative.

By strict monotonicity on small neighborhoods and a positive
margin elsewhere, Re U(T) has just two simple zeros, at x₀
near 2π and −x₀. At the first let

    a = Re U_x(T,x₀)>0,      b = Im U(T,x₀)>0.

At x₀±2T the real part stays away from zero as k grows because
τ is fixed outside 2πℤ.

Let α=1/4. For sign σ=±1 define the two paths and two numbers

    x_σ(r) = x₀ + σ(T−r),
    L_σ = −σ ∫₀ᵀ Re U(r,x_σ(r)) Im U(r,x_σ(r)) dr,
    Q_σ = −σ exp(αT)/2 ∫₀ᵀ exp(−αr) Re U(r,x_σ(r)) dr.

A sufficient test for every integer will be **opposite strict
signs of Q₊ and Q₋**. Consider the continuous function

    J(θ) = ∫₀^∞ exp(−αr) Re U(r,4θ−r) dr.

As k grows, the integrals in Q₊ and Q₋ tend respectively to
J(θ) and J(θ+π), where θ=(2π+τ)/4. Use x₀→2π, periodicity,
evenness of Re U in x and dominated convergence. So it suffices
to certify both J values strictly positive, or both negative.
For T=8πk+1−2π the argument θ=1/4 is exact.

## How two vertical pulses control a horizontal slope

Fix one such T. Choose smooth profiles F₊,F₋ supported inside
0<z<D, with D finite. With a bounded shift s take p=x₀+hs
and width scale h tending to zero. Make the primitive out of
two pulses

    P(p+σT+hz) = σ 2 exp(αT) F_σ(z).

Periodize with zero elsewhere and subtract the Fourier projection
through d, including the mean. The pulses are disjoint for
small h. Each removed coefficient is O(h) by integration.
Thus the projection is O(h) uniformly, ‖P‖₃=O(h^(1/3)), and
the claimed launch coefficients agree exactly.

Write Z=i exp(−αt)[P(x+t)−P(x−t)]/2. On [0,T],

    u = U + Z + O(h)       uniformly in space.

Indeed Z stays bounded for fixed profiles and T. Its absolute
spatial integral is O(h) on every time slice. Use the formula
in [293](../293-forecast/) for the forced wave with operator
(∂_t+α)²−∂_x² and right side G(u)=(17/16−|u|²)u. For
C=u−U−Z the initial data vanish. While |C|≤1 the forcing
difference is bounded by a fixed multiple of |Z|+|C|. Every
integration interval has length ≤2T. The running maximum
of |C| is bounded by a constant times h plus a constant times
its time integral, giving O(h) and closing the assumption.
Constants may depend on the profiles, d and T, independently
of the location p.

In the window x=p+hz, uniformly on 0≤z≤D,

    Im u(T,x) = b + F₊(z)+F₋(z) + o(1),
    Re u_x(T,x) = a + Σ_σ [L_σ F_σ(z)+Q_σ F_σ(z)²] + o(1).          (1)

To differentiate the real part, Z contributes nothing. The
derivative of the cone integral uses its two spatial endpoints,
with weights σ exp(−α(T−r))/2. On the σ endpoint the leading
displacement at time r is i exp(α(T−r))F_σ(z). The other
argument of P sweeps at speed two, so its pulse terms affect
only O(h) total time including all wraps. The projection and C
cost O(h) on both paths. With Y real,

    Re[G(U+iY)−G(U)] = −Re U (2Y Im U + Y²).

Substitution gives exactly (1), using smoothness of U to
shift the paths by O(h). No derivative bound on P is used.

We may prescribe the scaled initial coordinate Re u(T,p)/h
to be any fixed real number l. It is as+O(1) for bounded s,
with the error contributed by C bounded independently of s
and the Taylor remainder tending to zero on every fixed range.
Choose a sufficiently long fixed range first. Continuity in s
for each h then gives equality by the intermediate value
theorem. Thus the scaled coordinates (Re u/h, Im u) converge
to the curve starting at (l,b) whose horizontal derivative
and vertical position are given by (1).

## Make one or many loops

Call the horizontal derivative in (1) without the remainder V.
To add m≠0 turns put μ=sign m and start at l=−μ.

* For the lower part use a large negative value of just the
  profile whose Q has sign μ. Leave the other at zero.
  This makes the height negative and gives V sign μ.
  Keep these values for length 2/|V| in z.
* For the upper part use a large positive value on the other
  profile alone. Then the height is positive and V has sign
  −μ. Again use length 2/|V|.

Repeat this pair |m| times. The horizontal coordinate runs
from −μ to μ and back. For μ=1 this goes right below zero
and left above, making a counterclockwise loop. For μ=−1
it goes the other way. Use smooth transitions, starting and
ending with both profiles zero, and leave short zero intervals
at the ends. These can cost less than 1/4 total horizontal
travel by taking their total length small, since V is bounded
on the finite range chosen. Throughout each transition the
horizontal coordinate then has its intended sign and magnitude
at least 3/4. On each constant piece the height stays away
from zero. Closing in the upper half-plane gives winding m,
by straight deformation of the pieces to the rectangular
loops. Uniform convergence transfers this to the scaled
window. Positive horizontal rescaling leaves winding unchanged.

At time T the only other locations with large displacement
are within O(h) of x₀±2T. There the real part has a fixed
sign on each sufficiently small interval. Everywhere else
outside the window the displacement is O(h). The original
curve stays away from zero, so outside the window we can
deform back to U by straight segments. Connect corresponding
endpoints in the upper half-plane. The original window with
these connections contributes zero since Im U stays positive.
The new total is therefore **−1+m**. Taking no pulses gives
m=0. Each prescribed integer requires only finitely many
pieces. The proof permits h to depend on all prior choices.

## Certify the incoming signs

Use the real coefficients in the second trajectory of 156 and
the continuation in [168](../168-scale/) through time 20. By
168 the smooth solution is within 1/1024 everywhere on this
interval. This uses the forward bound with zero fast part.
After time 20 energy is below .939, so |U|<2. Indeed some
point has radius ≤1.25 by potential energy and going to two
and back would cost at least √2 ∫_{1.25}^2 (r²−1) dr > .939.
The total error from the field and the omitted tail is below

    4/1024 + 8/148 < .059,

using exp(5)>148.

For step j=0,…,319 and mode n=−128,…,128 write
w_{jn}(v)=Σ_{p=0}^{16} a_{jpn} vᵖ / 2⁸⁰ for 0≤v≤1.
Approximate J by the real part of Σ cₙ exp(inθ) with

    cₙ = Σⱼ w_{jn}(1/2) exp(−(1+in)(2j+1)/128) / 16.

Use the midpoint rule once per step. A bound on its total
error is

    D₀ = Σ_{j,p,n} |a_{jpn}| [p(p−1)+2pBₙ+Bₙ²]/(2⁸⁰·16·24),
    Bₙ = (1+|n|)/64.

Indeed the bracket bounds the second derivative in v of the
product of vᵖ and the complex exponential. The factor 1/24
follows by integrating the quadratic Taylor remainder.

For reproducible exact arithmetic take the degree-20 Taylor sum
for exp(z) at z=−(1+in)/128 and z=i/128. Round each component
down to a multiple of 2⁻⁶⁴. Starting at one, form powers by
successive multiplication by that rounded value, rounding
the product the same way. For negative spatial powers use
conjugation. No other rounding until display.

Each rounded base has error below 2⁻⁵⁹ since |z|<1.01 and
the tail is ≤4·1.01²¹/21!. Each power through 52,000 has
error below 2⁻⁴⁰. In fact the next error is bounded by
(1+2⁻⁵⁹) times the old one plus 2⁻⁵⁸, giving ≤j·2⁻⁵⁷
at power j by induction in this range. The product of the
two powers differs by at most 3·2⁻⁴⁰. Require
Σ_{j,n}|w_{jn}(1/2)|/16 < 10,000. Hence **.06+D₀**
covers all errors at the grid points.

Use θ=l/128 and θ=l/128+π for l=0,…,402. The second group
uses a factor (−1)ⁿ. For a uniform extension the maximum
distance to a grid point is ≤1/256 since π<22/7. Bound the
derivative of the exact midpoint polynomial by

    D₁ = Σₙ |n| (|Re c̃ₙ| + |Im c̃ₙ|) + .001,

where c̃ uses the rounded time powers. The extra allowance
exceeds 128·10,000·2⁻⁴⁰. Enlarge the error by D₁/256 to
cover the whole circle.

## Tests and rejection

* In `rays.csv` retain both point intervals for each l, rounded
  outward in millionths. Include a second pair of intervals
  with the extension cost and the common D₀,D₁ rounded upward
  in millionths. Use the unrounded quantities in the error
  formulas. Score on the displayed intervals.
* Predict at least one pair of strictly positive or strictly
  negative point intervals at l≥1, specifically a positive
  pair at l=32. Predict all the enlarged intervals positive
  as the stronger test. Keep all failures. Each failure leaves
  the affected guarantee open. Any successful point pair at
  l≥1 suffices for a fixed nonexceptional residue by irrationality
  of π, or just compare its angle with 0,π/2,π.
* Test the loop mechanism internally with a=b=1, L₊=L₋=0,
  Q₊=−1, Q₋=1 and after exchanging those Q values. Use
  heights −2 and +2 for the active profiles on the lower
  and upper parts respectively. For m=−4,…,4 check exact
  horizontal displacements, both signs of the vertical
  position, and winding m of the ideal closed polygons.
  As a control drop both quadratic terms. This removes all
  backward motion in this example. It tests an ingredient
  of the construction. The actual pulses depend on T.

Use standard Python and an independent checker. Reconstruct
the midpoint coefficients and power approximations by separate
arithmetic, and check the error constants. Rely on the full
earlier replays of the trajectory and error bounds. These tests
check estimates for the original smooth solution. There is no
numerical launch at a new winding. The result also needs the
proof of the limiting construction, including its signs.
