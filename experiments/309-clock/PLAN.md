# 309 · At the exact midpoint between two reliable readings

[293](../293-forecast/) guarantees a count of −1 at every
positive multiple of 4π on this branch. [299](../299-transient/)
can insert loops at many other times. [306](../306-pair/)
restricts which loops can fit at others. Both left out the
**exact midpoints**. Here each incoming pulse makes a second
image that can land precisely where it would undo the first.

## Prediction

Use x modulo 8π and the same damped wave as in 299,

    u_tt + u_t/2 = u_xx + (1−|u|²)u,      u(0,x) = 1,
    u_t(0,x) = i [2 sin(x/4) + sin(x/2) + P_x(x)].

At every sufficiently late time T=(2j+1)2π, we predict that
**every integer** occurs as a defined winding. Allow a
different smooth real P for each T and target. Fix all
Fourier coefficients at launch through any finite d≥2
and allow (mean |P|³)^(1/3) below any positive ceiling up
to 2⁻⁴². Frequency n here means exp(inx/4). Thus cos(Nx)
has index 4N for integer N. The claim places no limit on
peak velocity, pulse width or numerical resolution. There
is no predicted starting j. Each individual launch still
eventually keeps −1 by 293.

We give a proof, then specify exact checks of its ingredients.
Only the earlier signs from 299 have been seen. We have
neither computed new trajectories nor tested the controls.

## Two windows and two copies

Write U for the unperturbed solution. By 299, U(t) converges
in C¹ to −√(15/16) exp(−ix/4). For large T the real part
has just two simple zeros at x₀ near 2π and −x₀ near −2π.
Their imaginary parts have opposite signs with equal
absolute value by reflection. Call these the upper and
lower windows.

At either real zero p use the coefficients L_σ and Q_σ from
299. With α=1/4 and σ=±1 they are

    X_σ(r) = p+σ(T−r),
    L_σ = −σ ∫₀ᵀ Re U(r,X_σ(r)) Im U(r,X_σ(r)) dr,
    Q_σ = −σ exp(αT)/2 ∫₀ᵀ exp(−αr) Re U(r,X_σ(r)) dr.

The two weighted integrals in Q at the upper window tend,
in some order, to J(0), J(π) from 299. Here the angular
coordinate θ=x/4 at launch is (2π+T)/4 modulo 2π on
the first ray. The other uses the opposite angle by
reflection. Both saved lower bounds are positive. At
the lower window Q_σ(−x₀)=−Q_{−σ}(x₀). Thus at both
windows Q₊<0<Q₋, with min |Q_σ|≥c₀ exp(αT) for fixed
c₀>0, and max |L_σ|=O(T).

A pulse pair aimed at p has its other image at p+4π.
Indeed p+2T and p−2T coincide on the ring. If x₀≠2π the
other image misses the second real zero. At **fixed** T the
distance may be very small but is positive. Take the pulses
narrow enough. The proof of 299 now works without change.
The images can overlap each other freely where the real
part stays away from zero.

Suppose x₀=2π exactly. It will suffice to find an arbitrarily
small preliminary perturbation under which the two real
zeros either cease to be opposite or still lie opposite
with **unequal absolute imaginary heights**.

## A small change invisible on the free clock

Take preliminary P=λ sin(Nx)/N with N a positive integer,
4N>d. Let p₁(λ), p₂(λ) follow the two zeros of the real
part at T. Differentiate the **sum of their signed imaginary
heights** at λ=0. Smooth dependence here only requires
fixed T and N. For example, the forced wave integral formula
of 293 is a contraction on a bounded C¹ spatial ball on
each sufficiently short time step about the smooth solution.
The polynomial has bounded first and second derivatives on
that ball as a C¹ map, so subtracting its linearization costs
O(λ²) in the integral inequality. Iterating over finitely
many steps gives the first variation. The roots then follow
by the implicit function theorem and the real-part margin
outside the windows.

Remove damping by writing the field derivative as
exp(−αt)Y. Identify complex numbers with real column vectors
and write e₂=(0,1). Then

    Y_tt − Y_xx = A(t,x)Y,       Y(0)=0,   Y_t(0)=e₂ cos(Nx),
    A = (17/16−|U|²)I − 2UUᵀ.

At p=±2π define the row ℓ_p=(−Im U_x/Re U_x,1) at (T,p).
This accounts for the motion of the real zero by implicit
differentiation. The derivative sought, multiplied by
exp(αT), is Σ_p ℓ_p Y(T,p).

The free wave is Y₀=e₂ sin(Nt) cos(Nx)/N, exactly zero
at T. Use the zero-data forced wave operator

    Kf(t,x) = (1/2) ∫₀ᵗ ∫_{x−t+r}^{x+t−r} f(r,y) dy dr.

Put Y₁=K(AY₀). Integrating in y twice by parts gives,
uniformly up to fixed T,

    Y₁(t,x) = 1/(2N²) Σ_σ σ ∫₀ᵗ sin(Nr)
              A(r,x+σ(t−r)) e₂ sin(N[x+σ(t−r)]) dr + O_T(N⁻³).

The first integration gives the displayed endpoints. In
the remaining integral the second integration gives terms
bounded by a constant times (T‖A_x‖∞+T²‖A_xx‖∞)/N³.
The next term K(AY₁) is also O_T(N⁻³). Indeed the displayed
part of Y₁ is N⁻² times a sum of sin(Nx) and cos(Nx) with
coefficients uniformly bounded together with their first
spatial derivatives. Expand the sine of a sum to see this.
Multiplication by A keeps these bounds. Integrate by parts
once more in space. The rest follows from

    R=Y−Y₀−Y₁=K(AY₁)+K(AR).

The maximum norm of the last term is bounded at time t by
T‖A‖∞ times the integral of the maximum norm of R up to t.
Thus R=O_T(N⁻³) by the integral inequality.

At (T,p) the sine in the endpoint term is −σ sin(Nr).
Replace sin²(Nr) by 1/2, costing O_T(N⁻³) after the outer
factor, by one time integration by parts along the smooth
path. We obtain

    Σ_p ℓ_p Y(T,p) = C(T)/N² + O_T(N⁻³),
    C(T) = −(1/4) Σ_{p,σ} ∫₀ᵀ ℓ_p A(r,p+σ(T−r)) e₂ dr.

Here ℓ_p→(0,1) and A₂₂ converges uniformly to
−13/16+(15/16)cos(x/2). The cosine integrates to a
bounded quantity along either ray. The error divided by
T tends to zero by splitting off a fixed initial interval.
There are four paths counted with multiplicity, hence

    C(T)/T → 13/16.

This limit can be taken at the fixed locations ±2π even
if they are roots only for some T. Consequently for every
sufficiently late coincident case, then every sufficiently
large N depending on T, the derivative is positive. Choose
any sufficiently small nonzero λ. The signed sum is now
nonzero and the two heights still have opposite signs.

An independent sign check comes from the spatial kernel
of the first correction Y₁ for general initial velocity
g(y)e₂. For one observation p this kernel is

    (1/4) ∫₀ᵀ ∫_{p−T+r}^{p+T−r}
            ℓ_p A(r,x)e₂ 1_{|x−y|<r} dx dr,

where the indicator is summed over lifts of y. Its derivative
in y samples x=y+r with plus sign and x=y−r with minus sign,
inside the displayed interval. At y=p−T the first endpoint
enters the interval. At y=p+T the second leaves. Both give
**positive** weights 1/4 on the corresponding path integral
in the derivative jump. Other intersections occur at
isolated r and give no jump by bounded convergence. After
summing over p there are two such paths at each of y=0,4π.
Each total jump divided by T tends to −13/32. The negative
sum of the jumps agrees with C(T), including its sign.

## Make a loop without its opposite

Call the fixed preliminary wave B, keeping its change in
the primitive below half the ceiling. It still has winding
−1 at T, exactly two simple real zeros, and the strict slope
conditions below by continuity at fixed T. If the roots
separate from opposition, use 299 at either one as before.
The estimates there apply to any such fixed smooth B.
Reflection of B is never needed.

Otherwise choose as active position p the real zero with
smaller absolute imaginary height. Multiply both output
coordinates by δ=1 if it is the upper one, −1 if lower.
This is a rotation preserving winding. In these coordinates
the two imaginary heights are b and −c, with

    1/2 < b < c < 2,       a = δ Re B_x(T,p) ∈ (0,1).

Aim the two pulses of 299 at p+hs, with h tending to zero
and s bounded. Denote their signed profiles **after**
rotation by f_σ, so the added primitive near p+hs+σT is

    σ 2 exp(αT) δ f_σ(z),       0 < z < D

in local coordinate z (length scale h). Subtract the Fourier
projection through d. This costs O(h) in maximum norm since d
is fixed. At T, in scaled coordinates (δ Re u/h, δ Im u),
the active arc has horizontal derivative and height tending to

    V = a + Σ_σ (L_σ f_σ + δ Q_σ f_σ²),       b+f₊+f₋.

Use L,Q computed along B at p. The other arc at p+4π+hs
has height tending to −c−f₊−f₋. The two arguments of the
primitive exchange places under this shift, reversing the
free displacement. These statements follow uniformly from
(1) of 299. Each opposite argument still sweeps at speed
two for the derivative estimate, including when both images
arrive simultaneously. With bounded profiles at fixed T
the nonlinear remainder in the **field** is O(h) as there.
No smallness relative to h is claimed for its derivative.

Choose 0<η<min(b/2,(c−b)/2). For m desired additional turns,
m≠0, put μ=sign m and start at scaled real coordinate −μ
by adjusting s as in 299. This is possible since the initial
coordinate is as+O(1) with a fixed bound on the contribution
from the nonlinear remainder and a vanishing Taylor error
on any fixed range of s.

1. Set one f equal to −b−η on the path with sign(δ Q)=μ.
   Keep the other zero. This gives height −η and speed V
   of sign μ. Use length 2/|V|.
2. Set one f equal to −b+η on the other path alone. This
   gives height +η and speed V of sign −μ. Again use length
   2/|V|.

Importantly, |f| on the active leg lies between 1/4 and 3.
Even for arbitrarily small η both slope signs are therefore
available. At large T take

    min |Q_σ| / 16 > 1 + 3 max |L_σ|

first for U by the growth rates above, then for B by choosing
λ small enough. The inequality is independent of the gap c−b.

Repeat the pair |m| times. Smoothly interpolate the **pair**
of profiles together along straight segments, including to
and from (0,0). At all times their sum lies in [−b−η,0].
The partner remains strictly below zero with margin at least
c−b−η. In the active arc the constant legs stay at distance
η from the real axis. Choose transition and end intervals
short enough to cost less than 1/4 total horizontal travel,
so they stay at least 3/4 away from the vertical axis. For
μ=1 the lower leg runs right and the upper runs left. For
μ=−1 both directions reverse. Closing in the upper half-plane
therefore gives winding m by deformation to rectangles.

Take h sufficiently small after all these choices. Uniform
convergence preserves both clearances. The added primitive
has L³ norm O(h^(1/3)) and fits the remaining budget. Outside
the two arcs the field changes by O(h). Straight deformation
back to B there, with corresponding endpoints joined in
their respective half-planes, contributes no correction.
The partner contributes zero and the active arc adds m.
Thus the winding is −1+m. Use no change for m=0.

## Checks fixed before scoring

Use standard Python in `clock.py` and a separate `check.py`.
All calculations use exact integers or fractions.

* In the saved [299 table](../299-transient/rays.csv)
  require index zero to put J(0)>1/8 and J(π)>1.
  Check the four path origins at each residue 2π,6π,
  identifying them modulo 8π. Require two paths at 0
  and two at 4π. For the limiting twist and ℓ_p=(0,1)
  integrate A₂₂ along each path in units of T using
  the exact cosine endpoints. Predict jumps divided by T
  both −13/32 and C(T)/T=13/16 for that replacement.
* Check the sign and factor of two by replacing A with
  the constant −qI, q=13/16. At each p the exact vertical
  response is sin(ωT)/ω, ω=√(N²+q). For T=2π,6π,10π and
  N=64,256,1024,4096 bound the scaled **sum** R strictly
  between q−40/N² and q. Indeed

      R = 2N² sin(ωT)/(Tω)
        = q [2N²/(ω(ω+N))] sin(x)/x,    x=qT/(ω+N).

  Use 0<x<32/(2N), 1−x²/6≤sin(x)/x≤1 and ω>N. With A=0
  the exact response must be zero for these modes and times.
* In `controls.csv` test both rotations δ, gaps g=c−b
  equal to 2⁻⁴, 2⁻²⁰, 2⁻⁸⁰, and m=−4,…,4. Use a=1/4,
  b=1, η=g/4, L₊=−8, L₋=8, Q₊=−4096, Q₋=4096.
  Require the uniform speed inequality above. For m≠0
  record the two signed horizontal speeds as fractions.
  Verify horizontal travel, the two active heights and
  polygon winding m. Record minimum partner clearance
  3g/4 along the entire path including the linear
  transitions. For m=0 use no pulses, leave speeds
  blank and require clearance c. As a failure control
  set c=b while keeping the pulses for each m≠0. The
  height of the partner must then cross zero as well,
  losing the protection used in this argument.

Reject each check separately on a miss. These tests check
coefficients and model arcs. No simulated late crossing or
explicit numerical upper bound on h follows from them.
The full conclusion needs the estimates and limiting argument.
