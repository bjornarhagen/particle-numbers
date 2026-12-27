# 540 · Can a high-frequency carrier stay dark forever?

Use [510's damped wave](../510-quarter/PLAN.md),
R=5/2, physical x, angle θ=x/R measured from
the camera, n even without an upper limit.
The unknown u is complex. Take

    uₜₜ+uₜ/2−uₓₓ−u+|u|²u=0,
    u(0)=exp(i[nθ+ψ(θ)]),   uₜ(0)=−5u(0)/4.

Require real smooth periodic ψ with the first
four physical derivatives of exp(iψ) bounded
by 1/4. Keep continuous sensor error at most
n^(−3/2). Put ψ₀(θ)=−ξ sin(2θ)/2, |ξ|≤.60.

## Prediction

For every sufficiently large even n and
all such ξ there is an allowed phase

    ψ=ψ₀−2 Σ αₗ sin((n−l)θ+ψ₀),     l=−2,0,2,

with real αₗ=O(n⁻¹⁰), such that the entire
ring has brightness |u|² plus any allowed
error strictly below .10 **for all t≥4.7**.
Seek uniform bounds in ξ. On each fixed
bounded time interval predict a change
of O(n⁻¹⁰) in the field from the unmodified
launch. No claim for exactly ψ₀ or any
explicit minimum count.

This is an existence question for late
visibility in the [531](../531-pilot/)
and [535](../535-limits/) detector. A time
change must still cover the relevant swings.
Damping alone does not settle the claim.
Near zero some low spatial modes grow.

## Analytical route

Set U=exp(t/4)u. Its velocity at launch
is −U. Use absolutely summable real Fourier
coefficients in even angular modes. The
scaled equation in mode j has linear part

    Uⱼ″+(j²/R²−17/16) Uⱼ

and forcing −a(t) times mode j of |U|²U,
with a(t)=exp(−t/2). The growing modes
l=−2,0,2 have λₗ=√(17/16−l²/R²).

Choose a large fixed time T. For t≥T
use the stable modes' Cauchy data and
the growing modes' positions at T.
Construct a bounded continuation by
contraction with a decaying Green kernel.
Show the required growing-mode slopes
have the form

    Uₗ′(T)+λₗUₗ(T)=Jₗ,    ‖DJ‖=O(exp(−T/2)).

Use position in Fourier ℓ¹, velocity
divided by 1+|j| in that norm. Require
uniform twice differentiability on a fixed
ball and check global continuation and
smoothness. On the unmodified launch seek
a residual O_T(n⁻¹⁰) using tenth moments
in Fourier index relative to n.

On 0≤t≤T approximate the unmodified solution
by the two traveling waves from launch
with equal weights, uniformly in Fourier
ℓ¹. Differentiate with respect to each
αₗ. The initial derivative is exactly

    exp(ilθ)−exp(i[(2n−l)θ+2ψ₀]).

Predict that after subtracting the two
traveling waves of its high-frequency part,
the remaining variation converges to
exp(ilθ)w(t), where

    w″−λₗ²w=−a w + a cos(lt/R)/4,     w(0)=1,  w′(0)=−1.

Check the forcing by averaging the two
terms 2|U|²V and U² times the conjugate
of V in the variational equation. Retain
the effect of the wave at 2n−l. Show all
omitted terms are small after convolution
on [0,T]. Normalize derivative column l
by exp(−λₗT). Try solving the three residual
conditions via a uniformly invertible
Jacobian as T becomes large first and
then n sufficiently large for that T.
If this fails, isolate the first gap.

## Scalar prediction and controls

For L=0,2 use l=L, λ=λₗ and ω=l/R.
Allow the coefficient 1/4 of the forcing
cosine above to be ρ for a sensitivity
check. Use the decaying homogeneous solution
with terms cⱼ exp(−zⱼt), where

    zⱼ=λ+j/2,     c₀=1,    cⱼ=−cⱼ₋₁/(zⱼ²−λ²).

By a Wronskian calculation predict

    lim exp(−λt)(w′+λw) = S(ρ)
      = Σ cⱼ [zⱼ−1+ρ zⱼ₊₁/(zⱼ₊₁²+ω²)].

Predict −.12<S(1/4)<−.07 for L=0 and
−.32<S(1/4)<−.20 for L=2. Seek a unique
zero ρ* in (.25,2) for each L. This
second part challenges sensitivity to an
incorrect coefficient. It changes only the
scalar model.

## Verification

Use two independent standard Python routes
with rational guards. Check the scalar limits,
tails, rounded values, derivative slack
and estimates used for contraction at
large T. Keep misses and unresolved cases.
These checks support the analytical proof.
They do not integrate the PDE or compute
the three correcting amplitudes.

In tests.csv give eight rows in order
L=0,2 then J=4,8,12,16 using

    L,J,partial,low,high

with the sum through j=J at ρ=1/4 rounded
down and the infinite limit rounded down
and up. In controls.csv give ten rows in
order L=0,2 then 4ρ=0,1,2,4,8 using

    L,rho4,low,high,root_low,root_high

for S(ρ) and the zero ρ* rounded both ways.
Use units of 10⁻¹² in both tables. Verify
all rows by default and give extra output
under --details.
