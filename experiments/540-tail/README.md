# 540 · Keep the whole ring dark after time 4.7

**Three tiny phase adjustments suffice.**
For every sufficiently large even n, and
uniformly for |ξ|≤.60, take the ripple

    ψ₀(θ)=−(ξ/2) sin(2θ).

There are real coefficients αₗ=O(n⁻¹⁰)
for l=−2,0,2 such that the launch with

    ψ(θ)=ψ₀(θ)−2 Σ αₗ sin((n−l)θ+ψ₀(θ))                       (1)

meets the smoothness assumptions and has
brightness below .10 at **every point for
all t≥4.7**, even with continuous sensor
error up to n^(−3/2). On every fixed bounded
time interval the change in the field from
the unmodified launch is O(n⁻¹⁰).

This gives a family of witnesses for a
camera that may keep watching indefinitely.
No later rise to the .10 gate is possible.
An excursion already in progress at 4.7
may still finish. We do not use a stopping
rule that quits at the first missed peak.

The difficulty is that damping alone gives
no such proof. Three low spatial frequencies
in this family can grow while the other
frequencies decay. The corrections in (1)
give one control per growing direction. We
first describe the data at a late time that
lead to continued decay. Then we show that
these three controls can put the data there.

This is an existence proof. We give no
minimum count, numerical values for αₗ
or tolerance for errors in setting them.
In particular the result leaves open the
late behavior of the original ψ₀ itself.

## Equation and norms

Use [the planned wave](PLAN.md), θ=x/R,
R=5/2 and k=n/R. Set U=exp(t/4)u,
a=exp(−t/2) and N(U)=|U|²U. Write Uⱼ
for a Fourier coefficient in exp(ijθ).
The equations become

    Uⱼ″+(j²/R²−17/16)Uⱼ=−a N(U)ⱼ,
    U(0)=exp(i[nθ+ψ]),    U′(0)=−U(0).                       (2)

All time derivatives below use physical
time. Both n and the frequencies n−l
are even. The profile ψ is odd in θ, so
U(0,−θ) is the conjugate of U(0,θ). Thus
only even modes occur and their coefficients
are real. Both symmetries persist by (2).
In particular each growing mode will require
one real equation.

Use the following norms, with s a nonnegative
integer and m any center index.

    ‖V‖ = Σ |Vⱼ|,      ‖V‖ₛ,ₘ = Σ (1+|j−m|)ˢ |Vⱼ|,
    ‖(V,W)‖state = max(‖V‖, Σ |Wⱼ|/(1+|j|)).

Absolute summability bounds the supremum
over θ. Products are bounded by multiplying
the unweighted norms. For V times the
conjugate of W times Z, output indices are
j₁−j₂+j₃. The deviations from m add with
the same signs. Consequently,

    ‖N(V)‖ₛ,ₘ ≤ 3ˢ ‖V‖² ‖V‖ₛ,ₘ,                                (3)

using the power of a sum bound on the three
weights. At s=0 the same formula follows
directly. On ‖V‖≤M the first two real
derivatives of N have norms at most 3M²
and 6M respectively.

For |j|≥4 put ωⱼ=√(j²/R²−17/16). These
modes oscillate. We have ωⱼ>1 and
(1+|j|)/ωⱼ≤5 by the bound at |j|=4.
For l=−2,0,2 put λₗ=√(17/16−l²/R²).
These three equations have exponential
solutions before adding the forcing,
with λ₀=√17/4 and λ₂=λ₋₂=.65.

For use on a fixed finite interval [0,T]
write Kⱼ(t)=sin(ωⱼt)/ωⱼ for the oscillating
modes and sinh(λⱼt)/λⱼ for the other three.
Write D for convolution in time from zero
with these diagonal kernels. Then

    |Kⱼ(t)|+|Kⱼ′(t)|/(1+|j|) ≤ C_T/(1+|j|).                 (4)

Thus a forcing G enters through DG with
state norm bounded by C_T times the integral
of Σ |Gⱼ|/(1+|j|). The free position from
initial position P and velocity Q is
K′(t)P+K(t)Q. Together with its derivative
this is bounded on the state space since
|Kⱼ″(t)|≤C_T(1+|j|).

For clarity, these bounds give local existence
by solving the integral equation consisting
of the free solution minus D(aN(U)). On a
bounded ball of continuous fields with norm
supₜ ‖U(t)‖ this is a contraction on a short
enough interval. Differentiating the integral
in time gives the velocity in the indicated
norm. The same estimates extend the solution
through any finite interval where ‖U‖ stays
bounded, with (3) and Gronwall's inequality
preserving each initially finite moment.
One can first do this local construction
with the moment included, then apply the
linear integral bound for that moment using
the already bounded unweighted field.
All moments of the smooth initial data are
finite for each n. This gives classical
solutions, with time differentiability
following from (2).

On a bounded set of such trajectories,
dependence on the initial state is twice
continuously differentiable in the state
norm, with bounds depending only on T and
the ball. Indeed on the short intervals the
linearized integral operator has norm less
than one, so the inverse of identity minus
this operator is its convergent geometric
series. The first variation solves the
linearized integral equation. The second
has the additional forcing involving
D²N applied to two first variations. The
polynomial remainder in N verifies these
derivatives, and finitely many intervals
give the stated bounds.

## A bounded continuation after a large fixed time

Take T≥50, to be fixed independently of n.
Here T is a matching time, unrelated to
the quarter-lap marker. At T specify the
positions in all modes and just the velocities
in the oscillating modes. Denote these data
by b with state norm ≤3. For l=−2,0,2 use
the free position Uₗ(T)exp(−λₗ(t−T)).
For the others use the ordinary free solution
from T. The total free position norm is
at most 3+5·3=18.

Use the usual forward integral against
−aN in the oscillating modes. For each
growing mode add instead the integral
against **positive** aN from T to ∞ with
kernel

    Gₗ(t,s)=[exp(−λₗ|t−s|)−exp(−λₗ(t+s−2T))]/(2λₗ).

This is the inverse kernel of −∂ₜ²+λₗ²
with zero position at T and bounded behavior
at infinity. Direct differentiation gives
(2) and confirms the sign.

Both integral kernels are bounded by one.
Since ∫ from T to infinity of a is 2a(T),
on the ball supₜ≥T ‖U(t)‖≤M=40 we have

    18+2a(T)M³ < M,     6a(T)M² < 1/2.

The second number bounds the Lipschitz
constant. This gives a unique fixed point
in the ball for each b. The missing initial
velocities must then satisfy

    Uₗ′(T)+λₗUₗ(T)=Jₗ(b),
    Jₗ(b)=∫₀^∞ exp(−λₗs) a(T+s) N(U(T+s))ₗ ds.          (5)

Conversely, matching these slopes realizes
the bounded continuation by uniqueness in
the initial value problem. All derivatives
of the continued solution needed in (2)
are legitimate by the finite-interval
argument once the data at T are smooth.

The same geometric series argument gives
two bounded derivatives of the fixed point
in b, uniformly in T≥50. For example the
first derivative has norm at most 2·6.
The second is bounded by
2·2a(T)·6M·12². In particular both
‖DJ‖ and ‖D²J‖ are O(a(T)).

We also need localization near a high
Fourier index n. If b has bounded tenth
moment about n, in the corresponding
weighted state norm, the continued field
has uniformly bounded tenth moment there.
Indeed iterate the contraction starting at
zero. Its free part has at most six times
the moment of b and (3) bounds the factor
on the preceding iterate's moment by

    2a(T)·3¹⁰ M² < 1/2.

The resulting bound passes to the limit
by first summing over finitely many modes.

## The high carrier on a fixed interval

For a smooth amplitude P define the traveling
waves with carrier index m by

    Bₘ(P) = [ e^{im(θ+t/R)}P(θ+t/R)
             +e^{im(θ−t/R)}P(θ−t/R) ] / 2.

Their initial velocity is zero. Their
Fourier coefficients are Pⱼ₋ₘ cos(jt/R).
They solve the free wave equation without
the −17/16 term. Their state norm is at
most ‖P‖, and moments about m are bounded
by the moments of P about zero.

Two estimates will be used below.

* If a forcing has bounded first moment
  about m, its convolution by D costs
  O_T(1/(1+|m|)) in the state norm. Use
  (4) and 1+|m|≤(1+|j|)(1+|j−m|).
  Initial velocity with this moment has
  the same estimate by (4).
* A forcing exp(iνt)V(t) with V and V′
  bounded in unweighted Fourier norm costs
  O_T(1/|ν|) after convolution. Integrate by
  parts in the time integral. For position
  use the bounds on K and K′. For velocity
  use those on K′ and K″ after dividing by
  1+|j|. This also applies to the individual
  complex terms in a sum with real Fourier
  coefficients.

Now take P=exp(iψ₀). All its fixed moments
are bounded uniformly for |ξ|≤.60 by smoothness
and compactness, or by the Fourier series
for the exponential. In particular
‖P‖≤exp(.30)<1.35. Let U⁰ denote the
unmodified solution and B=Bₙ(P).

For every fixed T and sufficiently large n,

    U⁰ = B + O_T(1/n)   in the state norm on [0,T].          (6)

In fact substituting B in (2) leaves a
velocity mismatch at zero and a forcing
−(17/16)B+aN(B), all with bounded first
moments about n. Their propagated size is
O_T(1/n). Up to a possible first exit from
‖U⁰‖≤2, the remaining difference of cubics
is Lipschitz. Gronwall's inequality and
(4) give (6) and exclude the exit. By (3)
and the weighted version of (4), U⁰ also
has bounded tenth state moment about n
on the interval. The bound may depend on T.

Write ℛ(α) for the three differences of
the left and right sides of (5) obtained
by solving from launch to T with (1).
By (6) the data b at α=0 have norm below
two. The three low positions and velocities
are O_T(n⁻¹⁰) by their distance from n in
the tenth moment. The tail moment argument
and (3) then give the same order for Jₗ.
Thus

    |ℛ(0)|=O_T(n⁻¹⁰).                                         (7)

On a neighborhood of α=0 of radius depending
only on T, ℛ has two uniformly bounded
derivatives for all sufficiently large n.
Indeed each sin((n−l)θ+ψ₀) has Fourier norm
at most exp(.30) by translation of indices.
The powers in the exponential series give
uniform bounds on the data and their first
two derivatives in α. The short-interval
estimates after (4) keep the trajectories
within a fixed ball and the terminal data
inside the ball of radius three, shrinking
the parameter neighborhood if needed.

## Which direction does each adjustment move?

Differentiate at α=0 in coordinate l. The
initial derivative of the position is

    i exp(i[nθ+ψ₀]) [−2 sin((n−l)θ+ψ₀)]
        = exp(ilθ)−exp(i(2n−l)θ)P².

Call the first variation V. Its initial
velocity is −V(0). Its forcing in (2) is
−a times

    2|U⁰|² V + (U⁰)² conjugate(V).

For ω=l/R, λ=λₗ let w be the real solution of

    w″−λ²w=−a w + a cos(ωt)/4,    w(0)=1,   w′(0)=−1.         (8)

We claim the following estimate on [0,T]
including the velocity in the state norm.

    V = exp(ilθ)w − B₂ₙ₋ₗ(P²) + O_T(1/n).                     (9)

Here the high part carries the **square**
of the original phase factor. Its interaction
with B is important even at infinite frequency.

### Verify the average

Write L=exp(ilθ)w, H=B₂ₙ₋ₗ(P²). Test L−H
in the variational equation. Replacing U⁰
by B costs O_T(1/n) by (6). The high wave's
linear residual and the initial velocity
mismatch have bounded first moments about
2n−l. So do the terms 2|B|²H and
B² conjugate(L). They cost O_T(1/n)
after propagation by the first estimate
above. For example |B|² has bounded first
moment about zero by subtracting the two
carrier indices. Multiplication by H then
moves the center to 2n−l.

Put P₊=P(θ+t/R), P₋=P(θ−t/R). Then

    B=e^{inθ}(e^{ikt}P₊+e^{−ikt}P₋)/2,
    H=e^{i(2n−l)θ}(e^{i(2k−ω)t}P₊²+e^{−i(2k−ω)t}P₋²)/2.

In 2|B|²L the two absolute squares leave L
because |P₊|=|P₋|=1. The other terms carry
time frequencies ±2k. In B² conjugate(H)
the two products of a square with its own
conjugate give

    e^{ilθ}(e^{iωt}+e^{−iωt})/8 = e^{ilθ} cos(ωt)/4.

All other terms carry ±2k or ±4k after
absorbing exp(±iωt) into the coefficients.
Each coefficient and its time derivative
are bounded in Fourier norm for fixed T,
including the factor a. The second estimate
before (6) handles them. Thus the surviving
forcing is exactly the one in (8), with
the positive cosine from the minus sign
of H. The remaining propagated residual is
O_T(1/n). Gronwall for the bounded linear
variational equation proves (9).

## The limiting derivative is nonzero

For (8) replace the factor 1/4 of the cosine
by ρ, here a scalar parameter. Variation of
constants gives

    |w(t)|+|w′(t)| ≤ C exp(λt)

for fixed ρ. Multiply the integral estimate
by exp(−λt) and apply Gronwall with the
integrable coefficient a. Take the decaying
homogeneous solution

    g(t)=Σ cⱼ exp(−zⱼt),         zⱼ=λ+j/2,
    c₀=1,      cⱼ=−cⱼ₋₁/[j(λ+j/4)].

The bound |cⱼ|≤4ʲ/(j!)² justifies the first
two differentiations even at zero. The
recursion gives g″−λ²g=−ag. Therefore

    (gw′−g′w)′=ρ ga cos(ωt).

As t tends to infinity the left primitive
differs from exp(−λt)(w′+λw) by O(exp(−t/2)).
At zero the primitive is −g(0)−g′(0).
Integration gives

    S(ρ) = lim exp(−λt)(w′+λw)
         = Σ cⱼ [zⱼ−1+ρ zⱼ₊₁/(zⱼ₊₁²+ω²)].                   (10)

The [two scalar checks](tests.csv) give

| l | S(1/4) lies strictly between |
| --- | --- |
| 0 | −.094275120292 and −.094275120291 |
| −2 or 2 | −.258995315478 and −.258995315477 |

### Match all three slopes

Normalize column l of the Jacobian of ℛ
at zero by multiplying by exp(−λₗT).
By (9) the contribution of the left side
of (5) is, for each fixed T, diagonal up
to o(1) as n grows. Indeed H has low
components tending to zero even in the
velocity norm, by the translated moments
of P². The lth diagonal entry is then
exp(−λₗT)(w′(T)+λₗw(T)), tending to
S(1/4) for that mode as T grows.

For the right side the normalized data
derivatives have norm at most C+o(1)
with C independent of T. This uses (9),
the exponential bound on w and the uniform
state bound on H. Thus the normalized
contribution of J has norm O(a(T))+o(1).
All the o(1) terms here are uniform in ξ
for each fixed T. First fix T large enough
that the scalar and tail errors together
have matrix norm below .02, then take n
large enough to put the remaining error
below .02. In the maximum row sum norm,
the normalized derivative now differs by
less than .04 from the diagonal matrix
in the table. It is invertible by a
geometric series. Undoing the column
scaling gives a uniform bound on the
inverse for this fixed T.

For detail put A=ℛ′(0). By (7) and the
uniform second derivative bound, the map

    α ↦ α−A⁻¹ℛ(α)

is a contraction on a ball of radius
2C_T n⁻¹⁰ for large n, taking C_T>0
large enough that ‖A⁻¹ℛ(0)‖≤C_T n⁻¹⁰.
Indeed the derivative has norm at most
1/2 on this ball and the image of the
center lies in its inner half. This
proves existence of the coefficients
in (1) with ℛ(α)=0. No limit exchange
between n and T is needed.

## Check the tuned launch

For ψ₀ the first four physical derivatives
have bounds .24, .192, .1536 and .12288.
Write these derivatives as p,d,h,r.
After division by the unit phase, the
components of the first four derivatives
of exp(iψ₀) are

    (0,p),   (−p²,d),   (−3pd,h−p³),   (p⁴−4ph−3d²,r−6p²d).

The first three lengths are at most .24.
In the last pair h=−.64p. The real part
is bounded in magnitude by
max(.24⁴+4·.24·.1536,3·.192²)<.151.
The imaginary part is bounded by
.12288+6·.24²·.192. Together these give
length below .25. The corrections in (1)
cost O(n⁻⁶) in four physical derivatives
by the product and chain rules. The strict
uniform slack proves admissibility.

The solution on [0,T] is within O_T(n⁻¹⁰)
of U⁰ in the state norm by the initial
data estimate and bounded derivatives.
This comparison holds on any fixed bounded
interval. For a larger interval apply the
same finite-time bounds with its own end
time to both launches, keeping the α
already found. Multiplication by exp(−t/4)
gives the asserted field comparison.

At every point |B|≤1 by its two-wave
formula. On [4.7,T] the scaled field thus
has absolute value at most 1.01 for large n,
by (6). The brightness is at most
1.01² exp(−4.7/2)<.098. For t≥T the bounded
continuation instead gives the bound
40² exp(−T/2)<.01. Both bounds leave room
for n^(−3/2) measurement error.

## Removing the time horizon from 538

Use [538's detector and endpoint argument](../538-horizon/).
Supply the first peak at n/2 with measured
height F. No protocol that sends this height
and **any** one later unmodified measured
peak can recover every even count above
an arbitrary floor. This remains true
with unlimited observation.
Choosing the first peak or sending its
index or other information is outside this
statement.

Here is the transfer to 538, including the
case of a peak close to the gate. For the
unmodified ψ₀, let I₀ be the true brightness
at the camera. Take the same open intervals
at every offset q=1,…,floor(n/10) as in
[538's construction](../538-horizon/PLAN.md#construct-a-larger-list-of-candidates),

    F exp(−s/2) ± .5 n^(−3/2),
    ks+(ξ/2)sin(2s/R)=πq.

For any simultaneous choices of heights
in those intervals, 538 realizes them on
the full swings with first height F and a
continuous error η₀ costing at most

    n^(3/2) ‖η₀‖∞ ≤ .5 + 220000 F R²/√n

through time 16. The list includes swings
that might not trigger. Every complete
later report through that time belongs to
the chosen list. Use (1) for this same ξ
and let I be the new true brightness.
Uniformly on [0,16], |I−I₀|=O(n⁻¹⁰).
The continuous sensor error

    η(t)=η₀(t)+I₀(t)−I(t)

has scaled cost at most the previous bound
plus O(n^(−17/2)), strictly below one for
large n. Consequently the entire measured
trace through 16 is **identical**. This
preserves the gates, the first peak and
the chosen values even in cases arbitrarily
close to a threshold. Extend the error
continuously afterwards within the budget.

There is no .10 crossing after 4.7, and
at 16 the trace is already below .04 by
the same bound 1.01² exp(−8) plus the
sensor allowance. Thus no incomplete
return can add a new choice after 16.

For any proposed reader let Sₙ be the set
of last heights giving answer n at first
height F. If none of the open intervals
for one n,ξ lies entirely in Sₙ, choose
a value outside Sₙ in every interval.
Our construction then defeats even a
selector that knows n and the entire future.
Thus the same open-interval containment
condition as in 538 is necessary. The
centers and their dependence on ξ are
unchanged. In particular the open sets
where a center lies in the interior of Sₙ
cover the full ξ interval. This uses no
regularity of the choice of α in ξ.

Apply 538's length comparison starting at
an even floor N large enough for both
proofs. The required length grows per
doubling block as

    .60 log(2)/(1+.60/N) − 1.2·.0032,

which exceeds the available growth
.5 log(2). Enough blocks give a contradiction.
This removes the time limit at arbitrarily
large counts. The unspecified floor here
prevents asserting the same explicit finite
count range as in the time-limited result.

## Verification and a sensitivity test

All eight [partial sums](tests.csv) and ten
[controls](controls.csv) passed both checks.
In the scalar equation alone vary the
forcing coefficient ρ. The unique zero of
S(ρ) is about .515299 at l=0 and 1.525238
at l=±2. Thus changing that coefficient
can reverse the sign. The actual coefficient
1/4 is separated from both zeros. The controls
do not change the wave equation.

The [driver](tail.py) propagates rational
intervals for the coefficients using a
10⁻⁶⁰ bracket on λ. For S(ρ)=A+ρB it
bounds the tails of A and B separately
after index 30 by twice the next majorant
(j+2)4ʲ/(j!)², since subsequent ratios
are below 1/2. For B it uses the decreasing
function z/(z²+ω²) on z≥λ+1/2>|ω|.

The [checker](check.py) works exactly in
the field of rationals extended by √17,
using

    cⱼ=(−4)ʲ/[j! ∏ᵣ₌₁ʲ (4λ+r)].

It brackets A and B between partial sums
through 21 and 20. Both alternate with
decreasing magnitudes from index two on.
For A the increase in zⱼ−1 costs at most
1+.5/.65, while the coefficient loses a
factor of at least 3(.65+.75). For B both
factors decrease in magnitude. Both checks
give A<0<B and bound the root by −A/B.
Tables round at 10⁻¹². The partial sums
round down and the limits and roots round
both ways.

Both scripts also check constants for the
propagator, contraction, base derivative
and brightness bounds. The passage to the
averaged equation, the existence of tuned
waves and the transfer to 538 are analytical.
No simulated late-time trace enters the proof.

    python -B tail.py
    python -B check.py --details
