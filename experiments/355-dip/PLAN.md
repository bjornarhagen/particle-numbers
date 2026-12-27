# 355 · A sharp energy threshold between zero and one turn

[156](../156-persist/) protects an existing turn on
the ring of length 8π when the energy drops below
.939. [170](../170-settle/) gives the final shape.
What if the energy is higher? Can an arrow at zero
grow back into a wave with a turn? What should the
observer measure at a thin neck?

## Predictions

Keep the damped equation of 170,

    u_tt + γ u_t = u_xx + (1−|u|²)u,     γ>0,     L=8π,
    E = ∫ [ (|u_t|²+|u_x|²)/2 + (1−|u|²)²/4 ] dx.

Use arbitrary periodic H¹ fields and L² velocities.
All norms here use integrals, without division by L.
The assertions are about continuous space. No new
pilots or input tables.

* Predict exactly one **nonuniform stationary dip**
  below energy 1.25, up to translation, phase and
  reflection. Its magnitude falls to a single
  minimum a between .19 and .21. Its winding is
  +1 or −1. Its energy E* is between 1.15 and 1.17.
* Predict E* is the **exact least peak energy**
  on a continuous path from a constant unit wave
  to either uniform one-turn equilibrium. Here
  least means infimum. The same number suffices
  for paths in the field alone or with velocity.
* At any instant with E<E*, predict the final
  winding by the following table. An upper bound
  strictly below E* suffices for this test.

| Observation now | Final winding |
| --- | --- |
| Minimum radius greater than a and winding nonzero | Same winding, necessarily +1 or −1 |
| Everything else, including any zero | 0 |

* At E=E* the same rule holds **except** when the
  minimum equals a and winding is nonzero. In that
  case the wave is already the stationary dip,
  including zero velocity. It keeps its winding.
* If E ever goes below 1.25, predict convergence
  to a single stationary profile. For E≤E* the
  rule distinguishes the final families. Above
  E* and below 1.25 we give the possibilities,
  without a general decision between them.

A camera using the test needs an energy bound, the
minimum radius relative to a, and the winding when
the radius test calls for it. Energy includes the
velocity and the spatial gradient. The test can
apply at launch or at any later snapshot. It gives
no common settling time, and gives no early answer
for the high-energy starts of [351](../351-pulses/).
We will also spell out what the split-fraction
family would imply **if** both protections in 351
hold.

## What compactness gives without the lower barrier

Energy is continuous in H¹×L² and satisfies

    E(t₂)−E(t₁) = −γ ∫_{t₁}^{t₂} ‖u_t‖² dt.

For completeness, the usual smooth calculation
extends to these data. Write the equation with
+u on the left and R(u)=2u−|u|²u on the right.
The homogeneous damped equation with this mass
has a strongly continuous contraction on H¹×L².
Indeed solve each Fourier oscillator, sum its
decreasing quadratic energy and use density of
finite sums. Integrate the homogeneous operators
applied to (0,R(u)) in time for the inhomogeneous
equation. The map R is locally Lipschitz from H¹
to H¹ by the product rule and one-dimensional
embedding. On any bounded ball the integral map
is a contraction on a sufficiently short time
interval, mapping a ball about the initial free
wave into itself. This gives local existence,
uniqueness and continuous dependence, including
the velocity. Higher regularity for smooth data
follows by spatial differentiation on finite
intervals (the linearized force coefficients
stay bounded on bounded H¹ sets). Equivalently
approximate by Fourier truncations of the data
and nonlinearity. The same contraction applies
with the projection, and the projected forcing
converges uniformly in L² on the compact image of
the local solution. This gives strong convergence
on each local interval. The truncated energy
identity is exact by orthogonality against the
truncated velocity. Passing to the limit proves
the formula above. Energy bounds H¹×L² since it
controls both derivatives and the integral of
(1−|u|²)², hence also ‖u‖². This proves continuation.

As in [170](../170-settle/PLAN.md#why-all-the-low-energy-waves-approach-this-family),
split off the homogeneous mass-one wave, which
decays exponentially in H¹×L² by the quadratic
estimate there. The remainder is bounded in H²×H¹
by the same estimate on its spatial derivative
with forcing R(u) bounded in H¹. Thus all sequences
of snapshots at times tending to infinity with
a common initial energy bound have convergent
subsequences in H¹×L². This needs no smallness.
For one trajectory, any such limit must be stationary.
Indeed the solution from it has constant energy
by continuous dependence and the existence of
the energy limit, so its velocity vanishes.
A stationary H¹ solution is smooth by its equation.

In particular if we can list all stationary energies
below a ceiling we know the possible limiting
energies of every trajectory starting below it.

## Which stationary waves can cost at most 1.25?

Write Q for a stationary field, r=|Q| and b=max r.
As in 170, integrating the equation against Q
gives E=(L−∫ r⁴)/4. Hence b⁴≥1−5/L>.8,
so b>.94 and B=b²>.89. At a maximum the
equation implies b≤1.

The spatial current Im(conj(Q) Q′) is constant.
If Q has a zero it is real up to phase by uniqueness
for the ordinary differential equation at that
point. It cannot have a double zero. It must
change sign at least twice on the circle and
reach the same absolute maximum b on every
excursion, by conservation of the stress

    |Q′|²/2 − (1−r²)²/4.

Indeed (1−r²)² is strictly decreasing up to b.
With F(r)=r−r³/3, two excursions already cost
at least 2√2 F(.94)>1.87. This uses

    r′²/2 + (1−r²)²/4 ≥ |r′|(1−r²)/√2

on each leg. Thus we can write Q=r exp(iθ)
with r positive. A constant radius forces a
uniform twist Q=√(1−κ²) exp(iκx+iφ) with
κ=2πm/L=m/4 and E=L(2κ²−κ⁴)/4. Only m=0,±1
fit under 1.25.

### A radial excursion carries more than half a turn

Suppose r is nonconstant. Write A=min r², ρ=r²,
C=2−A−B and j=|r² θ′|. Stress equality at the
extrema and the differential equation give

    2 j² = ABC,      (ρ′)²=2(ρ−A)(B−ρ)(C−ρ).

Here C>B. The right side must stay nonnegative
and a double turning root would take infinite
distance to reach, by separation of variables.
Thus j>0. The excursions are identical in radius
and all add phase in the same direction. Put
D=B−A and let P be one full radial period. With
ρ=A+D sin²t on the outward leg, integrals over
a period have the form

    ∫₀ᴾ g(ρ) dx = 2√2 ∫₀^{π/2} g(ρ) dt / √(C−ρ).

In particular the phase advance in absolute value
is

    Θ = ∫₀ᴾ j/ρ dx
      = π + j ∫₀ᴾ dx / [√C (√C+√(C−ρ))].                 (1)

To see this split 1/√(C−ρ) into 1/√C and the
difference. The first integral uses
∫₀^{π/2} dt/ρ=π/(2√(AB)) by the tangent substitution.

If there are q periods then 2π|m|=qΘ, so
2|m|−q≥1 and j≥π C/L=C/8. The angular energy
is π|m|j. Add at least one radial excursion.
Since √(2A)=2j/√(BC),

    E ≥ √2 F(.94) + (π|m|−2/√(BC))j
      ≥ √2 F(.94) + (π|m|B−2)/8.

The last inequality uses C≥B and positivity
of the multiplier. For |m|≥2 this exceeds 1.25.
Consequently |m|=1 and q=1.

### Only one dip has the required period and phase

Set

    k=√(A/2),       δ=C−B,      B=1−k²−δ/2,     C=1−k²+δ/2,
    D=1−3k²−δ/2,   z=δ+D sin²t.

Reverse t in the integrals. Then z=C−ρ and the
two required equations are

    L=P=2√2 ∫ dt/√z,
    π=k√(B/C) (L−I),       I=2√2 ∫ dt/(√C+√z).           (2)

All t integrals here run from 0 to π/2. The phase
equation follows from (1) with j=k√(BC).
Since B>.89, C<1.11 and I≤π√2/√C, every solution
in question has 1/8<k<1/5.

Fix k in this closed range. The period decreases
strictly in δ, diverging at zero. By δ=.001 it
has fallen below L. Indeed D>.87 there, and
sin t≥2t/π. Split the integral in u=2t/π
at 1/32 and bound the two pieces to get

    P ≤ π√2 (√1000 / 32 + (log 32)/√.87) < 8π.

Here log 2<.7 by the exponential series. There
is a unique differentiable δ(k) and

    0 < δ′=6k ∫ sin²t z^(−3/2) dt
                  / ∫ (1−sin²t/2) z^(−3/2) dt ≤12k.

On this curve B>.959 and C≥.96. Thus

    (log(k√(B/C)))′ ≥ 1/k − 6k/B > 3,
    I′ ≤ π√2 (k/C)(1/√C + 3/√D) < 5.

The first bound uses B′≥−8k and C′≤4k.
The second uses C′≥−2k
and z′≥−6k sin²t. Since L−I>20, the right
side of the phase equation strictly increases.
It is below π at 1/8 and above π at 1/5.
The unique solution reconstructs a smooth
stationary wave. For example start with Q(0)=√A
and Q′(0)=i j/√A. The simple turning roots turn
the radial velocity around, the period is L and
the net phase advance is 2π. The other sign is
obtained by reflection.

For this solution k≤√(C/B)/(8−√2/√C)<.154,
so A<.05 and D>.928. In fact 0<δ<ε=10⁻⁶.
At δ=ε and this k, √D sin t≥.95t on [0,1/4]
by sin t≥95t/96. On the rest integrate 1/sin t
and use cot(1/8)<8. This gives

    P ≤ 2√2 ((20/19) asinh(237.5) + (25/24) log 8)
      < 2√2 ((20/19) 6.2 + (25/24) 2.1) < 25.

For the asinh bound the first 17 terms of the
positive series give exp(6.2)>476.

### Brackets with elementary functions

Put a=√A and let E* be this wave's energy.
Substitute x=√(ρ−A) and write

    w(x)=√((D−x²)/(D+δ−x²)).

Use the stationary energy identity, splitting
off the plateau B² from ρ², and subtract j/B
from the angular speed. This gives

    E*=2π(1−B²)+(1/√2)∫ (A+B+x²) w dx,
    2π=√(C/B) [8πk+2√2 k ∫ w dx/(A+x²)].

Both integrals run from 0 to √D. To control
the small correction, put D₀=1−3k² and define

    q(k)=8πk−π−2 atan √(2k²/D₀),
    E₀(k)=2π(2k²−k⁴)+(2√2/3)√D₀.

These are the right sides above at δ=0,
subtracting 2π in the phase comparison.
We claim

    −5ε < q(k) < 10ε,    E₀(k)−15ε < E* < E₀(k)+7ε.        (3)

Indeed 1−w ≤ δ/(D+δ−x²). Its integral is at
most the integral of ε/(D+ε−x²), which equals

    ε log((√(D+ε)+√D)²/ε) / (2√(D+ε)) < 9ε.

Here exp(16)>7⁸>4,000,005. Dividing by A+x²
in the integral and using partial fractions gives

    ∫ (1−w) dx/(A+x²) ≤ (9ε+δπ/(2√A))/C < 18ε/.96.

Thus the lost phase from w costs less than 9ε,
using 2√2 k√(C/B)<.44. With w replaced by
one the integral term in brackets is
π−2 atan √(A/D). Going from D₀ down to D
costs less than .2ε after the outside factor,
by differentiating this angle in D. The
increase from the outside factor alone on
the uncorrected phase costs less than 5ε
since √(C/B)−1<.53ε and 8πk+π<8.
This proves the phase bounds, with the two
losses on the same side.

In energy the lost integral from w is less
than 13ε by A+B+x²≤2B. With w replaced by
one the full integral contribution becomes
(2√2/3)(1−δ/2)√D, less than ε below its
value at δ=0. The plateau term increases
by less than 7ε. This proves (3). On the
interval [1/8,.154] direct differentiation
gives q′>20 and 0<E₀′<4. In particular E*<1.25
even using the right endpoint for the upper bound.
This completes the stationary list.

## Why a neck of exactly this radius matters

We now return to arbitrary periodic fields. Fix
the dip's minimum a and A=a². Denote its maximum
squared by B*. Suppose a wave has minimum a and
nonzero winding. We will show

    E ≥ E*,    with equality only for the stationary dip.

Use the present B=max r², which may be arbitrarily
large. For A≤B≤B₀=1−A/2 set C=2−A−B and

    j=j(B)=√(ABC/2),    W_j(r)=(1−r²)²/4−j²/(2r²).

Then

    W_j(r)−W_j(a)=(r²−A)(B−r²)(C−r²)/(4r²).

Complete the angular square with current j and
the sign of the winding. Since ∫θ′=2πm, this gives
at least 2πj plus the radial energy with potential
W_j. Discard the kinetic energy and use

    r′²/2 + W_j(r)−W_j(a) ≥ |r′| √(2(W_j(r)−W_j(a))).

The wave must go from a to √B and back. Integrate
on the two arcs between the extrema, obtaining

    E ≥ H(B) = 2πj + L W_j(a)
               + 2√2 ∫_a^{√B} √(W_j(r)−W_j(a)) dr.

For B≥B₀ instead use j(B₀). The double root makes
the radicand nonnegative all the way to infinity,
and the same proof gives E≥H(B₀).

We show H has its unique minimum at B*. It is
continuous on the closed interval and inside it

    H′(B) = (j′j/A)(T(B)−L),
    T(B)  = 2πA/j + 2√2 ∫ (1−A/ρ) dt / √(C−ρ),
    ρ=A+(B−A)sin²t,     0≤t≤π/2.

Differentiate the integral with respect to B.
The endpoint term vanishes and the inverse
square roots at the ends are integrable. For
example factor the radicand as above and use
the substitution for ρ to move to fixed limits,
or bound the moving end's extra integral by
O(|ΔB|^(3/2)) and use the difference of squares
on the common part. At B* the two equations
P=L and Θ=2π give T(B*)=L.

Here j′/j=(1/B−1/C)/2>0. For B≤.9 we have

    2πA/j≤2π/√(1−A)<6.5,      C−B≥.15,

so T≤6.5+π√2/√.15<L. For B≥.9 the first term
decreases at rate at most 6.5(1/.9−1/1.1)/2<.67.
The integrand increases everywhere inside the
t interval. Just differentiating its factor
1/√(C−ρ) on [π/4,π/2] contributes more than

    2√2 (π/4)(1−.05/.45)(1.5)/2 > 1.4

to T′, using ρ≥.45 and C−ρ<1 there. Thus T
crosses L strictly once, which proves the claim
since equality H(B*)=E* holds on the dip.

For equality in the full estimate B=B* and
the velocity is zero. The angular speed must
be ±j/r² with winding ±1. On each of the two
arcs the radius must be monotone, by equality
in weighted total variation with the weight
positive in the interior. It must have speed
√(2(W_j(r)−W_j(a))) in absolute value. The two
traversals already take P=L, by separation in
the interior and passage to the endpoints.
There is no room to wait at either end. This
recovers exactly the stationary dip.

## Reading the winding below the threshold

Suppose E<E*. Every limiting state is one
of the uniform equilibria on our list. They
all have minimum greater than a and energy
below .939. Thus at late times the wave has
minimum greater than a, and [170](../170-settle/)
gives convergence to one of these equilibria.

For each nonzero integer m consider the open
set with minimum greater than a and winding m.
Its boundary lies at minimum a with winding m,
since winding is locally constant wherever
the field avoids zero. Crossing this boundary
is impossible with E<E*. The test in the
predictions follows. In particular a field with
a very thin neck, even if it turns around zero,
cannot keep that turn forever at this energy.
A wave with an actual zero must end with no turns.

At E=E* the only admissible boundary points
are stationary dips. Any other state with
this energy loses energy on every positive
interval from launch. Indeed equality in
dissipation would make it stationary. By
continuity one can apply the strict test
immediately after launch, with unchanged
membership in the nonzero winding sets.
For a minimum equal to a and winding zero
this uses stability of winding near a positive
minimum. This proves the equality case as well.

## Convergence when the limiting energy equals E*

For an initial or later energy below 1.25 the
only case left is approach to the dip family.
Compactness gives distance tending to zero
in H¹×L². The sign of the winding then stays
fixed since the dip has positive minimum.
We justify convergence to **one** member.

Write V for the energy at zero velocity. At
a dip Q the real Hessian on two-component fields is

    M=−∂xx+(|Q|²−1)Id+2Q⊗Q.

Its periodic kernel is exactly the span of iQ
and Q′. To see this take the local four-parameter
family of stationary ODE solutions obtained
by varying phase, translation, k and δ, without
imposing periodicity. Use the minimum as initial
point and the fixed sign of current. These
parameters give independent variations of the
four real initial data. Phase changes the angle,
translation changes radial velocity by a nonzero
amount since the turning root is simple, k changes
the minimum and δ changes current at fixed k,
as BC=(1−k²)²−δ²/4 and δ>0. Their derivatives
therefore span all solutions of the linearized ODE.

After the radial period the data have rotated by
the signed phase advance. Differentiating this
identity at the dip shows that a variation is
periodic only if the first variations of P and Θ
both vanish, by independence of the phase and
translation directions. This forces the k and δ
variations to vanish. Indeed P decreases with
strictly negative derivative in δ, and Θ has
strictly positive derivative along P=L as
proved for (2).

If w is H¹-orthogonal to the two kernel vectors,

    ‖w‖_{H¹} ≤ C ‖Mw‖_{H⁻¹}.

Otherwise take a sequence of unit norm with
Mw→0. A weak H¹ and strong L² limit lies in
the kernel and in its complement. Thus it
vanishes, and pairing Mw with w forces
‖w′‖₂→0 as well, a contradiction. Here and
below C denotes a finite bound, uniform on
the dip family by the symmetries.

For u near this family choose a nearest Q in
H¹ by compactness. Then w=u−Q has the required
orthogonality. Expanding V′ at Q with a quadratic
remainder and absorbing it gives

    ‖w‖_{H¹} ≤ C ‖V′(u)‖_{H⁻¹},
    |V(u)−E*| ≤ C ‖V′(u)‖²_{H⁻¹}.

Finally set v=u_t, J=(1−∂xx)⁻¹ and for a
small fixed η>0 use

    G=E−E*+η ⟨V′(u),Jv⟩.

For late times G tends to zero. Its derivative is

    G′=−γ ‖v‖² + η [ ⟨V″(u)v,Jv⟩ − ‖V′(u)‖²_{H⁻¹}
                     − γ ⟨V′(u),Jv⟩ ]
      ≤ −c (‖v‖² + ‖V′(u)‖²_{H⁻¹})

for some c>0. Here V″(u) maps L² to H⁻²
with bounded norm on bounded H¹ sets. Thus
the first pairing costs at most C‖v‖², and
the last is controlled by the product of the
two norms. One can differentiate on smooth
solutions and pass to the integrated identity
by continuous dependence. Consequently G≥0
late and G≤C(‖v‖²+‖V′(u)‖²_{H⁻¹}) there.
It decays exponentially. Summing the bounds
on ∫‖v‖ over successive unit intervals from
Cauchy–Schwarz gives a finite sum. The field
converges in L², hence the state converges in
H¹×L² by precompactness and the stationary
limit property.

For the strict cases above we used 170, which
states its result with smoothness assumptions.
At any strict checkpoint below .939 we can
approximate the data by smooth data also below
.939. The argument of 170 from such a checkpoint
uses only the energy test, smoothness and the
equation. In particular the final modulation
estimates require no constant initial field.
Its uniform exponential bound thus applies to
all the approximations with the same winding. Take a
subsequence of their limiting phases and use
continuous dependence at each finite time to
pass this bound to the energy-space solution.

## A path between different turns

Any continuous H¹×L² path from a stationary
constant of unit radius to either uniform
one-turn equilibrium must reach energy at
least E*. The latter endpoint is inside the
corresponding open set above, and the former
is outside its closure.

To show this is sharp, first give a path
strictly below 1.25. Take x in [−L/2,L/2]
and use the even radii

    r_t(x)=tanh(|x|/√2+atanh t),      0≤t<1,      r₁=1.

Here t is a path parameter. Keep velocity zero.
Go from t=1 down to t=0 with phase zero,
then return to t=1 with phase starting at
zero at the left endpoint and satisfying

    θ′=2π/(I_t r_t²),
    I_t=∫ dx/r_t²=L+2√2(1/t−1/b_t),    b_t=r_t(L/2).

Use conjugation for the negative turn. Derivative
jumps at the center and seam are allowed in H¹.
At t decreasing to zero the phase tends to 0
or 2π away from the center, and the angular
gradient energy 2π²/I_t tends to zero. Thus
the two portions join continuously in H¹ by
dominated convergence on the other terms.
At t=1 shrink the radius to √(15/16) and
adjust the constant phase as needed. This
only decreases or preserves energy by the
uniform twist energy formula at fixed slope.

The radial energy is √2(F(b_t)−F(t)) by
integration on the two legs. Since exp(16)>7⁸,
1−ε≤b_t≤1 and 1/b_t≤1+ε. Thus the energy on
the return is bracketed by

    A(t)=√2(F(1−ε)−F(t))+2π²/[L+2√2(1/t−1)],
    B(t)=√2(F(1)−F(t))+2π²/[L+2√2(1/t−1−ε)],

with angular term zero at t=0. The finite
checks below test the strict ceiling 1.25.

If this ceiling holds, evolve the path by
the damped equation. Its endpoints stay
fixed. Every point eventually has energy
below E*+h for any h>0 by the stationary list
and compactness. The same time works on a
neighborhood of that point by continuity,
and all later times still work by dissipation.
Take the maximum over a finite cover. This
gives paths below E*+h for every h>0, proving
the sharp upper bound. Discarding velocities
only reduces energy, so this also works for
paths of fields alone.

## What this would force between the block examples

This part assumes the simultaneous protections
in [351](../351-pulses/). The forced zeros at
fixed times below use no dip calculations. The
limiting energy and signed statements also need
the stationary proof. Vary the division
point λ of [171](../171-split/) continuously
from 0 to 1. The endpoints both give a single
pulse and λ=1/2 gives equal halves. At the
endpoints dominated convergence gives L²
continuity of the velocity as a pulse vanishes.
At every time T≥7π the signs of the two outcomes
would force a zero somewhere in the field for
at least one λ in **each** open half of the
parameter interval. Otherwise winding would
be constant along that half including endpoints.

Any limit of these parameters as T→∞ could
never have energy below .939. A strict checkpoint
persists in a neighborhood and excludes all
later zeros by 156. The limits must be interior
to their respective halves because all three
known parameters have such checkpoints. Thus
at least two distinct parameters have limiting
energy at least E* by the stationary list.
If either ever drops below 1.25 it must converge
to a dip. This does not prove arbitrarily late
zeros at any one fixed λ.

There is also a signed statement. In each half
take a boundary point of the relatively open set
of parameters that eventually have energy below
.939 and winding −1 there. It too never has
energy below .939, since any such checkpoint
makes its winding locally constant at that
time and forever after. If its energy ever
falls below 1.25 it must converge to the
**negative** dip up to phase and translation.

To justify the last sign, suppose the boundary
trajectory approached the positive dip family.
Take times t_n→∞ and parameters in the negative
set sufficiently close to track it at t_n, by
continuous dependence. The states there have
energy tending to E*. They must later enter
the open set of minimum greater than a and
winding −1. The first boundary crossing for
that entry costs at least E*. Before it they
must leave any sufficiently small fixed tube
about the positive family, since winding is
+1 throughout that tube. At first exit after
t_n, energy therefore tends to E*. The exit
states are precompact by the common launch
energy bound and the times tending to infinity.
A limit has energy E* at the prescribed positive
distance from the positive family, and winding
+1. It cannot be stationary by the list. Hence
at some small positive time it has energy
strictly less than E*, still with winding +1.
The same holds for the exiting trajectories
along a subsequence, precluding their eventual
negative winding by the strict rule. This proves
the signed assertion without a uniform bound
on the waiting time.

## Finite tests before scoring

Use standard Python with integer or rational
bounds. No input files. Write two tables.
Bracket π in the driver with
π/4=4 atan(1/5)−atan(1/239) and in the checker
with π/4=atan(1/2)+atan(1/3), by alternating
series. Both identities follow by angle addition
in the first quadrant. Use integer square roots
with outward rounding. Enclose elementary
functions with errors below 2⁻¹⁵⁰ before the
final arithmetic, tightening if needed.

* In `bounds.csv` bracket the roots of
  q(k)=−5ε and q(k)=10ε at consecutive integers
  on the k grid with step 2⁻³⁰, by strict signs.
  Keep both brackets in [1/8,.154]. Store also
  the outward lower bound from the first pair
  and upper bound from the second for a=√2 k
  and E* via (3), as integer billionths, rounding
  out once on these final expressions. Predict
  the resulting widths below 2·10⁻⁶ and 30·10⁻⁶
  respectively, in addition to the ranges above.
  Use bisection and the alternating atan series
  in the driver. The independent check at each
  endpoint for target r uses the sign of

      sin z − √(2k²/D₀) cos z,      z=(8πk−π−r)/2,

  by alternating Taylor bounds. Here |z|<1/2
  so cos z is positive and the comparison is
  equivalent. Recheck the radius and energy
  rounding independently.
* In `path.csv` split [0,1] into 1024 equal
  intervals. For each store an outward lower
  sample A at the left endpoint and an upper
  bound on B using its decreasing radial term
  at the left and increasing angular term at
  the right. Use integer billionths as above.
  Independently recheck by writing the angular
  term with t in the numerator. Predict the
  largest lower sample and largest upper bound
  both lie between 1.21 and 1.22. In particular
  the upper bound should be strictly below 1.25.
* Also test thin-neck examples with t=1/10000,
  using both signs and |m|=1,7. Multiply the
  angular term by m², verifying energy below
  the lower estimate for E*, with positive
  minimum below a and energy above .939.
  Predict all these present turns will be lost.
  In contrast check the uniform twists with
  |m|=1 are strictly below E*, with minimum
  above a, and |m|=2 already exceed 1.25.
  Recheck the elementary numerical margins
  used for the period and stationary estimates.

Report failed predictions even if the main
classification survives them. A failed ceiling
test would leave the proposed upper path
argument incomplete. These tables do not
simulate the dynamics, test all parameters
of 171, or replace review of the proofs.
