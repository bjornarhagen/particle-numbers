# 410 · What lies between one and two surviving turns?

The two dips in [392](../392-crossover/)
can move together or apart. Together
they leave zero or two turns. Apart they
leave one by [405](../405-slip/). When
the two motions compete, does the final
shape change at just one setting? Can a
wave linger at another shape before it
settles?

We predict a **nonempty, countable set
of changes on each of four arcs**. Any
accumulation of distinct changes requires
a strictly higher energy level. We give
three possible levels in total. The
highest one attained has only finitely
many settings. We leave the actual
locations and the number of changes open.

## Choose comparable motions

Use the complex wave on the ring of
length L=16π,

    u_tt + u_t/2 = u_xx + (1−|u|²)u,
    E = ∫ [ (|u_t|²+|u_x|²)/2 + (1−|u|²)²/4 ] dx.

Use two copies Q of the positive dip of
[355](../355-dip/). The stationary energy
is 2E*, where E* is between 1.16 and 1.17.
The two shortest arrows at 0 and 8π are
real and positive. Write X=(u−Q,u_t)
in H¹×L², with real scalars, and use
the growing states G_C,G_B of [392](../392-crossover/PLAN.md#data-and-predictions)
normalized to have first field value one
at x=0. The field values at 8π are one
and minus one respectively. Write λ and
Λ for their growth rates, 0<λ<Λ<2λ.

On each arc fix signs σ,τ in {−1,+1}
and take 0≤a≤1. Use the pure launches

    X(0)=c G_C+b G_B,
    c=σ(1−a) exp(−λT),       b=τa exp(−ΛT).               (1)

Use large T and reset the clock to s=t−T.
At s=0 the two linear sizes add to one.
The genuine motion need no longer be
linear then. The ratio of [392](../392-crossover/)
in the interior is

    |b|/|c|^(Λ/λ) = a/(1−a)^(Λ/λ),

strictly increasing from zero to infinity.
Thus a picks the relative scale without
a time shift depending on a.

### Two versions of the prediction

The first version uses the **complete
limiting motions**. In the shifted clock
they satisfy

    X(s) = σ(1−a) exp(λs) G_C + τa exp(Λs) G_B
                       + O(exp(2λs))    as s→−∞.           (2)

The second version uses the **pure launches**
(1) for each fixed sufficiently large T.
Each version has its own final profile
as a function of a. A change means a
point where that function is discontinuous
in the state norm. We predict the following
for both versions.

* Every motion converges to **one** of
  thirty stationary profiles listed below.
  These are the possibilities below energy
  2E* with reflection symmetry. We do not
  claim every one occurs.
* Near a=0, the final profile is a uniform
  twist of winding +2 for σ=+1, a constant
  of unit length for σ=−1. Near a=1 it is
  a uniform twist of winding +1. These
  neighborhoods can be fixed independently
  of all sufficiently large T.
* The changes form a nonempty compact
  countable subset of (0,1). At each
  change the profile is nonuniform and
  its energy is a **strict local maximum**
  of the final energy. In increasing order
  the allowed energies belong to a one-turn
  dip, a two-turn dip and a standing wave
  with two zeros. The latter is a scalar
  real wave times one fixed complex phase.
  Turns here for a dip mean the absolute
  value of its winding. A stationary zero
  leaves the winding undefined.
* On each arc with σ=+1, at the first
  boundary of the initial +2 outcome the
  limit must be a **positive-winding
  two-turn dip** or the standing wave.
  There are motions settling to the
  initial uniform outcome that spend
  arbitrarily long near that nonuniform
  profile first. Analogous long waits
  occur at the edge of each of the other
  endpoint outcomes.
* There are settings with a zero at
  arbitrarily late times, including at
  one of the two original centers. This
  permits varying the setting with time.
  We make no assertion of infinitely many
  zeros at a single fixed setting.

These are changes of final **profile**.
Two nearby profiles of different types
can have the same winding. We prove no
monotonicity of the final winding. For
general small launches without reflection
symmetry we give a transfer of the
uniform outcomes, below.

## Why both versions give continuous curves at a fixed time

Reflection here means

    u(t,x) = conj(u(t,−x)).

Use it for both components of the state.
The equation preserves this closed real
subspace. Q,G_C,G_B are fixed under it
by [392](../392-crossover/PLAN.md#a-reversal-before-the-dips-separate).

On this ring [355's compactness argument](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier)
applies. Local existence, continuous
dependence and continuation in the state
space hold at any finite energy. For
each motion the energy decreases at
rate ‖u_t‖₂²/2, in the integrated sense.
States sampled at times tending to
infinity, even from different initial
states of bounded energy, are precompact.
Every limit point **of one fixed motion**
is stationary. Indeed the solution from
that point has constant energy. With
varying initial states precompactness
alone gives no such conclusion.

### Analyticity in the setting

Here and below analytic means locally
given by convergent real power series.
We describe why it holds, as small
changes in an analytic curve will be
important later.

Write S(s) for the linearized state
evolution at Q, and F(X) for the
nonlinear remainder in the state
equation. By [392, (2)–(3)](../392-crossover/PLAN.md#two-growing-terms-in-the-nonlinear-estimate),

    ‖S(s)‖ ≤ C exp(Λs)   for s≥0,
    F(X) = (0,−2(Q·w)w−|w|²Q−|w|²w),     w=u−Q.

The dot denotes the real plane product.
The polynomial extends by complexifying
the real coordinates, using the bilinear
dot product in every term. By the H¹
embedding it has size O(h²) and Lipschitz
constant O(h) on balls of radius h≤1,
also in the complexified space.

Write Z(s,a) for the sum of the first
two terms in (2). For s≤s₀<0 solve

    X(s)=Z(s,a)+∫_{−∞}^s S(s−r) F(X(r)) dr                 (3)

in the norm sup exp(−λs) ‖X(s)‖ of
weighted continuous functions. The norm
of Z is uniformly bounded even for complex
a within distance one of [0,1]. Take a
ball of fixed radius greater than twice
this bound. The integral has size
O(exp(2λs)/(2λ−Λ)) pointwise there and
Lipschitz constant O(exp(λs₀)) in the
weighted norm. Thus at a fixed sufficiently
negative s₀ the map contracts into the
ball. Its iterates from zero are polynomials
in a with values in this space. Their
uniform limit is analytic around every
real a in the interval. Indeed on any
closed disk inside the complex domain,
the power coefficients about its center
are given by the Cauchy integrals on
its circle. The integrals converge and
the uniform geometric bounds give the
series for the limit on smaller disks.

This solution satisfies (2). Any real
solution with (2) satisfies (3) by
starting its integral formula at s₁
and sending s₁ to −∞, since
exp((2λ−Λ)s₁)→0. Far enough back it
belongs to the contraction ball, giving
uniqueness. Continue in real time to get
the complete motion. At every **fixed**
later time the state depends analytically
on a. This holds for (1) as well. Indeed
the same finite-interval contraction as
in 355 works on short time intervals in
the complexification near bounded data.
Its iterates with analytic initial values
are analytic by bounded integration and
polynomial operations. Use the same
uniform-limit argument. Cover the real
trajectory up to the chosen time by
finitely many such steps, shrinking the
complex parameter disk if needed. This
requires no analytic dependence of the
solution on time.

### Shifted convergence and energy

Uniformly on compact s windows, (1)
converges to (2) as T→∞, uniformly in
a. In fact the following extension
works. Use the real projections c,b
defined by [392](../392-crossover/PLAN.md#data-and-predictions).
Allow arbitrary launch states with

    c exp(λT) → σ(1−a),       b exp(ΛT) → τa,
    ‖X(0)‖ ≤ K exp(−λT)                                    (4)

for a fixed K. For s=t−T sufficiently
negative from launch onward the linear
solution is

    c exp(λt) G_C + b exp(Λt) G_B
                   + O(exp(−λT) exp(λ_A t)),

where the third rate λ_A<λ. The full
state has a further O(exp(2λs)) error
by the same bootstrap as 392 using
exp(λs) for the common upper scale.
Indeed the linear bound is O(exp(λs))
and the integral of its squared scale
costs at most exp(2λs)/(2λ−Λ) as in
(3). In particular all these early
states still have winding +2.

At any fixed negative integer s the
physical time T+s tends to infinity.
By precompactness, diagonal selection
and continuous dependence, every
subsequence admits a further subsequence
converging on compact s windows to a
complete motion. The third linear
contribution tends to zero and the
bounds give (2). Uniqueness proves
convergence of the full sequence.
Compactness of [0,1] and continuous
dependence of (2) give the claimed
uniformity for (1) by taking convergent
subsequences of the settings.

For (2) the energy is strictly below
2E* at every finite s by dissipation
from −∞ and the nonconstant expansion.
For (1) this holds even at launch when
T is sufficiently large. Orthogonality
of P_C and P_B and their eigenvalues
−λ(λ+1/2) and −Λ(Λ+1/2) give

    E−2E* = −(λ c² ‖P_C‖₂²+Λ b² ‖P_B‖₂²)/4
                    + O((|c|+|b|)³).

The quadratic term dominates uniformly,
including both endpoints, because c,b
cannot both vanish.

## The stationary list

First consider all stationary profiles V
with energy below 2E*. Set r=|V|,
b₀=max r and B=b₀². By the stationary
equation and [355](../355-dip/PLAN.md#which-stationary-waves-can-cost-at-most-125),

    E=(L−∫r⁴)/4,       B² ≥ 1−4E/L > .8,       b₀≤1.

Hence B>.89 and b₀>.94. Constant radius
means

    V=√(1−k²) exp(i(kx+φ)),    k=m/8,
    E=L(2k²−k⁴)/4.

The allowed integers are exactly
m=0,±1,±2 by the energy ceiling.
Reflection forces the phase factor to
be ±1, giving ten profiles.

### Profiles with zeros

A zero forces a real scalar wave up to
phase, with simple sign changes by
uniqueness of the stationary equation.
All excursions between zeros reach the
same length b₀ by the stress integral.
With F(r)=r−r³/3 each excursion costs
at least √2 F(.94) by the radial
estimate in 355. The number is even,
hence exactly two. They have the same
length 8π.

For the positive scalar excursion let
ρ=r², C=2−B. Then

    (ρ′)²=2ρ(B−ρ)(C−ρ).

The case B=1 would take infinite length
to reach the maximum. With ρ=B sin²t
the excursion has length

    2√2 ∫₀^{π/2} dt/√(2−B−B sin²t).

This increases with strictly positive
derivative from π to infinity for B
between zero and one. Thus the scalar
profile is unique up to translation and
sign. Reflection forces either a real
even profile with extremum at 0, or an
imaginary odd one with a zero there.
Indeed the value at zero must be real
and the derivative imaginary. Allowing
both signs in each case gives four
profiles. Write E_Z for their energy.

### Dips of positive radius

Suppose r>0 varies. Write ρ=r²,
A=min ρ, C=2−A−B and j for the absolute
spatial current. As in [355](../355-dip/PLAN.md#a-radial-excursion-carries-more-than-half-a-turn),

    2j²=ABC,     (ρ′)²=2(ρ−A)(B−ρ)(C−ρ),     A<B<C.

In particular j>0. Since A+B+C=2,
j≤2/√27<.39. Let m be the absolute
winding now, and q the number of radial
periods. The phase split (1) of 355
and the radial and angular energies give

    2m>q,        j ≥ (2m−q) C/16,
    E ≥ q√2 F(.94) + (πm−2q/√(BC))j.                       (5)

Indeed the phase beyond π per period
is at most j times the period divided
by C. The angular energy is πmj. At
the short end of each excursion the
radial estimate loses at most
√(2A)=2j/√(BC).

Use √2 F(.94)>.93 and 2/√(BC)<2.25.
For q≥4 the cost per period is above
.93+(.5π−2.25)·.39, already too much.
For q=3 use m≥2 to get more than
.93+(2π/3−2.25)·.39 per period.
For q=1 or 2 and m≥3, the second
bound on j in (5) gives

    E > .93q + (3π−2.25q)(6−q)·.89/16 > 2.34.

For q=2 and m=2 the field itself
repeats on each 8π period since the
phase advance is exactly 2π. Its energy
there would be strictly below E*,
impossible for a varying radius by 355.
Thus q=1 and m is one or two.

### One dip of each winding magnitude

Write

    k=√(A/2),      δ=C−B,      B=1−k²−δ/2,    C=B+δ,
    D=B−A,         z=δ+D sin²t.

With integrals from 0 to π/2 use the
period and phase equations of [355, (2)](../355-dip/PLAN.md#only-one-dip-has-the-required-period-and-phase)
with the new L and m,

    L=2√2 ∫ dt/√z,      I=2√2 ∫ dt/(√C+√z),
    (2m−1)π=k√(B/C) (L−I).                                 (6)

The previous bounds .89<B<C<1.11 and
I≤π√2/√C force 1/16<k<1/4.
For each k on the closed interval
there is a unique δ in (0,ε), ε=10⁻⁶,
giving the period. Indeed z increases
strictly with δ and the period diverges
at zero. At ε, D>.81. Split at
u=1/1024 with u=2t/π and sin t≥u.
The period is at most

    π√2 [1000/1024+(log 1024)/.9] < L,

using log 2<.7. In this argument and
the next, the auxiliary period equation
is considered also away from solutions
of the phase condition.

Along this curve B>.93, C≥.9375 and
D>.81. The differentiation in 355 gives

    0<δ′≤12k,        (log(k√(B/C)))′ ≥ 1/k−6k/B > 2,
    I′ ≤ π√2 (k/C)(1/√C+3/√D) < 6.

Since L−I>45, the phase expression
increases with strictly positive derivative.
At 1/16 it is below π and at 1/4 it is
above 3π. Both solutions exist uniquely
and give smooth periodic fields by
reversing the radius at the simple
turning points as in 355. Their energies
are checked below. Denote the minima
by a₁,a₂ and energies by E₁,E₂.

Allow either winding sign. With reflection
the minimum is at 0 or 8π because it is
unique on the ring. At zero the value
must be real and can have either sign,
fixing the overall phase. Conversely
these choices give reflection by ODE
uniqueness since zero is an extremum of
the radius. This gives sixteen profiles.

### Bound the three nonuniform energies

Here are generous common errors for
two small changes to [355's brackets](../355-dip/PLAN.md#brackets-with-elementary-functions).
Set

    D₀=1−3k²,        w(x)=√((D−x²)/(D+δ−x²)),
    q_m(k)=Lk−(2m−1)π−2 atan √(2k²/D₀),
    E₀(k)=L(2k²−k⁴)/4+(2√2/3)√D₀.

We use

    |q_m(k)|<32ε,      |E_m−E₀(k)|<32ε.                     (7)

In fact subtracting the plateau in
the energy and phase gives, with
integrals from 0 to √D,

    E_m=L(1−B²)/4+∫ (A+B+x²) w dx/√2,
    2πm=√(C/B) [Lk+2√2 k ∫ w dx/(A+x²)].

These are the same substitutions as
in 355. The integral of 1−w costs at
most

    ε log((√(D+ε)+√D)²/ε)/(2√(D+ε)) < 9ε

by bounding it by the integral of
ε/(D+ε−x²) and using exp(16)>7⁸.
Dividing by A+x² gives cost at most
(9+π/(2√A))ε/C<29ε, by partial
fractions with δ/(D+δ−x²) first.

The phase multiplier 2√2 k√(C/B)
is less than .72. With w replaced by
one the term after Lk in brackets is
π−2 atan √(A/D). Changing D to D₀
costs less than ε by differentiation.
Removing the outside factor costs less
than 9ε since √(C/B)−1<.54ε and
Lk+π≤5π. In energy the integral lost
to 1−w is below 13ε. With w replaced
by one this term equals
(2√2/3)(1−δ/2)√D, within ε of
(2√2/3)√D₀. The plateau correction
is below 13ε. This proves (7). Direct
differentiation gives q_m′>45 and
0<E₀′<13 throughout the k interval.

For the standing wave apply the same
energy comparison to one scalar
excursion with A=k=0 and length 8π.
Here too δ<ε. At δ=ε the period bound
of [355](../355-dip/PLAN.md#only-one-dip-has-the-required-period-and-phase)
at the split t=1/4 applies since D
is even larger than there. The period
is then below 25. The energy estimate
needs only the unweighted integral.
Consequently

    |E_Z−4√2/3| < 64ε.

Predict

    .09<a₁<.10,      .27<a₂<.29,
    1.04<E₁<1.06,    1.85<E₂<1.88,    1.88<E_Z<1.90.

The distinct uniform energies are zero,
between .38 and .40 for one turn,
and between 1.5 and 1.6 for two turns.
All six levels lie below 2E*. With the
checks this completes the list.

## What happens at long times?

In the reflection subspace there are now
only thirty stationary states below 2E*.
For each motion (1) or (2) all limit
points lie in this finite set. Thus it
converges in state norm to one of them.
Indeed at late times it stays inside any
chosen union of small disjoint open balls
around the set by precompactness. It
cannot move between them by continuity.
This step uses the reflection constraint
to fix phase and position.

### No neutral direction remains in that subspace

At a stationary field V the real spatial
operator is

    M=−∂xx+(|V|²−1)Id+2V⊗V.

Its form on H¹ is the second variation
of the energy with zero velocity. We
show that on the reflection subspace
there is no kernel.

* At a uniform twist with |k|≤1/4 the
  quadratic part in [392](../392-crossover/PLAN.md#the-outcomes-persist-near-equal-motion)
  is positive definite after removing
  the phase. In the frame of the twist,
  the imaginary variation is odd under
  reflection, so its mean is zero as
  required there. The same bound works
  with negative k.
* At a dip use the four initial parameters
  of [355](../355-dip/PLAN.md#convergence-when-the-limiting-energy-equals-e),
  phase, translation, k and δ. They give
  independent variations of the four ODE
  data at the minimum. The current changes
  strictly with δ at fixed k since
  BC=(1−k²)²−δ²/4 and δ>0. A periodic
  variation has zero first variations
  of period and phase advance, by
  differentiating the rotated return
  after one period. The phase and
  translation directions are independent
  because the radius varies. By (6) the
  period decreases strictly with negative
  derivative in δ and the phase has
  positive derivative at fixed period
  for positive winding, negative for
  negative winding. Thus only iV,V′ span
  the kernel. Both are sent to their
  negatives by reflection with conjugation.
* For the standing wave rotate back to
  a real scalar v. The radial operator
  is −∂xx+3v²−1. It has v′ in its
  kernel. An independent variation
  changes the maximum b₀ at fixed peak
  location. It is not periodic by the
  strictly positive period derivative
  proved above. In detail, differentiating
  the periodic return of value and slope
  at the peak introduces the nonzero
  slope correction v″ times the period
  derivative. The perpendicular operator
  is −∂xx+v²−1. It has v in its kernel.
  A second solution is

      v(x)∫₀ˣ v(y)² dy − 2v′(x).

  Its Wronskian with v equals BC>0
  since 2v′²=(B−v²)(C−v²). This proves
  the equation away from zeros and hence
  everywhere by smoothness. Over one
  full period this solution increases by
  the nonzero function v∫₀ᴸv². So the
  kernel on the ring is again spanned
  by iV,V′ after undoing the rotation,
  and again neither direction survives.

The same statements apply to weak kernel
elements since the linear equation yields
smoothness. No conclusion here relies on
counting the negative directions exactly.

### Exponential splitting

In the reflection subspace M has only
finitely many negative eigenvalues and
its positive spectrum is bounded away
from zero. Indeed the bounded symmetric
potential preserves self-adjointness
and compact resolvent as in [376](../376-periods/PLAN.md#count-all-growing-directions),
and reflection commutes with M. On the
positive subspace the quadratic form
controls H¹ by the gap for L² and the
bounded potential. The linearized wave
decays exponentially there. For example
add a small positive multiple of

    ⟨w,v⟩ + ‖w‖₂²/4

to the quadratic energy of displacement
w and velocity v. The added derivative
before scaling is ‖v‖₂²−⟨Mw,w⟩, giving
an equivalent energy with derivative
bounded by a negative multiple of itself.
Pass from finite eigenfunction sums by
density in the form norm. Each negative
eigenvalue gives a growing and a decaying
scalar exponential by the oscillator
equation. Thus the state space splits
by bounded projections P_s,P_u onto
stable and unstable directions. With
H the linear state evolution, some
K,β>0 satisfy

    ‖H(t)P_s‖≤K exp(−βt)    for t≥0,
    ‖H(t)P_u‖≤K exp(βt)     for t≤0.

The second bound only uses the finite
growing subspace. All norms are in the
real state space or its complexification.

### One local decision about convergence

Fix one arc of either version. Denote
the final profile at a by V(a), its
energy by E∞(a). Fix a₀ with V(a₀)=V.
Use displacements Y=(u−V,u_t) from
that state and denote the new nonlinear
remainder by N(Y). It has the same
bounds as F in (3). Reset time to zero
at a sufficiently late time on the
motion for a₀. **Keep that same time**
for all nearby settings. Thus Y(0,a)
is analytic in a.

For small stable data z=P_sY(0,a)
solve on t≥0

    Y(t) = H(t)z + ∫₀ᵗ H(t−r)P_s N(Y(r)) dr
                  − ∫ₜ^∞ H(t−r)P_u N(Y(r)) dr.            (8)

On a ball of small fixed radius R in
the sup norm of bounded continuous
states, the integrals have size O(R²)
and Lipschitz constant O(R), by the
two exponential bounds. Choose R so
the integral Lipschitz constant is
less than 1/2 and the size below R/4.
With K‖z‖<R/4 this is a contraction
into the ball, also for complexified
data with sufficiently small norm.
The unstable component at time zero
of its solution is a function ψ(z).
Along the analytic z(a) it is analytic
by uniform iteration as in (3).

For real data the solution of (8)
solves the forward motion by subtracting
the unstable integral at two times.
Conversely any trajectory remaining
in that ball solves (8). To see it,
integrate the unstable equation from
t to a later time and send that time
to infinity using boundedness. Thus
the test

    P_u Y(0,a) − ψ(P_sY(0,a)) = 0                            (9)

determines exactly which nearby settings
stay in the ball. Here we take R small
enough that V is the only stationary
profile in the closed ball. For example
use continuity of energy to stay below
2E* and then the finite list. Choose
the fixed late time so the a₀ trajectory
stays within R/4 thereafter and its
stable data meet the strict condition.
Shrink the setting interval to keep
the initial point inside the ball and
the stable data sufficiently small.
Every real motion passing (9) must then
converge to V.

Every sufficiently nearby setting with
E∞(a)≥E∞(a₀) must pass (9). Otherwise
take failing settings tending to a₀
and their first exits to distance R.
These exit times tend to infinity by
continuous dependence. Extract a
convergent subsequence of exit states
by precompactness. The limit has energy
exactly E∞(a₀). Indeed its energy is
at least that much, and at most the
energy at **each fixed time** of the
a₀ motion, by continuity and dissipation
before exit. At distance R the limit
cannot be stationary. Consequently it
loses energy over some fixed positive
time. By continuous dependence this
would make the final energies of the
exiting motions strictly lower than
E∞(a₀), a contradiction.

The left side of (9) is analytic with
values in a finite dimensional space.
It vanishes at a₀. Either every component
vanishes in a neighborhood, or one has
a first nonzero power and hence an
isolated zero at a₀. We have proved
the dichotomy

    nearby, V(a)=V(a₀) for all a,  or
    nearby, E∞(a)<E∞(a₀) for all a≠a₀.                      (10)

This also works at the endpoints by
analytic extension across them at
fixed time. At a uniform profile every
nearby setting passes, since there is
no unstable space.

### Three levels of changes

At a=0 the limiting motion is the
one in 392 repeated on the two cells,
with winding +2 or zero according to
σ. At a=1 it is the [405 motion](../405-slip/)
up to a fixed clock shift for its
different normalization and an 8π
translation if needed, giving permanent
winding +1. At the late checkpoint of
405 its energy is below .8, so the
list requires a uniform limiting state.
At either endpoint, at a fixed late
time we can use the uniform-profile
case of (8) with **all** sufficiently
close symmetric data. Thus by convergence
under (4) the same final profiles hold
in fixed neighborhoods of the endpoints
for (2) and for all sufficiently large
T in (1).

On the connected interval [0,1] these
different profiles force at least one
change. The change set is compact since
its complement is locally constant.
By (10) every change is a strict local
maximum of E∞ and has energy E₁,E₂ or
E_Z. The points in each such level of
the change set are isolated within
that level, hence countable by choosing
rational intervals that isolate them.
Any accumulation of distinct changes
is itself a change and its level is
strictly higher than all sufficiently
close other changes. Thus taking
accumulation points once leaves at
most the two higher levels, twice
leaves only E_Z, and three times leaves
the empty set. In particular the highest
level attained among changes has only
finitely many of them. This reasoning
allows accumulation at a higher level,
and does not require that every
nonuniform outcome be a change.

## Which shapes can lie on a boundary?

We give a sign refinement. For a uniform
outcome of winding m=±1 or ±2, consider
**all** settings with that exact final
profile, including its value at zero.
At any boundary of that open set the
final energy is at least E_|m|. If
equal, the limit is a dip of that
signed winding with the **same sign at
zero** as the uniform outcome.

### The neck inequality on the longer ring

For l=1,2 a state of winding of absolute
value l with shortest length a_l costs
at least E_l. This extends the proof
of [355](../355-dip/PLAN.md#why-a-neck-of-exactly-this-radius-matters).
Here are the needed changes.

Set A=a_l²<.1. Vary the maximum squared
radius B between A and B₀=1−A/2 with
C=2−A−B and j=√(ABC/2). Put

    W(r)=(1−r²)²/4−j²/(2r²),
    H(B)=2πl j + L W(a_l)
           + 2√2 ∫_{a_l}^{√B} √(W(r)−W(a_l)) dr.

Completing the angular square and
integrating the radial bound on the
two arcs between extrema gives E≥H(B)
as in 355, since

    W(r)−W(a_l)=(r²−A)(B−r²)(C−r²)/(4r²).

For larger maxima use B=B₀ in the
bound with the double root. The same
differentiation as in 355 yields

    H′(B)=(j′j/A)(T(B)−L),
    T(B)=2πl A/j + 2√2 ∫₀^{π/2} (1−A/ρ) dt/√(C−ρ),
    ρ=A+(B−A) sin²t.

The dip gives T=L by the period and
phase equations and attains the bound
in H. For B≤.9 the first term is at
most 4π/√(1−A) by monotonicity of j.
The integral term is at most π√2/√.1
since C−B≥.1. Their sum is below L.
For B≥.9 the first term is at most
4π√(.2)/.9 and decreases at rate below
.7 by j′/j=(1/B−1/C)/2 with C≤1.1.
The integral increases. Differentiating
just the reciprocal square root over
[π/4,π/2] contributes at least

    2√2 (π/4)(1−.1/.45)·1.5/2 > 1.2

to its derivative, using ρ≥.45 and
C−ρ<1 there. Thus T crosses L only
once, H is minimized at the dip, and
the inequality follows.

### The sign follows from late exits

Take the open set of reflected states
with shortest length greater than a_l,
winding m and prescribed sign at zero.
Its boundary has shortest length a_l
and still has the same winding and sign
by positive minimum and continuity.
By the inequality one can neither enter
nor leave this set below E_l.

At a boundary setting for the uniform
profile the final state is nonuniform
by (10). If its energy is below E_l,
then l=2 and it is a dip of winding ±1
by the list. A late checkpoint outside
the closure of that open set would have
energy strictly below E_l and the same
would hold for all nearby settings,
precluding their convergence to the
specified twist.

If its energy equals E_l but it is the
wrong dip in winding or sign, take nearby
settings converging to the specified
uniform profile and their first exits
from a small ball as in the proof of
(10). Choose the ball so that even its
closure has the wrong winding or sign
and has only the one stationary point.
Each exit must have energy at least E_l,
since it must enter the open set later.
As in (10) the exit states have a limit
along a subsequence, with energy exactly
E_l. This point is nonstationary. At a
small fixed positive time from it the
energy is strictly lower while the
winding and sign are still wrong. The
same holds for a subsequence of exiting
motions, again impossible. This proves
the refinement, including the prediction
for the first boundary from +2.

## Long waits and zeros

Start at either endpoint and take the
first boundary of its uniform outcome.
It exists in (0,1) by openness and the
other endpoint. At the boundary the
motion approaches a nonuniform profile.
Take a time after which it stays in any
prescribed neighborhood of that profile.
By continuous dependence on the setting,
nearby motions on the endpoint side can
stay in this neighborhood for arbitrarily
long finite intervals starting at that
same time, and still converge eventually
to the uniform profile. Use a smaller
ball inside the neighborhood when
applying continuity.

For every sufficiently late time compare
the two endpoint settings. Their real
values at 0 and 8π have equal signs at
a=0 and opposite signs at a=1 by their
limiting profiles. Thus at least one of
these two positions has opposite signs
across the arc. At that same time there
must be a setting giving a zero there.
No accumulation point of settings giving
zeros at times tending to infinity can
have a uniform limiting profile. Indeed
near such a setting, all motions stay
near that uniform profile after one
fixed late time by (8), so no late
zeros are possible. This argument does
not require that all nonuniform profiles
attracting some settings are changes.

For a sequence of pure launches with
T→∞ the same reasoning applies to
accumulations of settings giving zeros
with **shifted** times tending to infinity.
Use convergence on compact windows and
the same open neighborhood at a fixed
late shifted time. It also applies to
accumulations of changes for these pure
launches, since the open neighborhood
gives a locally constant uniform outcome
for nearby reflected data. We obtain a
nonuniform limit in (2) at those settings.
This need not locate a discontinuity of
(2) or give a stationary wave with zeros.

### Transfer without exact reflection

Under (4) the complete motion (2) gives
a further prediction when it converges
to a uniform profile. For all sufficiently
late members of the sequence the winding
eventually equals that of this profile,
with no further zeros from one fixed
shifted time onward. Use the [uniform
twist neighborhood of 392](../392-crossover/PLAN.md#the-outcomes-persist-near-equal-motion)
with |k|≤1/4, allowing phase rotation.
Its proof uses k² in the coercivity
estimate, so it includes both winding
signs. Convergence on compact time
windows suffices to enter that
neighborhood. This does not use
convergence of the nonsymmetric wave
to any individual stationary profile.
Outside those uniform outcomes the
argument transfers motion on bounded
windows only. It leaves the permanent
count for general launches open there.

## Finite challenges before scoring

Use exact integers and rationals in
standard Python. No files as inputs
and no pilot runs. Earlier bounds from
355 and outcomes from 392 and 405 are
known. These tests concern the energy
list and the sign refinement. They
neither solve the wave equation nor
locate actual changes of profile.
The analytic results require separate
proof review.

### Two short arrows

In `dips.csv` use m=1 then 2. Within
each m take targets j=−32,32 in order.
Store m,j, then consecutive integers
h,h+1 such that q_m is strictly below
and strictly above jε at those respective
multiples of 2⁻³⁵. Stay within [1/16,1/4].
For j<0 take k=h/2³⁵, otherwise use
k=(h+1)/2³⁵. Save two further integers
giving √2 k and E₀(k)+jε in billionths,
rounding down for j<0 and up for j>0.
Then (7) puts the true radius and energy
inside these bounds.

Use bisection and the alternating atan
series for q_m in the driver. For the
independent check test signs at both
grid points by

    sin z − √(2k²/D₀) cos z,     z=((16k−2m+1)π−jε)/2.

Require |z|<1/2 at these points so
cos z>0 and the signs agree. Use
Taylor bounds on sin and cos. Check
the final rounding between adjacent
integers including the effect of the
elementary function enclosures.

For π/4 use 4 atan(1/5)−atan(1/239)
in the driver and atan(1/2)+atan(1/3)
in the checker, by angle addition in
the first quadrant. Bound square roots
by integer roots in the driver and
squared comparisons with bisection in
the checker. Use absolute errors below
2⁻¹⁵⁰ for elementary functions before
final arithmetic. Treat an undecided
sign or rounding as a failed check.

### Thirty stationary profiles

In `states.csv` order by the following
four integer keys, increasing within
each earlier choice.

* Type 0 uniform, 1 dip, 2 standing.
* Signed winding m for types 0 and 1.
  Use −2 through 2, omitting zero for
  the dip. For type 2 put zero as a
  placeholder for undefined winding.
* Position code. For type 0 use zero.
  For a dip put 0 if the minimum is at
  zero, 1 if at 8π. For type 2 use 0
  for a zero at x=0 and 1 for an
  extremum there.
* Sign −1,+1 of the value at zero.
  For a zero there use the sign of
  the imaginary derivative instead.

Next give lower and upper bounds for
the minimum length, then lower and
upper bounds for energy. Round outward
in billionths, keeping exact zero and
one. For a uniform profile use the
exact formulas. For a dip take the
previously stored bounds. For type 2
use zero length and 4√2/3 ± 64ε.

Last give two flags, for the boundaries
of the uniform twists of winding +1
then +2 with **positive value at zero**.
Use 1 for a nonuniform profile permitted
by the sign refinement, 0 otherwise.
For winding l this allows energy above
E_l and allows equality only for a dip
of winding +l with positive sign. These
flags give necessary conditions only.

The driver enumerates by the four keys
and compares energy intervals, allowing
identical level intervals for equality.
The checker independently generates
profiles by their six levels with both
signs, then sorts. It uses the order
of the six levels for the flags and
verifies that order by the intervals.
Check every header, row and field.

### Forecasts and controls

* Predict all stated energy and radius
  ranges on the stored bounds. Predict
  both dip radius intervals narrower
  than 3·10⁻⁶ and both energy intervals
  narrower than 9·10⁻⁵.
* Predict strict separation of the six
  distinct energy intervals in increasing
  order with multiplicities 2,4,8,4,8,4.
  In particular E_Z−E₂ should be
  strictly between .01 and .04 on
  the stored bounds.
* Predict fourteen and six flags set
  respectively. Repeat the count for
  each independent choice of winding
  sign and sign at zero for the uniform
  outcome. Require the same counts
  under these sign changes.
* Verify the margins used to exclude
  q≥3 and m≥3 in (5), the constant
  twist exclusion starting at |m|=3,
  the k range in (6), the period,
  derivative and phase comparison
  estimates there and in (7), and the
  numerical margins for T(B). Use
  log 2<.7 and exp(16)>7⁸ by positive
  terms of the exponential series.
  For the standing wave period reuse
  the bound of 355 involving 6.2 and
  2.1, also checking exp(6.2)>476.

Keep all forecast misses including
ties on strict tests. A failed control
or disagreement leaves the affected
conclusion open. Aim for seconds per
program on one CPU.
