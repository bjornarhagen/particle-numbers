# 437 · How far away is the nearest wrong outcome?

With alternating weight .45 two turns
survive. At .55 only one does.
[434](../434-finite/) gives a small
safe radius around each preparation.
We predict a formula for the **actual
distance** to losing the outcome,
to leading order as the preparation
grows longer.

There are two different ways to lose.
A wave can end in a different profile
with the **same** winding. Or it can
lose the count itself. We predict the
same infimum cost for a different
profile and for a uniform profile
with a different absolute count.
This will require looking at arbitrary
nearby launch states even when the
original curve only touches a boundary.

## Fixed ring, two protected settings

Use the [reflected complex wave](../410-boundaries/PLAN.md#choose-comparable-motions)
on the 16π ring with damping 1/2,

    u_tt+u_t/2=u_xx+(1−|u|²)u,       u(t,−x)=conj(u(t,x)).

Keep this reflection on both fields
and velocities, including **all**
perturbations. Take the double dip Q,
the growing states G_C,G_B and their
rates λ,Λ from [429](../429-weights/PLAN.md#fix-the-settings-and-the-clock).
Write X=(u−Q,u_t). Use 410's clock
and positive signs. For

    a_L=.45,     a_R=.55,     c_i=1−a_i,     i=L,R,

the pure launches are

    X_i(−T)=c_i exp(−λT) G_C + a_i exp(−ΛT) G_B.             (1)

We allow an added state D in H¹×L²
at time −T. Only the launch changes.
By [430](../430-bracket/) and [434](../434-finite/)
at T≥96 with D=0 the final states
are uniform twists U_L,U_R of
windings +2,+1 respectively, both
positive at position zero.

Measure the error in [434's comparison
norm](../434-finite/PLAN.md#a-norm-with-the-exact-linear-growth-rate),

    b=Λ+1/4,          β=2b²−1/16,
    H(f,g)²=‖g+f/4‖₂²+⟨(M+β)f,f⟩,                            (2)
    M f=−f_xx+(|Q|²−1) f+2(Q·f)Q.

Use full real integrals with no
division by length. This choice of
metric matters. In particular its
cost of a mode need not equal its
cost in the launch norm Y of 434.
We have Y≤2H and H≤2Y.

Define two radii by taking the
infimum of H(D) for the following
targets.

* R_i(T) for failure to converge to
  the prescribed U_i in state norm.
* S_i(T) for convergence to a **uniform**
  twist of different absolute winding
  from U_i, including a unit constant
  as winding zero.

The second target guarantees a
different permanent absolute count
by uniform field convergence. We
make no assumption that either
infimum is attained.

## Proposed answer

Let Σ be the set of settings on
[410's complete curve](../410-boundaries/PLAN.md#two-versions-of-the-prediction)
with positive signs for which the
final profile is nonuniform. This
curve uses growing coefficients
1−a and a in the remote past. By
[419](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes)
the set Σ is finite and inside (0,1).
Indeed all changes are isolated with
uniform outcomes on the two punctured
sides. Each complementary interval
has constant outcome matching such
a side or one of the uniform endpoint
outcomes. By 430, Σ meets (.45,.55).

Put

    ρ=Λ/λ,      g(a)=a/(1−a)^ρ,          0≤a<1,
    h_i(s)=c_i^ρ g(s)−a_i,    d_i=min_{s∈Σ}|h_i(s)|,
    L_B=H(G_B).

We predict d_i>0 and

    R_i(T)=S_i(T)  for every sufficiently large T,
    exp(ΛT) R_i(T) → L_B d_i.                                (3)

Each minimum over Σ concerns a shift
of the fast coefficient keeping the
slower one fixed. The values d_i
depend on **unknown** nearest settings,
possibly outside the bracket. We will
bound them, without assuming a simple
switch, a unique nearest setting, or
the absence of standing waves.

We also predict rigidity in this
metric. For any sequence of errors
achieving either target with scaled
norm tending to L_B d_i, the distance
of exp(ΛT)D to the finite set

    { h_i(s) G_B : s∈Σ, |h_i(s)|=d_i }                        (4)

tends to zero in H as T→∞. Both
signs must be considered. A smaller
launch error in one norm need not be
smaller in another.

## Why the metric singles out the fast mode

Let D=(f,g₁). Its fast coefficient
[as in 392](../392-crossover/PLAN.md#data-and-predictions)
is

    α_B(D)=⟨P_B,g₁+(Λ+1/2)f⟩/(2b ‖P_B‖₂²).

The eigenvalue equation for the
field P_B gives (M+β)P_B=b² P_B.
In the inner product of (2),

    ⟨G_B,D⟩_H = b ⟨P_B,g₁+(Λ+1/2)f⟩,
    L_B²=2 b² ‖P_B‖₂²,
    H(D)²=L_B² α_B(D)²+H(D−α_B(D)G_B)².                      (5)

Thus we know the least expensive
error with a specified α_B exactly.

### Which settings can be reached in the limit?

Take any sequence T→∞ with H(D)
bounded by a fixed multiple of
exp(−ΛT). After passing to a
subsequence let α_B(exp(ΛT)D)→q.
The scaled shared coefficient due
to D tends to zero since α_C is
continuous and exp((λ−Λ)T)→0.
The full launch has size O(exp(−λT)).
Thus [410's convergence argument](../410-boundaries/PLAN.md#shifted-convergence-and-energy)
gives convergence on fixed clock
windows to the complete motion with
leading coefficients

    A=c_i,         B=a_i+q.

To apply 410 in its unit-sum convention,
let s be the unique solution of
g(s)=|B|/A^ρ, since g increases
strictly from zero to infinity.
Put ℓ=log(A/(1−s))/λ. Then

    A=(1−s) exp(λℓ),     |B|=s exp(Λℓ).

Use preparation T−ℓ in 410. The
limit in our clock is its motion
at time t+ℓ with positive shared
sign and the sign of B on the other
mode. If B=0 use s=0 and either
alternating sign. The convergence
requires only the two scaled
coefficient limits and the full
norm bound. In particular no
compactness of the rescaled errors
is assumed.

For B<0 translation by 8π exchanges
the two sites and reverses the sign
of the alternating mode alone.
Uniqueness of the complete motion
therefore gives the translated
positive-branch outcome. A uniform
profile of winding m and sign at
zero ε becomes one of winding m and
sign (−1)^m ε. A nonuniform profile
remains nonuniform.

### Lower bound and near equality

The protected outcomes at a_L and
a_R on the complete curve and the
finite set Σ give d_i>0. A change
strictly inside the bracket gives

    d_L < .55(11/9)^ρ−.45 < .23,
    d_R < .55−.45(9/11)^ρ < .19,                              (6)

using 1<ρ<1.001, log(11/9)<1 and
.999≤exp(−.001). Hence q with
|q|≤d_i still has B>0. Reversing
the alternating sign cannot be a
least-cost failure at either anchor.

If |q|<d_i, the limiting setting s
is joined to a_i by an interval
missing Σ. It has the same uniform
outcome U_i. Take a fixed finite
late time when this complete motion
has entered an [open stable neighborhood](../410-boundaries/PLAN.md#one-local-decision-about-convergence)
of U_i in the reflected space. Fixed
window convergence puts the perturbed
motion in that neighborhood as well
for every sufficiently large index
of the subsequence. It therefore
converges to U_i. This argument also
works at |q|=d_i if s is outside Σ,
since there is no intervening change.

Now take any sequence failing to
converge to U_i. Every finite limit
of its scaled costs is at least
L_B d_i by (5) and the subsequence
argument. This gives the lower bound
in (3) by taking errors approaching
the infimum to within o(exp(−ΛT)).
For equality in the limit every
subsequence has a further subsequence
with |q|=d_i and s∈Σ. By (5) the
scaled orthogonal part tends to zero.
This proves (4).

### Upper bound for losing the profile

Take any minimizing s∈Σ for i.
Use the complete trajectory at s
with the clock shift ℓ above chosen
to give A=c_i. Launch it exactly
at time −T in our clock. Relative
to (1) its starting state differs
by

    exp(−ΛT) h_i(s) G_B + O(exp(−2λT))                        (7)

in H by [410's expansion](../410-boundaries/PLAN.md#two-versions-of-the-prediction).
The result converges to a nonuniform
profile. Since 2λ>Λ, (7) proves the
upper bound for R_i(T). The same
coefficient h_i(s) has thus been
realized for each member of (4).

### The energy range for finite T

To compare R_i and S_i fix any
constant K>0. For all sufficiently
large T, **every** launch with
H(D)≤K exp(−ΛT) lies strictly
below the stationary energy of Q.
Indeed Y(D)=o(exp(−λT)) uniformly
on this ball. Apply [434's launch
energy estimate](../434-finite/PLAN.md#energy-on-the-whole-interval).
It uses Y(D)≤2⁻⁵⁰ exp(−λT)
in this step, which holds eventually.
This use of the smaller growth rate
is specific to the energy estimate.

Choose K>L_B d_i. By (7) we may
estimate R_i(T) by failures inside
that ball. In fact any sequence of
costs decreasing to the infimum for
a fixed sufficiently large T is
eventually inside. Now [410](../410-boundaries/PLAN.md#what-happens-at-long-times)
guarantees convergence to a member
of its finite reflected list for
every such state.

## Approaching a different winding

### Which complete departures do we need?

For each nonuniform profile V on
the list there are reflected complete
motions approaching (V,0) in the
remote past with **two different
absolute windings** of their final
uniform profiles.

| V | First outcome | Second outcome |
| --- | ---: | ---: |
| One-turn dip | 1 | 0 |
| Two-turn dip | 2 | 1 |
| Real even standing wave | 0 | 1 |
| Imaginary odd standing wave | 1 | 0 |

For the dip rows use outward and
inward motions. The local growing
direction is simple by [414](../414-delays/PLAN.md#single-dip).
Both departing signs exist by the
local integral construction below.
[414's neck argument](../414-delays/PLAN.md#step-8-two-sides-of-a-dip)
gives both outward counts and the
inward constant for one turn. At two
turns the inward count follows from
[419's complete wave](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes)
by sign, conjugation, translation and
clock normalization. For standing
waves use the slow and fast axes of
[420](../420-exits/PLAN.md#a-pure-direction-always-leads-to-a-uniform-wave).
These are two separate motions. The
argument does not suppose that the
original setting curve can follow
both of them.

For completeness, at a dip let S(t)
be the linearized state evolution
on the reflected H¹×L² space, μ the
growing rate, G the eigenstate
pointing outwards, and F the nonlinear
remainder. On t≥0 the norm of S(t)
is at most C exp(μt). Near zero F
has a quadratic bound and a Lipschitz
constant of order the radius. In the
displacement from (V,0) solve on
t≤t_*<0

    Y(t)=± exp(μt)G + ∫_{−∞}^t S(t−s)F(Y(s)) ds.

On the ball sup exp(−μt)‖Y(t)‖≤2‖G‖
the integral is O(exp(2μt)) and
has Lipschitz constant O(exp(μt_*))
in this norm by direct integration.
For t_* sufficiently negative it
maps the ball into itself after the
leading term is added and gives a
contraction. This yields the two
departures with first-order signs.
Continue them forward by the wave
evolution. They have energy strictly
below that of V at every finite
time by dissipation and nonconstancy.

### Prescribe data at opposite ends of a long wait

Start with any launch that converges
to a nonuniform (V,0) on the list.
Fix either of its two complete
outgoing motions above. We show
that arbitrarily small changes to
the original launch reach the chosen
uniform outcome.

Use the reflected real state space
E=H¹×L² with its usual norm. Near
(V,0) use displacement states, S(t)
and F as above, now for any V on
the list. By [410's exponential
splitting](../410-boundaries/PLAN.md#exponential-splitting)
there are bounded stable and unstable
projections P_s and P_u. With some
C≥1 and σ>0 their evolutions satisfy

    ‖S_s(t)‖≤C exp(−σt)     for t≥0,
    ‖S_u(t)‖≤C exp(σt)      for t≤0,

where S_s(t)=S(t)P_s and likewise
for u, with backward evolution used
on the finite growing space. Choose
a closed ball in E of radius r>0
so small that the Lipschitz constant
L of F there satisfies 4CL/σ<1/2.
We have F(0)=0.

Choose a fixed sufficiently late
checkpoint on the incoming trajectory
and call the remaining displacement
A(t) for t≥0. Choose an early checkpoint
on the outgoing motion and write
B(t) for its displacement for t≤0.
Take both trajectories on these
half-lines inside the ball, with

    p=P_s A(0),       q=P_u B(0),       C(‖p‖+‖q‖)<r/2.

For any N>0 use the sup norm on
continuous E-valued functions on
[0,N]. On its closed ball of radius
r take the map

    Z(t) ↦ S_s(t)p + S_u(t−N)q
              + ∫₀ᵗ S_s(t−s)F(Z(s)) ds
              − ∫ₜᴺ S_u(t−s)F(Z(s)) ds.                      (8)

The integrals have combined Lipschitz
constant at most 2CL/σ and vanish
at zero. This gives a contraction
into the ball, uniformly in N. Its
fixed point Z_N is a wave trajectory.
Indeed the two projected formulas
give forward variation of constants
between any pair of times by the
semigroup law. They impose P_s Z_N(0)=p
and P_u Z_N(N)=q.

Compare with A on [0,N]. It satisfies
(8) with q replaced by P_u A(N).
For the difference take the sup
after multiplying by exp(σ(N−t)/2).
Weight ratios are bounded by
exp(σ|t−s|/2), so the two integrals
now cost at most 4CL/σ. The changed
endpoint data cost at most
C‖q−P_u A(N)‖ in this norm. Hence

    ‖Z_N(0)−A(0)‖ ≤ 2C exp(−σN/2) ‖q−P_u A(N)‖.

Compare instead with B(t−N) and use
weight exp(σt/2). Only the initial
stable data differ, giving

    ‖Z_N(N)−B(0)‖ ≤ 2C exp(−σN/2) ‖p−P_s B(−N)‖.

Both bounds tend to zero. Starting
at B(0) the chosen outgoing motion
enters an open stable neighborhood
of its final uniform twist in a fixed
finite forward time. Thus for all
large N the motion at Z_N(N) enters
that neighborhood as well, by
continuous dependence.

### Return to the launch

For the fixed finite time back from
the checkpoint A(0) to launch, the
wave evolution has a continuous
inverse on the reflected space. Under
time reversal the damping changes
sign. Local existence and continuous
dependence in E follow by the same
wave integral equation with locally
Lipschitz forcing, since the added
velocity term is bounded into L².
The reverse-time energy satisfies

    E_wave′=‖u_t‖₂²/2 ≤ E_wave.

Thus it stays bounded on each finite
interval. The energy controls the
velocity, spatial derivative and
the field in L² by the quartic term
on the finite ring, so continuation
holds. The identity extends from
smooth data by approximation. Velocity
is reversed at both ends to invert
the state evolution.

Pull Z_N(0) back this fixed time.
The resulting launch states approach
the original launch in H and have
the chosen final outcome. This proves
the desired approximation even at
a nonuniform limit seen only at an
even-order contact in the original
setting curve.

### Equality of the two infima

For fixed sufficiently large T use
the ball after (7). Take any failed
launch in it and follow the straight
segment in initial state space from
the prescribed launch to the failed
one. The basin of U_i is open by
its open stable neighborhood and
continuous dependence. The first
point outside it cannot be in the
basin of another uniform profile
since those basins are open too.
It therefore converges to a nonuniform
profile V. Its cost is at most the
failed launch cost.

By (8) and the table we can approach
this point by launches reaching a
uniform twist of different absolute
winding from U_i. Taking infima gives
S_i(T)≤R_i(T). The reverse inequality
is immediate. This completes (3).
The same infimum applies if one asks
for a different permanent winding
and allows nonuniform final profiles,
since that task lies between the two
targets. No conclusion about the
winding of the first boundary point
was needed.

### Can the exact cost be attained?

For every sufficiently large fixed T,
R_i(T) **is attained**. Here is why
the lack of compactness of a closed
ball in H does not prevent this.

Use the mass-one splitting of
[355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier).
The damped linear evolution L(t)
for u_tt+u_t/2−u_xx+u=0 on E
has norm ≤C exp(−t/4) by removing
the decay and using the conserved
energy with squared mass 15/16.
The full equation has forcing
2u−|u|²u in this splitting.

Suppose a bounded sequence of
reflected launch errors D_n converges
weakly to D. Use the same initial
reference in (1), and let time in
this paragraph start at launch.
On each fixed finite interval the
field component of L(t)(D_n−D)
tends to zero in L² uniformly in
time. Indeed for each fixed time
use bounded linear evolution and
compactness of the inclusion from
H¹ into L². The free velocities
are bounded in L², giving uniform
equicontinuity, so a finite grid
in time suffices.

The nonlinear fields have a common
sup bound from the uniform energy
bound and the H¹ estimate. The
forcing is therefore Lipschitz in
L² on these fields. Apply Gronwall
to the field components of the
difference of the two integral
equations, bounding the forced part
by a constant times the integral
of the L² field differences. This
gives uniform convergence of those
differences to zero in L² on each
fixed time interval. Thus the
difference of the forced terms
also tends to zero in the full
state norm E, since L(t) acts
boundedly on states (0,F) with
F in L². At each fixed time the
state difference is consequently

    L(t)(D_n−D)+o(1)      in E.

Suppose the motion for D converges
to U_i. Take a ball around U_i
entirely in its basin. Choose **one
fixed late time** when that motion
is within one third of the radius
and the common free decay bound
on L(t)(D_n−D) is below another
third. Only now send n to infinity.
Every sufficiently late index enters
that same basin at this fixed time.
This proves that the failure set
for U_i is weakly sequentially closed.

Take a minimizing sequence for R_i(T).
It is bounded, so it has a weakly
convergent subsequence in the
reflected Hilbert space. The limit
is a failure, and its norm is at
most R_i(T) by weak lower
semicontinuity. It is therefore a
minimizer. By the energy bound and
the open-basin argument it converges
to a nonuniform profile.

Conversely S_i(T) is **not attained**
for such T. Its target is open, so
moving any successful perturbation a
sufficiently small distance toward
zero preserves success while lowering
the cost. The positive radius in (3)
can be approached from above for this
target. The winding on the minimizing
boundary trajectory itself may still
be the prescribed one, or the limiting
profile may have zeros.

## A bound that needs no switch location

[434](../434-finite/) protects the two
anchors at H-radius 2⁻⁵¹ exp(−ΛT)
by Y≤2H. Thus L_B d_i≥2⁻⁵¹ for each.
For a common upper bound on the
smaller of the two costs, put

    k=1/(c_L^ρ+c_R^ρ),         g(s₀)=k,
    Δ=.55−k c_R^ρ=k c_L^ρ−.45.                               (9)

Over .45≤s≤.55 the shifts h_L(s)
and −h_R(s) are nonnegative, one
strictly increasing, one strictly
decreasing. They agree at s₀ with
value Δ, since a_L+a_R=1. Using
any member of Σ inside the bracket,

    min(d_L,d_R) ≤ Δ.

Equality would force **every** such
member to occur at s₀. Thus the
bracket would have exactly one
change. By [430's transition count](../430-bracket/PLAN.md#count-only-what-the-bracket-forces)
it would be an odd-order switch at
a two-turn dip with its shortest
arrow at 8π. We do not infer equality.

### Erase all changes with one choice of ratio

Consider the launch (1) over all
.45≤a≤.55 with c=1−a. Allow a real
analytic reflected D(a) for each T.
By erasing all changes we mean that
the final profile is **identical**
over this whole interval. We allow
that common profile to be nonuniform.
In particular this removes every
transition between distinct uniform
outcomes.

Use the complete motion at s₀,
launched for each a at its time

    −T+log(c/(1−s₀))/λ.

This makes the leading shared
coefficient c as desired, and the
fast one k c^ρ. All launches are
on the same orbit. They are analytic
in a by [410's analytic dependence](../410-boundaries/PLAN.md#analyticity-in-the-setting)
on the two leading coefficients.

Indeed in (3) of 410 insert c and
k c^ρ in the linear part. They remain
analytic and bounded in a complex
neighborhood using the branch positive
on the real interval. The same
weighted contraction gives analytic
dependence at fixed time −T and a
uniform O(exp(−2λT)) remainder.
The time translation follows from
uniqueness. This requires no general
time analyticity of energy solutions.

Thus the worst H error over the
bracket is

    L_B Δ exp(−ΛT)+O(exp(−2λT)),

since k c^ρ−a decreases from Δ to
−Δ. Among corrections onto a **single
fixed complete positive-branch orbit**
with the shared coefficient prescribed,
this is the smallest leading worst cost.
Changing the target ratio above k raises
the first endpoint cost, and lowering
it raises the other. We do not claim
optimality among all ways to erase
changes. If a common **uniform** outcome
is required we can use ratios arbitrarily
close to k avoiding the finite set
g(Σ), with an arbitrarily small increase
in the leading cost.

### Where does equal weight fall?

Since ρ>1, strict convexity gives

    c_L^ρ+c_R^ρ > 2(.5)^ρ,
    k < 2^(ρ−1)=g(.5),           s₀<.5.                     (10)

The difference is small. If the bracket
had a change exactly at .5, it would
imply min(d_L,d_R)<Δ by (9). Our
comparison of costs does not tell us
whether that change exists or which
outcome occurs at .5.

Equal amplitudes **at launch** require
a different adjustment when T>0,

    a_eq(T)=1/[1+exp(−(Λ−λ)T)] > .5.

It reaches .55 at T=log(11/9)/(Λ−λ).
Here the two leading contributions
at the second site of the pure
launch cancel in field value.
Their velocity contributions need
not cancel since the rates differ.
Neither equality locates a change
of final profile.

## Finite challenges before scoring

Use one CPU, standard Python, exact
integers and rational enclosures.
No pilots. Both programs take only
[427's coefficients.csv](../427-drift/coefficients.csv)
as input besides this study's own
results for checking. Use that path
or the same filename locally and
require SHA-256

    cfa9364289d75090d884ec1eb168531144b18d55011ed706c8fc4cf7dfd28406

Check header, 14 indices and ordered
bounds in units of 10⁻²⁴. Take the
given intervals for N_B, λ, Λ,
δ=Λ−λ and ρ from rows 1,4,5,6,7
respectively. Require the δ and ρ
intervals to enclose the subtraction
and division of the rate intervals.
Use the stored δ and ρ throughout.
Require 0<λ<Λ<2λ and 1<ρ<1.001.
Use 427 for the mode verification.

In both output tables use integers.
Use units of 10⁻¹⁴ for bounds, lower
rounded down and upper up. Require
strictly resolved endpoint rounding
on the expressions specified below.
Treat the input intervals independently.
Require every stored interval to
have positive width of at most **six**
grid units. These are bounds for
analytic constants and costs of
specified adjustments. There is no
numerical estimate of the unknown
profiles in Σ.

### costs.csv

Give columns index,lo,hi. Number
the following quantities from 0 in
order. Use the normalization of
[427, (3)](../427-drift/PLAN.md#why-the-correction-has-only-two-terms-at-this-scale)
for the first entry. Its squared
integral is 16π times the mean.

    L_B=√(32π N_B) (Λ+1/4),
    10¹⁶ · 2⁻⁵¹/L_B,
    .55(11/9)^ρ−.45,     .55−.45(9/11)^ρ,
    k,    g(.5),    s₀,    Δ,    L_B Δ,
    log(11/9)/(10⁶ δ).

Then include a_eq(T) in increasing
order at T=94,96,320,1000,1000000,
1160000,1170000,1200000, giving
18 rows in all. Use stored L_B for
index 1 and both stored L_B and
stored Δ for index 8. Otherwise use
the input intervals before rounding
the output, evaluating all endpoints
by monotonicity. For k and g(.5)
both values increase with ρ.

* For s₀ use g(s₀)=k. Treat k and
  the exponent of g independently.
  The lower root uses the lower k
  and the higher exponent. The
  upper root uses the upper k and
  lower exponent. Use the unrounded
  k bounds from the two input ρ
  endpoints here.
* For Δ use

      (.45+Δ)/(.55−Δ)=(11/9)^ρ.

  This ratio increases in Δ. Take
  the two ρ endpoints for lower
  and upper roots in that order.

Bisect the grid separately for the
two endpoints of each root between
.45 and .55 for s₀, or zero and .3
for Δ. In each case check the starting
signs, certify every bisection sign
and bracket each root strictly by
two adjacent grid points. Output the
**lower** grid point for the lower
root and the **upper** grid point
for the upper root. Require the
reported interval to verify the
strict endpoint inequalities for
the whole input range.

### balance.csv

For j=−10,…,10 in order take the
hypothetical change setting

    s=.5+j·10⁻¹⁰.

Give 21 rows, with columns

    j leftlo lefthi rightlo righthi lo hi side.

Use left for h_L(s) and right for
−h_R(s), both positive. Use
s(c_i/(1−s))^ρ for the shifted
coefficient with ρ tested at its
two endpoints. Give lo,hi for the
smaller of the two costs by taking
the respective minima of the saved
endpoints. Require strict separation
and give side 0 for left smaller,
1 for right smaller.

### Forecasts

Apply strict tests to stored bounds,
using the full intervals.

1. 2.4<L_B<2.5 and the second
   entry is between 1.7 and 1.9.
   Both strict upper bounds in
   (6) pass. Each cost for changing
   the sign of the fast coefficient
   by reaching B=0 in scaled variables
   exceeds the corresponding upper
   bound in (6) by at least .2.
2. k<g(.5) and
   4·10⁻¹⁰<.5−s₀<5·10⁻¹⁰.
   The balanced shift is strictly
   between .100000018 and .100000019.
   Its cost L_B Δ is between .24 and
   .25 in the state norm.
3. At T=94 the equal-amplitude weight
   is between .5000040 and .5000041.
   All eight weights rise strictly
   above .5 in increasing order.
   The first above .55 in the menu
   is at T=1170000, consistent with
   a crossing strictly between 1.16
   and 1.17 million.
4. In the second table the left
   shift increases strictly, the
   right decreases strictly, and
   side changes just once. The smaller cost at every tested
   setting lies below Δ. Its unique
   largest value is at j=−5.

### Two routes

Use outward working bounds with
at least 224 fractional bits wherever
working quantities are rounded. For
π use [428's two arctangent routes](../428-neighbors/PLAN.md#two-calculation-routes)
with 128 terms and the first omitted
term bounding the remainder.

* The driver uses integer square
  root with adjacent power checks.
  For a positive q use the first
  96 terms of 2 atanh z at
  z=(q−1)/(q+1) for log q, with
  error at most
  2|z|¹⁹³/[193(1−z²)].
  Compute q^ρ=q exp((ρ−1)log q).
  For |x|≤1 use the exponential
  series through degree 64 with
  twice the absolute next term
  for the tail. Bisect as specified
  on the two root equations. Evaluate
  the remaining formulas directly.
* The checker compares squares to
  the bounds for L_B. For q≤1 use
  log q=−Σ_{j≥1}(1−q)^j/j with
  the first 256 terms and tail
  at most (1−q)²⁵⁷/(257q).
  At q>1 use the reciprocal and
  change sign. For exponentials
  at 0≤x≤1 use the alternating
  series for exp(−x) through
  degrees 65 and 64, then use a
  reciprocal for exp(x). Confirm
  both adjacent ticks of each root.
  At s₀ use the sign of
  s(c_L^u+c_R^u)−(1−s)^v with
  the two exponent choices u,v
  from the bounds above. At Δ use
  the sign of .45+Δ−(.55−Δ)(11/9)^ρ.
  For balance compute g(s) and
  c_i^ρ separately at each **same**
  ρ endpoint and check the mirrored
  negative shifts −c_i^ρ g(s)−a_i
  have magnitude greater than a_i.
  Check this signed comparison in
  both programs.

Use both routes to check all headers,
rows, orders, controls and forecasts
by default. Use extra reporting in
the checker with `--details`.
Retain all misses including equality
on strict predictions. Leave a claim
depending on failed controls,
unresolved bounds or disagreement
open. Aim for seconds on one CPU.
