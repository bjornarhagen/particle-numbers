# 443 · Does the second dip fall after half weight lifts it?

[440](../440-midpoint/) put exactly
equal weights on the two growing
motions. The short arrow at 8π
gained only about .000000032 in
length by our time zero. It was
still rising. We predict that this
same arrow soon reverses, returns
to its old length, and later passes
through zero. We aim to settle
the permanent count and cut the
[bracket of 430](../430-bracket/)
in half.

## Predictions and limits

Keep the 16π ring with

    u_tt+u_t/2=u_xx+(1−|u|²)u.

Use [440's complete motion](../440-midpoint/PLAN.md#one-complete-motion)
at a=.5, with its clock and
reflection u(t,−x)=conj(u(t,x)).
Write Q for the stationary double
dip, with Q(0)=Q(8π)>.19.
The growing states G_C,G_B have
rates λ,Λ and field values 1,1 at
zero and 1,−1 at 8π respectively.
Use

    δ=Λ−λ,     ℓ=log(16)/λ,     z=exp(λt),
    L(t,a)=[(1−a) z G_C+a exp(Λt−δℓ) G_B]/16.

At t→−∞, (u−Q,u_t)=L(t,.5)+O(z²)
in H¹×L². The displacement in L at
the second site is

    P(t)=exp(λt) [1−exp(δ(t−ℓ))]/32.                           (1)

P′ vanishes near 3.8 and P near
5.94. The two rates differ by less
than two ten-millionths. Can the
small difference explain both times
even as the first site moves far
from Q?

### First seven time units

For the complete motion alone predict

    |u_t(t,8π)−P′(t)| < 10⁻¹⁰         for every 0≤t≤7.           (2)

Predict the arrow stays positive,
rises through t=3.75, falls from
4 through 7, and has a maximum
inside (3.75,4). We do not predict
uniqueness of the maximum. During
these seven time units predict
**exactly one** return to Q(8π),
inside (5.9,6). That return concerns
a positive length. A zero of the
field is a separate event.

### Late motion and permanent count

Also test launches at finite time

    t₀=−T+ℓ,      T≥120,
    (u−Q,u_t)(t₀)=L(t₀,a)+D,
    |a−.5|≤2⁻⁷²,          Y(D)≤2⁻⁶⁴ exp(−ΛT),                  (3)
    Y²(f,g)=∫ [ |g+f/4|²+|f_x|²+μ²|f|² ] dx,    μ=9/8.

Use full integrals over the ring.
The weight adjustment and the
field and velocity errors can occur
together, only at launch. These
are mathematical tolerances. The
last one is already smaller than
2⁻¹⁴³ at T=120 since .46645·120>79·.7
and log 2<.7.

For the complete wave and for all
launches (3) predict

* At time 20 the real part of
  u(20,8π) is positive. At 44
  it is negative. With reflection
  this forces at least one zero
  at the second site in between.
* At 44 the winding is +1, every
  length exceeds .10, the sign of
  the real part at zero is positive,
  and the energy in [410](../410-boundaries/)
  is below 1.04. This keeps one
  turn permanently. For reflected
  motions predict the final profile
  is a uniform +1 twist positive
  at zero.

In (3) D may break reflection
except where we require it.
For general rough D no sign
prediction on the early velocity
or exact site of a zero is made.

We will check **both** +1 and +2
independently of this forecast
at times 20,24,28,32,36,40,44.
A test that cannot settle the
outcome will be retained. A
prediction can also fail while
another check succeeds. Nothing
in (2) is used to predict the
accuracy of the later integration.

## Two starting error bounds

[440's handoff](../440-midpoint/PLAN.md#save-the-cut-for-a-later-experiment)
gives a reference state at t=0.
For the complete wave the error in
Y is below 7.79·10⁻¹⁹. This uses
55·1.3·10⁻²⁰+16·4·10⁻²¹ in the
proof there. Each characteristic
error |f_t+f/4±f_x| is below 10⁻¹⁷,
where f is the difference of the
fields and f_t of the velocities.

For (3) we can start with Y≤10⁻¹⁸
against the **same** reference.
Here is the transfer. Let X_* be
the complete state relative to Q
and X that of (3). On t≤0,

    Y(X_*−L(t,.5)) < 43 z²,
    ‖(X_*)_field‖∞ ≤ .171z.                                   (4)

Indeed [440's higher terms](../440-midpoint/PLAN.md#a-finite-proposal-with-two-small-variables)
have summed coefficient norm below
.17, with j≤20, k≤2 and |m|≤224.
The spatial derivative costs at
most 28 times the field bound from
these absolute sums. Time derivatives
cost at most a factor 10 on z^j
times the coefficient size since
|exp(δt)−1|≤1. This gives the
same 42 z² as in [434, (5)](../434-finite/PLAN.md#the-cost-of-omitting-the-early-nonlinear-part).
Add [440, (9)](../440-midpoint/PLAN.md#from-residual-to-error)
for (4), including 440's sup bound
on the change from Q.

Use [434's full-space norm H](../434-finite/PLAN.md#a-norm-with-the-exact-linear-growth-rate).
Here Y≤2H and H≤2Y. Write r=2⁻⁷²
and set

    Δ=L(t,a)−L(t,.5),      Y(Δ)≤9r z,
    H(t)=H(X−X_*−Δ).

The bound uses Y(G_i)<70 from
[429](../429-weights/PLAN.md#a-uniform-derivative-estimate).
As long as Y(X−X_*)≤.001 z, both
field changes are at most .172z
pointwise. By [434](../434-finite/PLAN.md#growth-through-time-zero)
the difference of the nonlinear
remainders has pointwise Lipschitz
factor at most 1.13z. Thus

    H′≤(Λ+.8z)H+11r z²,
    H(t₀)≤2[43 exp(2λt₀)+2⁻⁶⁴ exp(−ΛT)].

Divide the integrated bound by z
as in (6) there. The largest
right-hand terms are at time zero,
since Λ>λ and 2λ>Λ. We obtain

    Y(X−X_*)/z ≤ 297r + 24[43 exp((2λ−Λ)t₀)
                               + 2⁻⁶⁴ exp(−Λℓ)]
                ≤ 297r + 24[43·2⁻⁷⁶ + 2⁻⁶⁴/16] < 2·10⁻¹⁹.     (5)

Here ℓ<6, (2λ−Λ)>.46644 and
114·.46644>76·.699, using
log 2<.699 from 440's log series.
At launch the estimate holds from
the initial bounds alone. This
strict improvement closes the
assumption by continuity. It
preserves winding +2 through t=0,
by the length bound .01 for X_*+Q
in 440. Adding 7.79·10⁻¹⁹ at t=0
proves the stated starting estimate.
The smaller value for the complete
wave will also be propagated on its
own.

## Compare the rates on the entire early interval

For t∈[0,7] use the [rates of 427](../427-drift/coefficients.csv),
with

    a₀=.46645413,     d₀=.00000017206649,     l₀=2.77258872,
    |λ−a₀|<10⁻⁸,      |δ−d₀|<10⁻¹⁴,         |log(16)−l₀|<10⁻⁸.

The last bound uses the series
in 440. Approximate P′(t) by

    A(t)= d₀ exp(a₀t) [l₀−1−a₀t]/32.

To see the accuracy let h=δ(ℓ−t).
Then |h|<1.1·10⁻⁶ and

    P′(t)=z [Λ(1−exp(−h))−δ]/32.

Replace 1−exp(−h) by h with error
at most h², then Λ by λ to get
zδ[log(16)−1−λt]/32. The bracket
has magnitude below two for both
sets of parameters. Both exponentials
are below 32 since 7·.48<5 log 2.

Write b=1.1·10⁻⁶, c=1.73·10⁻⁷.
Using the derivative bound 32 for
the exponentials as functions of
their arguments gives

    |P′−A| ≤ .48b²+c b+2·10⁻¹⁴+c·8·10⁻⁸+2c·7·10⁻⁸
           < 9·10⁻¹³.                                        (6)

At any step start tₙ=(n−1)/8
with n=1,…,56 and 0≤τ≤1 use
t=tₙ+τ/8. With T_j(x)=Σ_{i=0}^j x^i/i!
form the rational polynomial

    Aₙ(τ)=d₀ [l₀−1−a₀(tₙ+τ/8)]
               ·T₃₅(a₀ tₙ) T₁₆(a₀τ/8) /32.

The absolute errors on the factors
T₃₅ and T₁₆ are at most twice the
first omitted term evaluated at
3.5 and .06, respectively. Indeed
the remaining terms have successive
ratios below one half. These bounds
give |A−Aₙ|<10⁻¹³. Thus a uniform
comparison with Aₙ costs less than
10⁻¹² extra against P′. Keeping
all coefficients allows cancellation
before bounding any error.

### What (2) would prove

The last estimates imply
P′>10⁻¹⁰ on [0,3.75] and
P′<−10⁻¹⁰ on [4,7]. For the two
signs use exp(a₀t)≥1 and evaluate
the linear factor in A at 3.75
and 4. Hence (2) gives the predicted
derivative signs.

At time zero the error against P
in the displacement is below 6·10⁻¹⁰
by [440, (12)](../440-midpoint/PLAN.md#resolve-the-small-motion-at-8π).
Integrating (2) gives

    |u(t,8π)−Q(8π)−P(t)| < 1.3·10⁻⁹,          0≤t≤7.           (7)

In particular |P|≤2b in this
interval, so the second site stays
real and positive. At all t≤4
inside this interval, P>1.3·10⁻⁹,
using ℓ>5.94, z≥1 and
|1−exp(−h)|≥.9|h|. At 5.9 the
same strict sign margin holds,
and at 6 the opposite sign margin.
Use 5.94<ℓ<5.95 and z>14 at
both times by the positive series
for exp(2.7) through degree six.
Strict decrease from 4 proves the
single return to Q(8π) through 7.
The opposite derivative signs
force an interior maximum on
[3.75,4] without excluding extra
extrema there.

These growth statements apply to
the length because the field there
is real and **positive** through
t=7 if the estimates pass. A negative
real value later would require
reversing the derivative sign to
read the growth of the length.

## Propagate the two error bounds

### Use the same polynomial steps as 395

Take exactly [440's saved cut](../440-midpoint/handoff.csv).
Both programs read this file at
that path or under the same local
name. Require SHA-256

    5e100c9c5d05c1e6203a8e5d657c8fa3f76dbc1d20a2b794c1b84c1282fd5fe4

and [440's row order, columns and
bounds](../440-midpoint/PLAN.md#two-tables).
The first two rows of the proposed
time polynomial are field and
step_velocity from those 385 entries.
The latter gives **physical velocity
divided by eight** on the field grid.

Use 352 steps of length 1/8 through
time 44. Adopt [395's equations
(4)–(6)](../395-oneleft/PLAN.md#each-step-is-a-polynomial)
with its exact joins, frequency
limit M=192, degree 18, S=5·2⁹⁶,
signed packing checks and coefficient
bounds |w[a,m]|≤2S. On each step

    W=Σ_{a=0}^{18} Σ_{m=−192}^{192} w[a,m] τ^a exp(imθ)/S,
    θ=x/8,      τ=8(t−tₙ),       tₙ=(n−1)/8.

Let R=W_tt+W_t/2−W_xx−(1−|W|²)W.
Keep 395's E₀,E₁,E₂,J, B,V and put

    L₁=lcm(1,…,18),
    F=(J/L₁+(E₁+64E₂)/18)/(64S³),
    U=(E₀+E₁+64E₂)/(64S³).

Then F bounds the integral of
‖R‖₂ over this step by [395's
refinement](../395-oneleft/PLAN.md#a-second-bound-if-a-step-is-too-expensive).
U bounds ‖R‖∞ at every time by the
sum of the absolute coefficients
including all omitted terms. Both
include frequencies through |m|=576.

### A tighter upper bound on the wave length

For this estimate use the spatial
density at the start of a step.
Write

    A_m=Σ_k w[0,k+m] w[0,k]   for 0≤m≤384,
    D(θ)=A₀+2Σ_{m=1}^{384} A_m cos(mθ).

Then D=S²|W(tₙ,θ)|² in this angular
coordinate and

    D≤B,       |D″|≤D₂=2Σ_{m=1}^{384} m² |A_m|.

As in [430](../430-bracket/PLAN.md#energy-and-two-winding-checks)
use the directions

    exp(iθ_j)=i^q (K²−j²+2iKj)/(K²+j²)
    q=0,1,2,3,     0≤j<K,       K=64.

Here θ_j also depends on the quadrant
q. Each spacing including the last
one is at most 2/K by differentiating
2 arctan(j/K). Linear interpolation
between samples of D has error at
most D₂/(2K²), by the second
derivative formula on each interval.

Put Z=2⁴⁸ and compute integer weights
d_m=⌊Z cos(mθ_j)⌋ for each point.
Let P_max be the maximum over the
256 points of

    Z A₀ + 2Σ_{m=1}^{384} (A_m d_m + max(A_m,0)).

This is an upper bound on sampled
Z D even for negative A_m. Set

    B₁=min(Z B, P_max + [Z/(2K²)] D₂),
    Cₙ=(ceil √(B₁/Z) + V)/S.                                   (8)

The term V from 395 bounds the
remaining time powers before division
by S. Thus |W|≤Cₙ over this entire
step. Using B alone can lose the
cancellations near the short arrows.

### A mass of 9/8 at every step

Require Cₙ≤2. For f=u−W and
v=f_t+f/4 suppose Y=Y(f,f_t)≤1/32.
Then ‖f‖∞≤Y as in 440. The
calculation of [395](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion)
gives

    L₀=μ²+17/16,     L=max(L₀, 3(Cₙ+1/32)²−L₀),
    (Y²/2)′ ≤ −Y²/4 + L ‖v‖₂ ‖f‖₂ + Y ‖R‖₂.

Indeed the matrix in the cross
term has eigenvalues L₀−|w|²
and L₀−3|w|² at each point w
of the segment between W and u.
Use the absolute bound on both.
Writing x=(L/(2μ)−1/4)/8, put

    Hₙ=1+x+x²/[2(1−x/3)],
    yₙ=up₉₆[ Hₙ(yₙ₋₁+F) ].                                    (9)

Here up₉₆ rounds upward to a
multiple of 2⁻⁹⁶. We have 0<x<1
and exp(x)≤Hₙ by bounding
(k+2)!≥2·3^k. Integrate the
norm inequality, regularizing at
zero as in 395. A strict yₙ<1/32
improves the assumption and proves
Y≤yₙ through the step. Continue
by exact joins. As in 434 this
applies to energy solutions by
smooth approximation.

Use two separate sequences, starting
at up₉₆(7.79·10⁻¹⁹) and up₉₆(10⁻¹⁸),
for the complete motion and (3).
The primary bound on the complete
wave therefore does not increase
to cover the perturbed launches.

### Test the velocity forecast without a time grid gap

For the complete wave through
step 56 put k₀=up₉₆(10⁻¹⁷) and

    kₙ=up₉₆[kₙ₋₁+(12yₙ+U)/8].                               (10)

Use the complete y sequence. This
bounds ‖v±f_x‖∞ throughout step n.
As in [440](../440-midpoint/PLAN.md#from-residual-to-error)
the transport forcing apart from
damping is the difference of
(17/16)u−|u|²u evaluated at u,W
and the negative residual. The
derivative norm is at most 12 for
|u|≤2+1/32. Integrating along each
characteristic and dropping damping
gives (10) with continuous derivative
representatives across joins. Thus
|u_t−W_t|≤kₙ+yₙ/4.

At 8π the coefficient of τ^a in
W_t for 0≤a≤17 is

    b_a=8(a+1) Σ_m (−1)^m w[a+1,m]/S.

Let pₙ be the sum of absolute
differences between these b_a and
the corresponding coefficients
of Aₙ. Then

    |u_t(t,8π)−P′(t)| ≤ pₙ + kₙ + yₙ/4 + 10⁻¹².               (11)

This holds at every time of the
step, including its endpoints.
We will report the discrepancy
between polynomials separately
from the cost of propagation. A
large sum of absolute coefficients
can overestimate the maximum
error of a polynomial.

## Two independent tests of permanence

At any of our seven late cuts take
y from the relevant sequence. Use
[430's endpoint formulas](../430-bracket/PLAN.md#energy-and-two-winding-checks)
with the following changes.

* Use E_ref there for the reference
  energy upper bound, computed with
  352/7 in place of 16π and with
  the actual **physical** velocity.
  Use

      E_up=(√E_ref+3y)².

  Indeed the triangle inequality
  of [395, (3)](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion)
  gives this estimate since
  |u|+|W|≤4+1/32<5 and

      (1+1/(4μ))²/2 + 1/2 + 25/(4μ²) < 9.

* Use K=256 at the cut, with 1,024
  directions of the form in (8)
  including the closing edge. For
  each m=1,2 in turn use 430's
  **projection** lower bound p for
  Re(exp(−imθ)u). Independently
  use its **polygon** lower bound
  h for the minimum length, winding
  and sign test at zero. In detail,
  if the endpoint field coefficients
  are A_j in units 1/S set

      D_l=Σ |j−l| |A_j|/S,
      p=min sampled Re(exp(−imθ)W) − D_m/K − y,
      h=min sampled |W| − 2D₀/K − y.

  A nearest sample lies within
  angle 1/K. Each polygon edge
  and the corresponding true arc
  lie within 2D₀/K+y of the first
  vertex. Thus when h>0 the polygon
  has the true winding by linear
  homotopy. Use [430's oriented
  ray rule](../430-bracket/PLAN.md#energy-and-two-winding-checks)
  including its conventions at
  vertices. Use W(0)−y for a lower
  bound on Re u at position zero.

Use the following strict thresholds.

| m | Energy ceiling | Length threshold |
| ---: | ---: | ---: |
| 1 | 1.04 | .10 |
| 2 | 1.85 | .29 |

Require valid error propagation and
E_up below the ceiling. Accept the
projection test if p exceeds the
length threshold. Indeed the rotated
field stays in the right half-plane,
so the original winding is m and
the real part at zero is positive.
Accept the polygon test if h exceeds
the threshold, the polygon winds m
times and W(0)−y>0. Either success
suffices on its own.

By [410's neck inequality](../410-boundaries/PLAN.md#the-neck-inequality-on-the-longer-ring)
the stationary dip of winding m
has minimum length below the threshold
and energy above the ceiling. To
leave winding m the minimum must
first reach the stationary minimum.
At that instant the energy would
be at least the stationary energy,
impossible by dissipation. This
argument also works for rough
nonreflected data by energy continuity
and smooth approximation. For reflected
solutions the real sign at zero stays
positive. By [430's convergence
argument](../430-bracket/PLAN.md#a-permanent-count-requires-the-whole-ring)
the final profile is the uniform
twist with that winding and sign.

Test the real part at 8π by direct
evaluation of W there with ±y.
Two strict opposite signs at
successive late cuts force a zero
between them at this site for a
reflected motion. With no reflection,
a change of winding forces a zero
somewhere. No exact count of such
zeros is asserted.

### Which half keeps the bracket?

For this consequence take the complete
family, or fix **one** T≥120 in the
finite family. In the latter allow
a reflected launch error D(a) real
analytic in H¹×L² on an open
neighborhood of [.45,.55] and
satisfying the error bound of (3)
throughout this interval. This
includes the pure launches D=0.
The endpoint results of 430 and
[434](../434-finite/) apply at
.45 and .55 to these respective
families.

* If the midpoint test proves +1,
  compare .45 to .5. There is an
  odd number of transitions into
  or out of the uniform +2 twist
  positive at zero in (.45,.5).
* If it proves +2, use (.5,.55)
  for the same conclusion.

Indeed the endpoints of the chosen
interval have the respective +2
and +1 outcomes, both positive at
zero. Apply [430's transition
argument](../430-bracket/PLAN.md#count-only-what-the-bracket-forces)
on that interval. For finite launches
the hypotheses on D are stronger
than [434's](../434-finite/PLAN.md#why-the-bracket-holds-on-each-perturbed-curve).
In particular there are only finitely
many changes. Every transition into
or out of this +2 state has a +2
single dip at the boundary. The
interval must have an odd number
of such transitions by comparing
its endpoint labels. A touch with
the same label on both sides does
not count. In the finite family (3)
also protects a neighborhood of
radius 2⁻⁷² about .5. We make no
claim about uniqueness, or about
any switches in the other half.

## Finite controls before scoring

Use standard Python, one CPU,
integer and exact rational arithmetic.
No pilots. Keep every grid, time
and threshold fixed. The [handoff](../440-midpoint/handoff.csv)
is the only input table. Use the
427 rate intervals by proof review.
For the command-line run allow the
following files locally or in their
original locations.

* Use [395's series.py](../395-oneleft/series.py)
  unchanged to propose the steps,
  [oneleft.py](../395-oneleft/oneleft.py)
  for the driver and the [395
  checker](../395-oneleft/check.py)
  as `check395.py` for the full audit.
* Use [430's bracket.py](../430-bracket/bracket.py)
  and [checker](../430-bracket/check.py)
  as `check430.py` for the two
  endpoint routes. Keep original
  helpers unchanged. The new Y
  propagation, radius and energy
  corrections are specified here.

### steps.csv

Give 352 rows in n order, using
integer fields

    n b v e0 e1 e2 j d2 peak cap complete96 finite96 k96 fit24 transfer24 slack24

Use 395's B,V,E₀,E₁,E₂,J in
columns b through j. Use D₂ for
d2 and P_max for peak in (8), with
cap=Cₙ S an integer. At the point
of testing (9) take min(Cₙ,2)
in L, recording any Cₙ>2 as
invalid. Save both yₙ in units
of 2⁻⁹⁶. A bound is valid through
n if all caps through n pass and
all its own recorded values so
far are strictly below 1/32.
Continue all sequences after a miss
as diagnostics only. A late failure
does not remove a valid earlier
certificate.

Through step 56 give kₙ in units
of 2⁻⁹⁶. Give fit24 for pₙ,
transfer24 for kₙ+yₙ/4, each rounded
up in units of 10⁻²⁴. Use the
complete bound only. Give

    slack24=10¹⁴−10¹²−fit24−transfer24.

A strict positive slack at all
56 steps together with valid
complete propagation through 56
certifies (2). Give zero from
k96 through slack24 after step 56.

### endpoint.csv and margins.csv

Use steps n=160,192,224,256,288,
320,352 in order. Give 2,695 rows
in `endpoint.csv` with columns

    n k field velocity

where k runs from −192 to 192 within
each step, and the last two values
are the endpoint field and physical
velocity times S. Remember the
factor eight for the velocity.

Use `margins.csv` in order n, case,
m with case 0 for the complete
trajectory, case 1 for (3) and
m=1 then 2, giving 28 rows,

    n case m valid y96 d0 dm proj length p h start low high ref upper winding projection polygon

Use valid=1 for valid propagation
through that step, zero otherwise.
Give y96 from that step's case.
From d0 through upper use units
of 10⁻¹⁸. Use D₀,D_m rounded up.
Use proj,length for the two sampled
minima before allowances, rounded
down. Give p,h rounded down and
start for W(0)−y rounded down.
Give low,high for W(8π)−y and
W(8π)+y rounded down and up
respectively. Give ref and upper
for E_ref,E_up rounded up. Calculate
each bound before rounding any
components.

Give the polygon winding if the
saved h is strictly positive and
the sequence valid, 99 otherwise.
Use projection and polygon for
the two acceptance flags, one for
success and zero otherwise, reading
all strict tests from saved bounds
including the energy upper bound
and validity. The low and high
tests likewise need a valid sequence.
Give all entries even if diagnostic.
For each case take the earliest
cut accepted by at least one test
for either target. Report both
tests separately. No two valid
successes can give different counts
in one case, or between cases since
the 10⁻¹⁸ starting error also
covers the complete state.
If no test passes for a case,
leave it unresolved.

### Forecasts

Test the following separately.

1. All 56 complete early checks
   have positive slack with valid
   propagation. Thus the velocity
   prediction, sign and return
   results hold through 7.
2. Each propagation remains valid
   through time 44, with its final
   y below .01.
3. For each case the strict signs
   from low at 20 and high at 44
   are positive and negative,
   respectively.
4. For each case at 44 predict
   success at +1 by the polygon
   test. Also predict success by
   projection at +1. No early cut
   before 44 needs to succeed for
   these two forecasts.

Retain all misses including equality
on a strict prediction. A failure
of the extra y<.01 forecast leaves
(9) usable whenever its own validity
tests pass. Keep the conclusions
of each successful test separate
from any forecast it contradicts.
A failed prerequisite or disagreement
leaves dependent claims open.

### Independent checks

Check numeric inequalities in
(4)–(7), the growth and operator
bounds, and all constants for the
energy and early velocity tests by
rational arithmetic. Treat
[427's certified intervals](../427-drift/coefficients.csv)
as analytic inputs using rounded
a₀,d₀ and the stated tolerances,
together with 440's rate bounds.
Check the analytic steps by proof
review.

* The driver uses [395's residual
  evaluation](../395-oneleft/oneleft.py)
  and exact time sums at the joins.
  For (8) form complex powers of
  the integer numerators, taking
  floors only after dividing by
  the exact denominator. Use the
  positive frequencies of the
  density. For Aₙ use factorials
  and direct powers. At the cuts
  use [430's summation](../430-bracket/bracket.py),
  positive real ray and direct
  energy bound. Round square roots
  in the final expressions by
  integer square root with the
  denominator of the additive
  rational part included before
  rounding.
* The checker takes the 395 residual
  entries, D₂, P_max and fit24
  as given for the **default** check.
  Require B≥0, 0≤D₂≤384²B and
  0≤P_max≤(Z+1)B, and nonnegative
  residuals and fit24. Indeed the
  sample numerator exceeds the
  sampled Z D by at most the
  absolute sum of the nonconstant
  coefficients. Check Cₙ S and all
  error roundings against adjacent
  integers. Verify every endpoint
  via [430's Horner evaluation](../430-bracket/check.py),
  polygon rotated by −i and separate
  energy calculation, testing the
  saved roundings by exact inequalities
  including signs before squaring.
* A **full** replay with `--details`
  must regenerate every polynomial
  and check the starting pair, all
  joins and endpoints by Horner
  evaluation with derivative. Use
  [395's independent cubic and
  density check](../395-oneleft/check.py).
  For (8) compute the cosine
  numerators by the scalar recurrence
  for cos(mθ) from cos θ, clearing
  denominators. Use both halves
  of the density by symmetry. For
  Aₙ form the polynomial with
  Horner's rule and check fit24
  including its adjacent tick.

Both programs check all headers,
counts, order and the stated
controls and forecasts by default,
with the polynomial verification
in the checker reserved for the
full replay. Only that replay with
440's own checks verifies the
entire transfer. Aim for minutes on
one CPU for the driver and longer
for the full replay. Cache weights
between steps and release each
polynomial after use.
