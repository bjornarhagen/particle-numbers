# 405 · Does the faster motion leave one turn?

[392](../392-crossover/) predicts when
one dip reverses. [402](../402-branch/)
follows the limiting motion of two dips
from the remote past to a cut when the
leading alternating amplitude reaches 1/16.
Can we get the final count for that motion
and for sufficiently small launches that
approach it?

## Predictions

Use the complex wave on the ring of
length 16π with damping 1/2,

    u_tt + u_t/2 = u_xx + (1−|u|²)u.

Let Q be the stationary two-turn field of
402. Its two shortest arrows are positive
and real at 0 and 8π. Write P for the
alternating field P_B normalized by P(0)=1.
Let Λ be its growth rate. Use U for the
complete limiting field of 402,

    (U−Q,U_t) = −exp(Λt) (P,ΛP)/16 + O(exp(2Λt))
                                      as t→−∞.             (1)

We make the following predictions.

* At time 20, U has **one positive turn**
  and energy below .939, protecting that
  winding forever. At time 6 its first
  center is negative and the second is
  positive. A separate forecast asks for
  energy below .8 at time 20.
* U has **exactly one zero** over all
  space and time. It is transverse and
  occurs at (t,x)=(t₀,0) for some 0<t₀<6.
  Aim to enclose t₀ in an interval shorter
  than 10⁻¹⁰.
* For the small launches below, predict
  permanent +1 and a common leading formula
  for **both first and last zero times**.
  With a further bound on the initial peak
  slope and velocity predict a single
  transverse zero for all sufficiently
  small launches in the family.

The earlier [finite launch](../395-oneleft/)
has a known answer. We use different data
here. Every claim about the continuum
motion needs the analytic argument, full
verification of 402 and the indicated
independent checks below. There have been
no pilot runs forward from the cut.

### Which small launches?

Use the real projections [defined in
392](../392-crossover/PLAN.md#data-and-predictions).
Let c be the coefficient of equal growth
at rate λ and b the alternating coefficient.
Thus 0<λ<Λ. Take any sequence of solutions
u with initial data in H¹×L² satisfying

    0<|b|→0,       |c|/|b|^(λ/Λ) → 0,
    ‖(u(0)−Q,u_t(0))‖ ≤ D(|c|+|b|)                         (2)

for fixed D. No symmetry is required.
Set

    T=log(1/(16 |b|))/Λ,       x₀=0 for b<0 or 8π for b>0.

Predict that every zero in the entire future
of such a launch satisfies

    time = T+t₀+o(1),       position = x₀+o(1)              (3)

uniformly over its zeros, measuring distance
around the ring. At least one zero occurs
for every sufficiently late member of the
sequence. Its winding before the first zero
is +2, and after the last zero it is +1.
Among smooth launches, or more generally
C¹ field and continuous velocity, predict
a unique zero with invertible derivative
if also

    ‖u_x(0)‖∞ + ‖u_t(0)‖∞ = o(exp(T/4)).                   (4)

A bounded initial maximum suffices.

In particular take the pure motions of 392
with |c|=ε and |b|=ε^q for 1<q<Λ/λ.
After one dip reverses and passes its
old minimum, predict one crossing at

    (q/Λ) log(1/ε) + t₀ − log(16)/Λ + o(1).

For any sequence in (2) with |b| halved
at each step, the **extra wait per halving**
for the first zero tends to log(2)/Λ by
subtracting (3). The formula concerns
the alternating regime. It gives no
numerical threshold for how small a launch
must be, no conclusion for two comparable
growing terms at departure, and no
uniqueness claim under (2) alone.

## What would suffice for the complete motion?

Start with the [integer data of 402](../402-branch/handoff.csv)
at time zero. The earlier proof gives
|U|>.04 and winding +2 throughout t≤0.
It bounds the errors in both columns at
the cut. We need new bounds for later times.

### Reuse the residual test with nonzero starting errors

Write M=192, P₀=18, S=5·2⁹⁶ and G=2⁹⁶.
On each step n=1,…,160 of length 1/8 take

    τ=8t−(n−1),   W=Σ_{a=0}^{P₀} Σ_{m=−M}^M
                          w[a,m] τ^a exp(imx/8)/S.

Use the two integer columns after m in
the cut table as w[0] and w[1] on the
first step. In particular w[1]/S is
velocity **divided by eight**. On each
step use the [proposal, joins, full cubic
and residual checks of 395](../395-oneleft/PLAN.md#each-step-is-a-polynomial)
unchanged. They apply to any integer
starting arrays satisfying the size checks.

For e=U−W and v=e_t+e/4 use the error
norm and characteristic combinations

    Y²=∫ [ |v|²+|e_x|²+(7/4)²|e|² ] dx,
    q_±=v±e_x.

The [bounds (14) of 402](../402-branch/PLAN.md#data-for-the-next-calculation)
give initial upper bounds y₀=2⁻⁴⁵ on Y
and k₀=2⁻⁴² on both sup norms of q_±.
Use the coarse bound y_n and refined
bound z_n on Y of 395 starting **both**
at y₀. In particular with the step
residual data E₀,E₁,E₂ the pointwise
residual bound and coarse updates are

    r_n=(E₀+E₁+64 E₂)/(64 S³),
    y_n ≥ (9/8)(y_{n−1}+r_n),
    k_n ≥ k_{n−1}+y_n+r_n/8.                               (5)

Take the least multiple of 1/G allowed
at each update, using the new y_n for
k_n. The coarse estimates require the
13/8 radius cap and y_n<1/256 through
the step. Then |e|≤y_n, |e_x|≤k_n
and |e_t|≤k_n+y_n/4 throughout, by
[399](../399-singlezero/PLAN.md#why-the-errors-control-the-derivatives).
The refined estimate uses the [integrated
residual and three radius caps](../395-oneleft/PLAN.md#a-second-bound-if-a-step-is-too-expensive)
from 395 and the same upward rounding.
It gives the additional bound |e|≤z_n
if its own caps and z_n<1/256 pass through
that step. The smaller valid Y bound may
be used in the winding and energy checks.
The rectangle check uses only the coarse
estimates.

These estimates require no further
smoothness of (1). The energy inequalities
apply by approximation. The cut data for
U,U_t are C¹ and continuous respectively
by (12) in 402. The fields remain so
on finite time windows. Indeed use the
transport representation from 402 for
U_t+U/4±U_x, with continuous forcing
U/16+(1−|U|²)U and continuous initial
data. This first gives continuous space
and time derivatives, then the ordinary
characteristic estimates for the error.

### Protect the remaining turn

At steps 48 and 160 save the final trace
of the reference field and velocity on
that step in units of 1/S. Apply [the
two center signs, final half-plane test
and energy test of 395](../395-oneleft/PLAN.md#step-and-endpoint-records)
with these traces and new bounds.

In particular at t=6 ask for real W
below −1/64 at x=0 and above 1/64 at
x=8π. At t=20 ask for the cosine lower
bound on Re(−exp(−ix/8)W) above 1/32.
Since the field error is below 1/256,
this last test implies winding +1. Use

    E(U) ≤ (√E_ref+2 min{valid Y bounds})².

Test the strict thresholds .939 and .8
by positive squaring as in 395. Energy
below .939 excludes every later zero by
the [radial barrier](../395-oneleft/PLAN.md#the-two-minima-and-the-initial-turn-count).
These two final checks would establish
one permanent turn even if the early
signs or the zero location test failed.

### Count all crossings

Use the [dyadic rectangles of 399](../399-singlezero/PLAN.md#exclude-whole-rectangles-at-once)
without changing the grids, tolerances
or subdivision rule. Estimate the field
at each center and exclude a whole
rectangle and its reflection by the
variation test (3) there. Use the new
values of y_n in each step. The same
signed Fourier symmetry holds for W
because all coefficients are real.

From all remaining rectangles and their
reflections take the [one enclosing box
of 399](../399-singlezero/PLAN.md#use-one-box-around-all-remaining-possibilities)
in the chart around x=0. Use the new
y_n and k_n to obtain the same derivative
bounds p,q,a,b′ for U. Require

    Re U_t ≤ −p<0,       Im U_x ≥ q>0,
    |Re U_x| ≤ a,        |Im U_t| ≤ b′,       pq>a b′.

Any average derivative on a segment in
the box satisfies these entry bounds,
so it has strictly negative determinant.
Two distinct points cannot have the same
image. The change from two turns to one
forces a zero. All zeros are confined to
this box, so there is exactly one and
its derivative is invertible. Reflection
followed by conjugation preserves (1).
Uniqueness therefore puts the crossing
on x=0 since the box misses x=8π.

The checks for W use the same derivative
bounds, and W(t,0) is real, positive at
time zero and negative at time 6 under
the sign checks. Find the unique root of
that polynomial trace over [0,6] to
consecutive grid points in units of 2⁻⁴⁸,
or a singleton if exact. The bound for
t₀ uses the [time allowance of 399](../399-singlezero/PLAN.md#locate-the-zero-more-accurately)
on both sides, with Y₀ the largest coarse
bound over the steps intersecting the
enclosing time interval in positive length.
Retain the position allowance test as a
separate check on the segment estimate
even though the exact solution is symmetric.

## Return from the limit to launches

By translation through 8π we can take
b<0 throughout. In that case x₀=0. By
[402](../402-branch/PLAN.md#why-this-solution-is-the-limit),
u(T+t) and its velocity approach the
state of U(t) in H¹×L² uniformly on each
bounded window in t. Thus the fields
converge uniformly in position as well.
All these energy solutions are continuous
in space and time.

### Before, during and after the window

Choose a fixed large R. Over **every**
original time 0≤s≤T−R the size in
[392](../392-crossover/PLAN.md#two-growing-terms-in-the-nonlinear-estimate)
satisfies

    |c| exp(λs)+|b| exp(Λs) ≤ o(1)+exp(−ΛR)/16.

Indeed this holds at the upper endpoint
by (2), and the size is increasing.
The estimate of 392 extended as in 402
therefore applies from launch throughout
this interval if R is large enough. It
bounds the norm of the perturbation by
a fixed multiple of the displayed size.
By increasing R first, then taking late
members of the sequence, we can make the
field change from Q smaller than .1 in
sup norm. Since |Q|>.19, winding stays
at +2 there.

At time T+20, the strict winding and
energy margins for the limit transfer
by uniform convergence of the field and
continuity of energy in the state norm.
Thus the final winding result persists
for all later times. At least one zero
occurs in [T−R,T+20].

If the single-zero test passes, remove
any fixed open neighborhood of (t₀,0)
from [−R,20] times the ring. The length
of U has a strictly positive minimum
on the remaining compact set if nonempty.
Uniform convergence excludes all zeros
there for the shifted waves. This proves
(3). In particular, taking the first and
last time is legitimate since the zero
set is nonempty and compact for each
such launch. Invariance of winding on
zero-free intervals gives the counts
before and after these times.

### Why the peak condition permits counting individual zeros

Assume also (4). Set e(s)=u(s)−U(s−T)
in original time s. The two characteristic
errors

    e_t + e/4 ± e_x

obey the transport equations with decay
1/4 and continuous forcing

    e/16 + (1−|u|²)u − (1−|U|²)U.

Its sup norm is at most C‖e‖∞ uniformly
through s=T+20. Indeed the initial energies
are bounded, energy decreases, and the
limiting energy in (1) tends to that of Q
in the past. Hence the states are bounded
in H¹×L² by [355](../355-dip/PLAN.md#what-compactness-gives-without-the-lower-barrier),
and both fields are uniformly bounded.

Initially the two errors have sup norm
o(exp(T/4)). For the limiting field at
−T use the bounded derivatives of W from
402 and its bounds (11)–(12). Along each
characteristic to time T+t the initial
term therefore tends to zero uniformly
for t in [−R,20].

For the integral take any fixed A>R.
Up to original time T−A the contribution
at T+t is at most a constant times
exp(−(A−R)/4), by integrating the decay.
From T−A onward the sup norm of the
forcing tends to zero by convergence on
the fixed shifted window [−A,20]. Taking
the sequence limit first, then A→∞, shows
both characteristic errors vanish uniformly
on [−R,20] in shifted time. Together with
the field bound this gives C¹ convergence.

Take a small closed rectangle about the
unique limiting zero. Its derivative bounds
can be slightly relaxed while retaining
strict signs and determinant margin by
continuity at the crossing. The nearby
waves inherit the relaxed bounds by C¹
convergence. The segment argument gives
at most one zero there, and (3) together
with existence gives exactly one. This
proves the claim under (4). The pure
launches stated after (4) use fixed smooth
directions with coefficients tending to
zero, so their initial maxima are bounded
and (2) follows from 1<q<Λ/λ.

## Finite challenges before scoring

Use standard Python alone on one CPU.
Use exact integers and fractions,
including the outward trigonometric error
budgets of 399. The earlier certificates
and cut are known. Keep misses, including
equality on strict tests. A failed check
or disagreement leaves every conclusion
using it open. The analytic arguments
require proof review.

### The only input data

Use [402's cut](../402-branch/handoff.csv).
Require SHA-256 of the exact bytes

    4ac5d03a3d0da300db7d4317adc057eac2937885b8c4f72601e20a97cfa51a2d

and the [format and scale of 402](../402-branch/PLAN.md#save-four-tables),
including all 385 frequencies in order.
The digest identifies the input. The
[mathematical audit](../402-branch/check.py)
separately checks how each coefficient
was obtained and proves the required
starting error bounds with the estimates
of 402.

Use these earlier programs without editing
them. In the project use their original
locations. In a separate run use the
following local names along with
`handoff.csv`.

| Source | Local name | Use |
| --- | --- | --- |
| [395 series.py](../395-oneleft/series.py) | `series.py` | Proposed polynomial on one step |
| [395 oneleft.py](../395-oneleft/oneleft.py) | `oneleft.py` | Step and endpoint bounds |
| [395 check.py](../395-oneleft/check.py) | `audit395.py` | Independent residual and endpoint checks |
| [399 singlezero.py](../399-singlezero/singlezero.py) | `singlezero.py` | Rectangle construction, enclosure and bracketing |
| [399 check.py](../399-singlezero/check.py) | `audit399.py` | Independent center and enclosure checks |

Do not use the earlier launch functions,
initial error values or output tables of
395 and 399. Call the polynomial proposal
with the new arrays directly and check
the joins to subsequent starts.

### Save and score all four tables

Use the exact field meanings, units,
headers, order and row counts of the
corresponding tables in 395 and 399,
with the new initial data and bounds.
Check each field independently as below.

* [Steps and endpoints](../395-oneleft/PLAN.md#step-and-endpoint-records).
  In `steps.csv` give 160 rows. Predict
  both error estimates valid, the first
  radius cap sufficient throughout and
  even y₁₆₀<10⁻⁵. Require y,z below 1/256
  for the respective estimates. As in 395
  retain all estimates for diagnostics,
  with a failed method invalid thereafter.
  In `endpoint.csv` give 770 rows with
  both traces at times 6 and 20. Predict
  both center signs with the stated 1/64
  margins, the final projection bound
  above 1/32, the smaller valid error
  below .001 and both energy checks as
  stated earlier.
* [Rectangles and derivatives](../399-singlezero/PLAN.md#tables-and-numerical-predictions).
  Give 160 rows in `errors.csv`, with
  y from `steps.csv` and k from (5).
  Predict k₁₆₀<10⁻⁴. Include every leaf
  in `boxes.csv` and predict fewer than
  50,000 with at least one unresolved.
  Require full coverage with no overlapping
  interiors. Use the exact stopping rule
  with time grid 2¹³ and space grid 2¹⁸,
  center tolerance 2⁻⁴⁰ and space first
  on ties of the two variation bounds.
* Predict the same derivative and location
  margins as in 399. Require the remaining
  box inside the chart, with its times
  strictly in (0,6), its duration below
  1/32 and its upper half-width ρ below
  1/1024 in physical space. Predict
  p>.01, q>.2 and require the determinant
  test. Require the reference time bracket
  inside the box. Predict the expanded
  time interval and twice the position
  allowance each below 10⁻¹⁰.

Use the same five zero placeholders as
399 on steps outside the remaining box.
If there is no unresolved rectangle or
the axis signs at the ends of [0,6]
fail to bracket a root, retain the boxes
and use zeros for all intersection,
derivative and time bracket fields,
marking the failure. If a coarse step
fails, any later rectangle results are
only diagnostic. Keep the endpoint tests
separate from the claim of uniqueness.

### Driver and audit

The driver uses `series.propose` with
the cut arrays or the exact previous end
trace. Use `oneleft.ledger` starting at
the new y₀ for both bounds, `outcome`
for 395's endpoint tests and integer
division with upward rounding for k.
Use the five weights, cover and final box
routines of `singlezero.py` with the new
data, including its integer bisection for
the reference root and its half-angle
intervals for the centers.

The checker rebuilds the error sequences
from the tables by exact adjacent grid
inequalities, including radius tests and
the first failure of either method if
any. Check the duplicated y field. Use
the independent endpoint tests of 395
and the tree, area, hull and location
tests of 399. Use their constant checks
including both the exponential and
harmonic accuracy budgets.

**Full verification needs `--details`.**
On each step recompute a proposed polynomial
from the specified cut or the exact previous
end. Treat each proposal as untrusted. Use
`audit395.check_series` to verify sizes,
residuals, cubic terms, radii data and
coefficient rounding, with its separate
signed base and order of multiplication.
Check every join and both final traces
by exact Horner evaluation. Use
`audit399.coefficients`, `centers` and
`on_axis` to verify derivative sums and
values, every rectangle center via the
independent exponential series and the
reference time bracket via exact signs.
Print outward bounds on the accepted
location. Without this option the checker
assumes the stored residuals, traces,
derivative data and centers. Expect
minutes per full pass on one CPU.
