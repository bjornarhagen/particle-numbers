# 430 · Bracket an actual change from two turns to one

Can we force a switch into a **chosen
interval** of settings, without finding
the exact setting or assuming the list
of switches is short?

We predict an odd number of switches
in (.45,.55) away from or back to a
particular positive two-turn profile.
At every sufficiently late time some
setting in that same interval should
put a zero at the **second** of the
two initial dips.

## Settings and predictions

Use the [launch curves of 410](../410-boundaries/PLAN.md#choose-comparable-motions)
with both signs positive in the
reflected complex wave

    u_tt+u_t/2=u_xx+(1−|u|²)u,        u(t,−x)=conj(u(t,x))

on the ring of length 16π. Start from
the repeated dip Q with Q(0)=Q(8π)>.19.
Use [429's clock](../429-weights/PLAN.md#fix-the-settings-and-the-clock)
for the complete motions. At time t
the linear part of their leading
departure relative to Q is

    [(1−a)/16] exp(λt) G_C + [aχ/16] exp(Λt) G_B,
    χ=exp(−(Λ−λ)log(16)/λ).

The two field components of the growing
states take values 1,1 at zero and
1,−1 at 8π. Thus the first arrow
receives both outward pushes and
the second receives competing ones.

Use two versions of the family.

1. The complete motions with exactly
   these leading terms and remainder
   O(exp(2λt)) in H¹×L² as t→−∞.
2. The pure launches of 410 for
   **each fixed sufficiently large**
   preparation time T. Use exactly
   the two leading terms and no
   remainder at t=−T+log(16)/λ.
   This gives the two initial weights
   of 410, (1−a) exp(−λT) and
   a exp(−ΛT).

At each of t=20 and t=24 predict
these strict bounds, with θ=x/8 and
E the energy in 410.

| Setting a | Winding m | Energy | Throughout the ring |
| ---: | ---: | ---: | --- |
| .45 | +2 | E<1.85 | Re(exp(−2iθ)u)>.29 |
| .55 | +1 | E<1.04 | Re(exp(−iθ)u)>.10 |

We predict for **both** versions

* From time 20 onward both endpoint
  windings are permanent. The final
  profiles are uniform twists positive
  at zero. At a=.55 at least one
  zero occurs at x=8π during 0<t<20.
* Inside (.45,.55) there is an odd
  number of switches between the
  indicated +2 outcome and another
  uniform outcome. Each switch here
  compares the intervals on opposite
  sides. The dip at the switch itself
  still has winding +2.
* Either the first such switch from
  the left has its dip at 8π, or
  there are at least three transitions
  between distinct uniform outcomes
  in the bracket.
* At **every** t≥20 there are only
  finitely many settings in the
  bracket giving a zero at x=8π,
  and an odd number where the sign
  there changes as we vary a.

We give no uniqueness, order of
contact or monotonicity assumption
for a switch. We cannot use the
two endpoints alone to decide the
location of the first switch inside
the bracket, the actual site of
that dip, or whether .5 lies before
or after it. Nor do we exclude switches
outside the bracket. The zeros as
a function of setting need not count
the changes of final profile.

## What the endpoint tests imply

### A permanent count requires the whole ring

Use the [neck inequality of 410](../410-boundaries/PLAN.md#the-neck-inequality-on-the-longer-ring)
with its verified [minimum lengths](../410-boundaries/dips.csv)
and [stationary energies](../410-boundaries/states.csv).
For m=2 and m=1 respectively, let
r_m be the minimum length in a
stationary single dip of winding m
and E_m its energy. We have

    r₂<.29,       E₂>1.85,
    r₁<.10,       E₁>1.04.

Every state of winding m with
minimum exactly r_m has energy at
least E_m. Thus take the open set
in the reflected space with

    winding m,     u(0)>0,     min |u|>r_m,

where u(0) denotes position zero.
A boundary point still has positive
minimum at least r_m, so still has
the same winding and sign at zero.
Its minimum has to be r_m. Energy
decreases, so once inside with E<E_m
a trajectory can never leave. By
[410's convergence](../410-boundaries/PLAN.md#what-happens-at-long-times)
the only possible limit is the
uniform profile of winding m and
that sign. Indeed the limit preserves
sign and winding by the minimum
bound, excluding any standing wave,
and a dip of that winding would
require E_m.

The table's lower bound ensures
membership. Multiplying u by
exp(−imθ) gives an entire curve in
the right half-plane. Its winding
is zero by straight-line contraction
to one. This proves winding m for u,
positive value at zero and minimum
above r_m. An independent route
below tests these three conditions
without requiring one common half-plane.

For the pure launches, at each fixed
time in this clock we have convergence
to the complete state as T→∞ by
[410](../410-boundaries/PLAN.md#shifted-convergence-and-energy).
The H¹×L² convergence gives uniform
convergence of the fields and convergence
of the energies. Transfer all strict
tests at the two settings and two
times for sufficiently large T.
No numerical T is asserted. The
same argument at time zero gives
positive field values at 0 and 8π
from 429.

### A late zero at a specified site

Suppose both trajectories are inside
their corresponding open sets below
the energies E_m at a common cut.
Then at every time from the cut onward
the endpoint a=.45 has positive real
value at 8π and a=.55 has negative
real value there. This follows
directly from the projection test.
It follows also just from the open
sets and reflection. For a phase
lift starting at zero on a nonzero
field with positive value there, the
conjugate reflection extends the lift
by oddness to negative positions.
Thus its end values at 8π and −8π
are opposites differing by 2πm,
so the sign at 8π is (−1)^m.
In particular a=.55 has passed through
zero there since time zero.

Fix any such time, using either the
complete family or one fixed pure
family. The trace at 8π is a **real
analytic** function of a on an open
neighborhood of the closed bracket.
This is [410's analytic dependence](../410-boundaries/PLAN.md#analyticity-in-the-setting)
at a fixed finite time and continuity
of evaluation on H¹. With the two
strict opposite endpoint signs this
function has only finitely many zeros
there, since an accumulation would
force identical vanishing. Its sign
reverses at precisely the zeros of
odd order. Thus there is an odd
number of those. At position zero
the endpoint signs agree and the
same count is even. This statement
concerns multiplicities in **setting**,
without a simplicity assumption or
a count of crossings in time.

As the observation time tends to
infinity in either fixed family,
any accumulation setting of these
zeros must be a change of final
profile. At a uniform outcome,
choose a fixed late time with the
state in an open neighborhood giving
convergence and keeping the field
nonzero from then on. Such a neighborhood
follows by exponential stability in
the reflected space [in 410](../410-boundaries/PLAN.md#one-local-decision-about-convergence)
and the positive minimum of the
uniform wave. Continuous dependence
in the setting rules out the indicated
accumulation. If the pure preparation
times also tend to infinity, the
same assertion holds for accumulation
at changes on the complete curve,
by uniform convergence on a small
interval of settings at that fixed
late checkpoint from [414](../414-delays/PLAN.md#step-9-how-close-are-the-finite-launch-switches).

### Which transitions can separate these endpoints?

Label a uniform outcome by (m,b)
where m is its signed winding
and b its sign at zero. Use
[419's finiteness result](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes)
for each family. Except at finitely
many settings the outcomes are
uniform, with a fixed label in each
intervening interval. Call a change
a **transition** if the labels on
its two punctured sides differ.
An isolated nonuniform outcome
between identical labels does not
count as a transition.

At a dip of signed winding m and
sign b at zero, an outward departure
gives (m,b). For |m|=1 an inward
one gives a constant. For |m|=2
[419](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes)
gives the following inward outcomes.

| Dip position | Inward outcome |
| --- | --- |
| 0 | (m/2,−b) |
| 8π | (m/2,b) |

Indeed the sign reverses at the dip,
and the signs at 0 and 8π agree in
winding two and differ in winding one.
A dip of odd order in the local
test gives one side of each type.
Even order gives identical departures
up to time shift by [414's unique
outgoing motion](../414-delays/PLAN.md#a-complete-outgoing-motion-on-each-side)
and therefore identical outcomes.
This holds also for two inward sides
at a one-turn dip since the limiting
constant attracts a whole neighborhood.

### Determine the signs at a standing wave

Use [414, Step 7](../414-delays/PLAN.md#step-7-can-a-standing-wave-border-two-surviving-turns).
Both sides have the same absolute
winding. Unless the final leading
variation there uses f_B, both
outcomes are constants. In the f_B
case the complete outgoing motions
are antiperiodic under translation
by 8π, with energy strictly below
the standing-wave energy E_Z at
every finite time.

In fact such an outgoing motion
**never has a zero**. To prove this,
use the positive real arch v of the
standing wave on an interval of
length 8π between zeros. For any
complex H¹ function h zero at both
ends of that interval,

    ∫ (|h′|²+(v²−1)|h|²) ≥ 0.

Indeed for smooth interior-supported
h the left side is ∫ v² |(h/v)′|²
by v″=(v²−1)v, then use density.
Equality holds for h=v by integration
by parts. The static energy of h
minus that of v equals half this
quadratic form plus ∫(|h|²−v²)²/4,
so is nonnegative. A zero in an
antiperiodic state gives two such
intervals covering the ring. Even
the static energy would be at least
E_Z, a contradiction.

Read the two signs early on each
outgoing motion. Write the stationary
wave V as either v real even or
iv imaginary odd, now using v for
the signed periodic profile. For
small ε>0 the field is

    v+i ε f + o(ε)      or      ε f+i v + o(ε),

respectively. Here f is the signed
leading multiple of f_B on that
side, using [414, (10)](../414-delays/PLAN.md#a-complete-outgoing-motion-on-each-side).
The error is uniform by H¹ embedding.
Since f_B²+v²=B>0, the leading
curve has minimum at least cε for
a fixed c>0. It retains its winding
and real sign at zero under the
error. The leading curve runs once
around an ellipse. On every quarter
of the ring v is strictly monotone
between zero and an extremum, and
f changes sign only at the extrema.
Thus if b is its real sign at zero
and c₁ its imaginary sign at 4π
the winding is b c₁. The nonzero
field keeps this label until
convergence. The outgoing motion
enters an open stable neighborhood
of its final profile, so the label
transfers to all sufficiently close
settings on that side as in 414.

| V | b | c₁ | Uniform outcome |
| --- | --- | --- | --- |
| Real even | sign v(0) | sign f(4π) | (b c₁,b) |
| Imaginary odd | sign f(0) | sign v(4π) | (b c₁,b) |

In particular **equal signed nonzero
winding forces the same sign at zero**
across a standing-wave change. The
leading f on the two sides differs
by (−1)^j where j is the final leading
order of [414, Step 4](../414-delays/PLAN.md#step-4-find-the-rate-per-power-of-the-adjustment).
This argument uses the exact symmetry
of each complete outgoing motion
proved there through the full expansion.
It needs no antiperiodicity of the
incoming family.

### Count only what the bracket forces

Under the strict endpoint tests,
the label begins at (+2,+) and
ends at (+1,+). Thus membership in
(+2,+) toggles an odd number of
times. Every toggle must be a
positive two-turn dip of positive
sign at zero, with odd order. This
locates at least one such dip setting
strictly inside the bracket.

The first transition must be a toggle.
If its dip is at 8π the next label
is (+1,+). If its dip is at zero
the next label is (+1,−). No single
transition goes from (+1,−) to (+1,+)
by the dip and standing-wave rules.
So in this second case there must
be at least two further transitions.
The count allows intervening changes
without any transition. It gives
no bound on the number of such
contacts or the number of zeros
in a single trajectory.

## Finite controls before scoring

Use standard Python, one CPU and
exact integers and rationals. No
pilots, moving cuts or adjustment
of the two settings. Tests on the
complete motions suffice by the
strict transfer above.

### Continue from 429

Both programs take [429's handoff.csv](../429-weights/handoff.csv)
unchanged, at that path or by the
same name locally. Require SHA-256

    c29054abc59fd1ba6ba707bf9d0a50c3f7adcb9c8ced7dab66b0ed5e8533c1c6

and the full 770-row format and
bounds in [429](../429-weights/PLAN.md#two-tables).
Use cases 0 and 1 for .45 and .55
respectively. Take S=5·2⁹⁶. The
columns field and step_velocity
give the field times S and the
physical velocity times S/8.
Use exactly that pair as the first
two rows of the proposed polynomial.

Use [395's steps](../395-oneleft/PLAN.md#each-step-is-a-polynomial)
with M=192, P=18 and the same S.
For each case use 192 steps of 1/8,
with the previous endpoint value
and derivative as the next start
as in (5) there. Require all the
coefficient bounds and the packing
checks of 395. Use [395's two residual
bounds and radius caps](../395-oneleft/PLAN.md#bound-the-residual-independently-of-the-proposal)
unchanged. In particular the bounds
include all spatial frequencies in
the cubic residual and all omitted
time terms.

One change in applying [395's error
estimate](../395-oneleft/PLAN.md#an-error-bound-for-any-proposed-motion)
is essential. Initial agreement is
only approximate. [429, (13)](../429-weights/PLAN.md#save-the-cut)
bounds the initial error Y in exactly
the required norm with mass 7/4.
Start **both** sequences at 2⁻⁴⁵,
or 2⁵¹ in units of 2⁻⁹⁶. The proof
of 395, (2) starts each step with a
bound y and requires only the strict
continuity test on that step. In
particular the first step accepts
this positive initial error.

In `steps.csv` give 384 rows in
case then n order, with columns

    case n b v e0 e1 e2 j cap coarse96 refined96

Use [395's conventions](../395-oneleft/PLAN.md#step-and-endpoint-records)
including rounding both errors up at
each step. Require the first passing
radius cap. Use cap zero and the
last growth factor for the refinement
if none passes. Keep each sequence
even after failure. A bound is valid
through a step if all its own radius
tests so far passed (cap 1 for coarse,
any positive cap for refined) and all
its stored errors so far were strictly
below 1/256.

At steps n=160 and n=192 take the
smaller valid bound y. If neither
is valid use the smaller recorded
one only for diagnostics and mark
this cut unresolved. Predict both
sequences valid through step 192
and y<.001 at each cut. A failure
at the second cut leaves the first
one available.

In `endpoint.csv` give 1,540 rows in
increasing case,n,k order, for the
two cuts of each motion. Use columns

    case n k field velocity

for k=−192,…,192. Use integers A_k
and U_k in the two value columns,
the endpoint field and **physical**
velocity times S. Multiply the step
derivative by eight here.

### Energy and two winding checks

Put Z=exp(iθ), θ=x/8. At each cut
the reference field and correlations
are

    W(Z)=Σ A_k Z^k / S,      C_l=Σ_k A_{k+l} A_k,

using zeros outside the stored range.
By orthogonality and 16π<352/7 use

    E_ref=(352/7) [Σ_k (64 U_k²+k² A_k²)/(128 S²)
                 + Σ_{l=−384}^{384} (S² 1_{l=0}−C_l)²/(4 S⁴)],
    E_up=(√E_ref+2y)².

Then E≤E_up by 395, (3), and
the pointwise field error is at
most y.

Use K=256 and take these 4K ordered
unit complex numbers, first in r,
then in j, including the wrap back
to the first,

    Z_{rj}=i^r (K²−j²+2iKj)/(K²+j²),    r=0,…,3,   j=0,…,K−1.

The angle increases as 2 atan(j/K)
within a quadrant. Adjacent angles
differ by at most 2/K including at
the join, since j=K would give the
next start. Use the derivative bounds

    D_l=Σ |k−l| |A_k|/S,         l=0,m,

for Z^(−l) W in θ.

1. Compute P, the least real part
   of Z^(−m) W over the samples.
   Then p=P−D_m/K−y bounds the
   real part of the demodulated
   true field from below everywhere
   by taking a nearest sample.
2. Independently take R, the least
   sample modulus of W, and use
   h=R−2D₀/K−y. This bounds the
   minimum true modulus from below.
   For h>0 also compute winding
   directly by the polygon joining
   the samples of W. On each arc the
   polygon segment and the true field
   both stay within 2D₀/K+y of the
   first sample. Hence their linear
   interpolation avoids zero and
   they have the same winding.
   Require W(1)>y as a separate
   check of the sign at zero.

Count polygon crossings of the positive
real ray using successive complex
vertices A,B and d=det(A,B), taking
real and imaginary parts as coordinates.

* Add one for Im A≤0<Im B and d>0.
* Subtract one for Im B≤0<Im A and d<0.

Indeed the real intercept is d divided
by the imaginary increase. The half-open
rule agrees with raising the horizontal
ray by a sufficiently small positive
amount. This avoids horizontal edges
at height zero and leaves winding
unchanged for a polygon avoiding zero.
If h≤0 use winding 99 as a flag for
an unresolved polygon test.

In `margins.csv` save four rows in
case then cut order with columns

    case n m y96 d0 dm proj length p h start ref upper winding

Here m is the target 2 or 1 and
y96 is y in units of 2⁻⁹⁶. From d0
through upper use units of 10⁻¹⁸,
rounding once per column on the
exact expression. Round D₀,D_m up,
P,R,p,h and W(1)−y down in the next
five columns, and E_ref,E_up up.
Use the signed winding or flag
above. Predict in each of the four
rows after outward rounding

* p and h both strictly above .29
  at .45 or .10 at .55,
* start positive, winding m,
* upper strictly below 1.85 at .45
  or 1.04 at .55.

Both winding checks are forecasts.
Either the p test alone, or the
h, start and winding tests together,
suffices along with the energy and
a valid error bound to infer the
permanent outcome at that setting.
A failed projection test cannot
certify the stated projection even
when the polygon passes. Use the
first common verified cut for the
bracket, keeping time 20 as the
strict forecast. Retain all misses,
including equality on strict tests.
Leave any conclusion depending on
a failed hypothesis or disagreement
unresolved.

### Independent controls

Use these unchanged modules from
[395](../395-oneleft/) at the sibling
paths or locally with the indicated
names. The driver uses `series.py`
and `oneleft.py`. The checker uses
395's `check.py` (local name
`check395.py`) and, in detailed
mode, `series.py`. No other modules
or data from 395 are needed. The
only input table is 429's handoff
above, in addition to this study's
tables when checking.

* Use `series.propose` per step as
  a witness, calling `oneleft.ledger`
  in the driver. Use its constant
  checks and the energy returned
  by `oneleft.terminal`. Ignore
  its old margin for a different
  target. For each sample use
  exact powers of the Gaussian
  integer numerator of Z and its
  conjugate for opposite exponents,
  with a common denominator.
  Count crossings as above.
* In the checker validate all
  headers, rows, order, caps, error
  recurrences and cut arithmetic
  by default. Use 395's checker
  constants and test the caps and
  adjacent error integers by exact
  inequalities from the stored
  residual bounds. Compute E_ref
  independently by direct correlation
  sums. Use Horner's rule to evaluate
  Z^192 W, rotating back by powers
  of the conjugate. Count crossings
  after rotating all vertices by
  −i, thus using the positive
  imaginary ray.
* For roots in R,h and E_up use
  exact integer square roots or
  rational bisection on the stored
  grid to obtain the rounded integers
  in the driver. Test both adjacent
  inequalities in the checker by
  squaring with sign checks. In
  particular use E_up=E_ref+4y²
  +4y√E_ref.
* The default check takes the step
  residual entries and cut values
  as supplied. For the **full**
  check use `--details`. Replay all
  384 witness polynomials from
  `series.propose`, independently
  checking the launch, exact joins
  and saved endpoints including
  velocity by Horner evaluation at
  one. Use 395's `check_short` and
  `check_series` to verify packing,
  every recurrence and residual
  entry including full cubic support,
  with 395's independent product
  and sum order. The proposal is
  the only shared polynomial source.
  Require this replay for the result.

Aim for minutes per full calculation
on one CPU.
