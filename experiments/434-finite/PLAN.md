# 434 · How far back must we start?

Can the [bracket in 430](../430-bracket/)
work for a **specified finite start**?
How much uncertainty can the preparation
tolerate when the two growing rates
are so close?

We predict it works for every real
T≥96 in the clock below. The proposed
error radius is small, but it has the
right dependence on T. A larger
constant times that same radius can
erase the entire transition.

## Launch and claims

Use the complex wave of [410](../410-boundaries/PLAN.md#choose-comparable-motions)
on the 16π ring,

    u_tt+u_t/2=u_xx+(1−|u|²)u.

Use the same double dip Q, states
G_C,G_B and growth rates λ,Λ as in
[429](../429-weights/PLAN.md#fix-the-settings-and-the-clock).
Take both signs positive. Write
X=(u−Q,u_t) and set

    t₀=−T+log(16)/λ,      T≥96,
    X(t₀)=(1−a) exp(−λT) G_C + a exp(−ΛT) G_B + D.           (1)

Our time zero is the handoff in 429.
Use the norm for a field and velocity

    Y_μ(f,g)²=∫ [|g+f/4|²+|f_x|²+μ²|f|²] dx,     Y=Y_{9/8}.

The integral is over the whole ring,
without dividing by length. Require
only a launch error D, with

    Y(D)≤2⁻⁵⁰ exp(−ΛT).                                       (2)

There is no later forcing or error in
the equation. These are bounds relative
to the **exact** dip and growing fields.
Any error making those inputs must also
fit in (2).

### Two kinds of error

Predict the following quantitative
statement at each a_* in {.45,.55}.
Allow a setting adjustment

    |a−a_*| ≤ r=2⁻⁵⁷,                                       (3)

**and** the independent error (2).
The adjustment changes both mode
weights in (1). The error D can
instead change any part of the field
or velocity. It need not be smooth
beyond H¹×L², symmetric, or aligned
with either growing mode.

At time zero predict the distance
to the corresponding [429 handoff](../429-weights/handoff.csv),
in Y_{7/4}, is below 2⁻⁴⁵. Thus use
[430's two polynomial continuations](../430-bracket/PLAN.md#continue-from-429)
as reference curves with the same
error bounds from there to times
20 and 24. Starting at t₀ predict

* Winding +2 and positive minimum
  length through time zero.
* At t≥20 permanent winding +2
  near .45 and +1 near .55.
* Near .55 at least one zero during
  0<t<20. With reflection there
  is such a zero at 8π.

For the claims from time zero onward
use the strict certified tests of
430 at time 20 as a hypothesis.
The reference computations describe
the **same initial error ball**
for an entire set of waves. An
exact start at the polynomial in
the handoff is unnecessary.

### A bracket for each fixed preparation

For a claim across settings use one
fixed T≥96 and take D=D(a) satisfying
(2) for the whole closed interval
[.45,.55]. Require both components
of D reflected with conjugation and
the curve real analytic in the state
norm on an open interval containing
[.45,.55]. This includes D=0.

Predict the [switch conclusions of 430](../430-bracket/PLAN.md#count-only-what-the-bracket-forces)
on this interval. There are finitely
many changes of final profile.
Transitions involving the uniform
winding +2 profile with positive sign
at zero occur an odd number of times.
All are inside

    (.45+r,.55−r).

Each is a positive two-turn dip of
odd order with positive sign at zero.
Either the first transition has its
dip at 8π or at least three transitions
occur between distinct uniform profiles.
At each fixed time t≥20 an odd
number of settings give sign-changing
zeros at 8π as a varies.

We claim no bound on how late the
individual long waits of [414](../414-delays/)
may be. In particular T is a bound
on the preparation required here.
It does not give a time at which
every setting has reached its final
shape. There is no transfer here of
smooth zero counts near a dip for
general rough data.

We also predict that allowing radius
13 exp(−ΛT) in (2) can erase every
transition in [.45,.55], even for
reflected analytic launch curves.
Thus the dependence on T in (2)
is sharp up to constant factors.
The constants are far apart. Even
at T=96 our guaranteed norm error
is below 4·10⁻³⁵ against a dip of
order one. This is a mathematical
tolerance well beyond the accuracy
of ordinary double precision.

## A norm with the exact linear growth rate

Let M be the real symmetric linearized
spatial operator at Q and N the
nonlinear remainder,

    M f=−f_xx+(|Q|²−1) f+2(Q·f)Q,
    N(f)=−2(Q·f)f−|f|²Q−|f|²f.

By [392's full spectral count](../392-crossover/PLAN.md#two-growing-terms-in-the-nonlinear-estimate)
the least eigenvalue on the full
ring is −Λ(Λ+1/2), including variations
without reflection. Use

    b=Λ+1/4,       β=2b²−1/16,        v=g+f/4,
    H(f,g)²=‖v‖₂²+⟨(M+β)f,f⟩.                                (4)

The second term is the quadratic
form evaluated on H¹. Then M+β≥b².
We have

    Y≤2H,        H≤2Y,         ‖f‖∞≤Y.

Indeed M differs from −∂xx by a
matrix with eigenvalues in [−1,2]
since |Q|≤1. With μ=9/8 this gives

    Y² ≤ [1+(1+μ²−β)/b²] H²,
    H² ≤ max(1,(2+β)/μ²) Y².

Use .46645<λ<Λ<.46646, and for
the last norm comparison use the
pointwise estimate in [429](../429-weights/PLAN.md#a-uniform-derivative-estimate).

For f_tt+f_t/2+M f=F take g=f_t.
Then f_t=v−f/4 and

    v_t=−v/4−M f+f/16+F,
    (H²/2)′=−H²/4+2b²⟨v,f⟩+⟨v,F⟩
            ≤Λ H²+⟨v,F⟩.

Use 2b‖v‖₂‖f‖₂≤H². These estimates
extend to energy solutions by smooth
approximation, with the inequalities
integrated in time.

## Compare directly with the complete motion

Write X_* for the true state of 429
at a_* relative to Q. On t≤0 let
z=exp(λt), w=exp((Λ−λ)t)−1 and
χ=exp(−(Λ−λ)log(16)/λ). Write

    L(t,a)=z[(1−a) G_C+aχ(1+w) G_B]/16,
    Δ=L(t,a)−L(t,a_*).

Thus L(t₀,a) gives the pure part of
(1). We have Y(Δ)≤9rz by (3) and
Y(G_C),Y(G_B)<70 from 429. This
term follows the exact linearized
motion. Keep it separate, since a
bound growing as exp(Λ(t−t₀)) on
the entire adjustment would charge
the slower mode at the faster rate
over arbitrarily long preparations.

### The cost of omitting the early nonlinear part

Write d=10⁻¹⁶, κ=2λ−.08. For **all**
t≤0 we have

    Y(X_*−L(t,a_*)) ≤ 42z²+128d exp(κt),
    ‖(X_*)_field‖∞ ≤ .171z.                                  (5)

Indeed in [429's comparison field W](../429-weights/PLAN.md#the-proposed-field)
the constant and linear terms are
exact. The remaining terms of degrees
j≥2 have summed coefficient norm
below .17, spatial frequencies at
most 224/8=28 and time factors z^j w^k
with j≤20, k≤2. Since |w|≤1, these
terms cost at most .17z² in field,
28 times this in slope, and 10 times
this in velocity by the product rule.
Hence their Y is bounded by

    8·.17 √[(10+1/4)²+28²+(9/8)²] z² <42 z².

Add [429, (9)](../429-weights/PLAN.md#transfer-to-the-true-wave)
for the first bound. For the second
use |W−Q|≤(.17+10⁻¹⁸)z there
and κ>λ.

### Growth through time zero

For t₀≤t≤0 put (f,g)=X−X_*−Δ.
Write H(t)=H(f,g). At launch (2)
and (5) give

    H(t₀)≤2[42 exp(2λt₀)+128d exp(κt₀)+2⁻⁵⁰ exp(−ΛT)].

Suppose Y(X−X_*)≤.001z up to the
current time. The field components
of both states then have sup norm
at most .172z. The force F in (4)
is the difference of their nonlinear
remainders N. The pointwise derivative
norm on the connecting segment is
at most

    (6·.172+3·.172²)z < 1.13z.

Thus the force costs 1.13z‖f‖₂
plus 1.13z·9rz in L². Apply (4)
and divide by H, with regularization
at zero, to get

    H′ ≤ (Λ+.8z) H+11r z².

Here 1.13/(2b)<.8. Since exp(.8/λ)<6
and 11/(2λ−Λ)<24, integration gives

    H(t)≤6[exp(Λ(t−t₀))H(t₀)+24r z²].

After division by z both right-hand
terms reach their largest value at
t=0. Therefore

    Y(X−X_*)/z ≤ 297r+24(A+B+C),                             (6)
    A=42 exp((2λ−Λ)t₀),
    B=128d exp((κ−Λ)t₀),
    C=2⁻⁵⁰ exp(−Λ(T+t₀)).

In particular C≤2⁻⁵⁰/16 by Λ>λ.
For T≥96 use t₀<6−T,
2λ−Λ>.46644 and κ−Λ>.38644.
The bound at t₀ already implies the
initial strict comparison, since (6)
there needs only Y(Δ) and H(t₀).

More explicitly let

    B₀(T)=297·2⁻⁵⁷+24[42 exp(−.46644(T−6))
                  +128d exp(−.38644(T−6))+2⁻⁵⁰/16].

The right side of (6) is bounded by
B₀(T)≤B₀(96)<4.1·10⁻¹⁵. This strict
improvement closes the assumption by
continuity and proves (6) throughout.

### What transfers

By (5) and (6), the field stays
within .172 of Q from launch through
time zero. Since min |Q|>.19, the
straight line to Q avoids zero.
The field keeps winding +2 and has
positive real part at 0 and 8π.

By [429, (13)](../429-weights/PLAN.md#save-the-cut)
and Y_{7/4}≤(14/9)Y the error from
the stored handoff at time zero is
at most

    (14/9)[128d+B₀(96)]+32·10⁻¹⁷ <2⁻⁴⁵.                    (7)

Thus both [430 step estimates](../430-bracket/PLAN.md#continue-from-429)
apply at the respective setting.
They require only this initial error
bound and use no symmetry in the
error equation. Each valid sequence
transfers through its verified cuts.
In particular, under the stated
time-20 tests, winding and minimum
length pass at time 20 with energy
strictly below the corresponding
dip energy.

The [neck inequality of 410](../410-boundaries/PLAN.md#the-neck-inequality-on-the-longer-ring)
uses only radius and winding on the
whole ring. Even without reflection
one can use the open set with prescribed
winding and minimum above the neck,
omitting the sign at zero. The same
boundary energy argument therefore
gives permanent winding from time 20.
Near .55 winding had to change after
time zero, requiring a zero. Under
reflection the real sign at 8π changes
from plus to minus by [430](../430-bracket/PLAN.md#a-late-zero-at-a-specified-site).

## Why the bracket holds on each perturbed curve

Now impose the reflection and
analyticity hypotheses following
(3) and fix T. We check the transfer
without using any unspecified
lower bound on T from the previous
large-preparation arguments.

### Energy on the whole interval

Put α=exp(−λT). Write (f,g) for
the pure part of (1) at any
a∈[.45,.55] and (p,q)=D for the
added error. We have

    Y(f,g)≤70α,       Y(p,q)≤2⁻⁵⁰α,
    ‖f‖₂≥.09α.

The first two bounds use 429 and
(2). For the third, P_C(0)=1 and
‖(P_C)_x‖∞≤5 give ‖P_C‖₂≥.2
using [−.1,.1]. Its orthogonality
to P_B and 1−a≥.45 give the result.

Expand the energy at (Q,0). The
linear term vanishes. The quadratic
form for the change is half

    B((f,g),(f,g))=‖g‖₂²+⟨M f,f⟩.

The two eigenvalues −λ(λ+1/2) and
−Λ(Λ+1/2) and the same orthogonality
give B((f,g),(f,g))/2≤−λ‖f‖₂²/4.
For arbitrary arguments the absolute
bilinear form is at most five times
the product of their Y norms. Use
‖g‖₂≤(11/9)Y, ‖f_x‖₂≤Y, ‖f‖₂≤Y
and potential norm at most two.
Introducing D therefore increases
the quadratic contribution by at most

    5(70·2⁻⁵⁰+2⁻¹⁰¹)α² < .001 ‖f‖₂².

For the higher terms use the total
field change h=f+p, with
‖h‖∞≤71α<.01 and ‖h‖₂≤1.01‖f‖₂.
Their absolute value is at most

    (‖h‖∞+‖h‖∞²/4)‖h‖₂² < .011 ‖f‖₂².

Thus even at launch the energy is
strictly below that of Q throughout
the bracket. In particular every
motion here starts with winding +2.

### The hypotheses behind the switch count

1. By reflection and the energy
   bound, [410's stationary list and
   convergence](../410-boundaries/PLAN.md#what-happens-at-long-times)
   hold on the whole interval. The
   uniform twist reached near either
   endpoint has the sign specified
   in 430, since the strict time-20
   projection and energy tests apply.
   Thus each of the endpoint intervals
   of width r has its claimed uniform
   outcome.
2. The state depends analytically on
   a at each fixed finite time by
   the analytic data in (1) and [410's
   fixed-time evolution](../410-boundaries/PLAN.md#analyticity-in-the-setting).
   The two real traces have the same
   parity conclusions as in [430](../430-bracket/PLAN.md#a-late-zero-at-a-specified-site)
   for t≥20, from the respective
   endpoint signs. In particular the
   trace at 8π has an odd number of
   sign-changing zeros in a.
3. The [late local test of 410](../410-boundaries/PLAN.md#one-local-decision-about-convergence)
   now applies at each setting. It
   uses convergence, precompactness
   under the common energy bound,
   the reflected spectral splitting
   and analyticity on a neighborhood.
   Its unstable defect cannot vanish
   identically near a change, since
   that would give constant outcome.
   Hence it has some finite first
   nonzero order there. The change set
   is closed, and its endpoints in
   the bracket stay away from .45 and
   .55 by the uniform outcomes.

4. [414, Steps 3–5](../414-delays/PLAN.md#step-3-read-the-first-failure-of-the-local-test)
   need just this local analytic
   curve at a fixed late checkpoint,
   the stable graph and nonzero
   order, and the growing spectra
   there. The [dip and standing-wave
   modes](../414-delays/PLAN.md#step-1-count-the-possible-growing-directions)
   and [standing-wave nonresonance](../414-delays/PLAN.md#step-2-no-exact-tie-between-standing-wave-rates)
   concern the limiting profiles and
   the fixed equation alone. Thus the
   complete outgoing motions and
   convergence to them on fixed shifted
   intervals are available on both
   punctured sides. Energy regularity
   is enough. The required expansions
   are in the setting coordinate.
5. At a standing wave [414, Step 7](../414-delays/PLAN.md#step-7-can-a-standing-wave-border-two-surviving-turns)
   and [430's sign determination](../430-bracket/PLAN.md#determine-the-signs-at-a-standing-wave)
   use the symmetry of those complete
   departures, including the antiperiod
   for a one-turn exit. The actual
   data are required only to have
   the original reflection. At a
   dip [414, Step 8](../414-delays/PLAN.md#step-8-two-sides-of-a-dip)
   and [419](../419-oneturn/PLAN.md#consequences-for-the-number-of-changes)
   determine the two exits, using
   the same unique inward two-turn
   departure whenever needed. Each
   departure enters an open stable
   neighborhood of its final uniform
   profile at a fixed finite shifted
   time. By convergence at this time
   its whole sufficiently near side
   enters too. No further late wait
   can change that outcome.

Thus each change is isolated and
compactness gives finiteness. Since
the list of profiles is finite, the
outcome is locally constant off the
change set. Each connected interval
left after removing the changes has
one fixed outcome. It meets an
endpoint of the bracket or runs up
to a change. In the first case the
endpoint outcome is uniform. In
the second, step 5 gives a uniform
outcome on the adjacent punctured
side. Thus there can be no interval
settling to one nonuniform profile.
The [transition
count in 430](../430-bracket/PLAN.md#count-only-what-the-bracket-forces)
applies directly. It does not require
convergence of an entire family of
perturbations as T varies.

## Why the faster rate is unavoidable for field errors

For a counterexample keep .45≤a≤.55
and T fixed. Replace just the second
coefficient in (1). Use

    T′=T+log(.55/(1−a))/λ,
    D(a)=[.45 exp(−ΛT′)−a exp(−ΛT)] G_B.

Then T′≥T and .55 exp(−λT′)
equals the original first coefficient.
Thus each resulting launch is exactly
the pure .45 launch with preparation
T′. Use the conclusion already proved
at that endpoint with zero launch
error for T′, shifting its clock to
start at the given launch time.
Every setting now leads to the same
uniform +2 outcome.

The perturbation is real analytic
on a neighborhood of the bracket
and preserves reflection. With
ρ=Λ/λ<1.001,

    Y(D(a)) ≤ 70 exp(−ΛT) [.55−.45(9/11)^ρ]
            < 13 exp(−ΛT).                                    (8)

Indeed after removing exp(−ΛT)
the magnitude of the coefficient
increases from zero to the displayed
bracket. Use log(11/9)<1 and
exp(−.001)≥.999.

Consequently no positive constant
times exp(−λT) can be a uniform
sufficient radius for arbitrary launch
errors on this curve for all large T.
The ratio of (8) to that scale tends
to zero, however slowly, since Λ>λ.
A change of setting follows its own
two prescribed coefficients. The
comparison after (5) used this
structure to allow a fixed setting
tolerance for every T≥96.

## Finite controls before scoring

Use two standalone standard Python
calculations, one CPU, integer and
rational bounds, no input tables,
pilots or random choices. Use the
[verified rate inequalities](../429-weights/PLAN.md#fix-the-settings-and-the-clock)
as given. Rely on [429](../429-weights/PLAN.md)
and [430](../430-bracket/PLAN.md) for
their certified handoffs, residual
checks and endpoint tests. Do not
simulate new motions here.

### Check the costs separately

Verify the rational inequalities
used in (4)–(8), including both norm
factors, the time and spatial derivative
allowances in (5), the growth and
forcing constants, the three initial
terms with their separate exponential
rates, the energy margin over the
whole bracket and both steps of
(8). Check Y(G_j)<70 from the field
and slope bounds of five, log(16)/λ<6,
exp(.8/λ)<6, and 71 exp(−λT)<.01.
Check the claimed absolute scale in
(2) at T=96. Use the one-sided rates
for each bound. Verify the analytic
transfer by proof review.

For a setting radius R and field
coefficient F in place of 2⁻⁵⁷
and 2⁻⁵⁰ respectively, define

    U(T)=1008 exp(−.46644(T−6)),
    V(T)=3072d exp(−.38644(T−6)),
    B(T,R,F)=297R+1.5 F+U(T)+V(T),
    Z(T,R,F)=(14/9)[128d+B(T,R,F)]+32·10⁻¹⁷.                  (9)

Here the field error allowed at launch
in Y is F exp(−ΛT), and the setting
changes both weights in (1). For T≥90,
R≤2⁻⁵⁵ and F≤2⁻⁴⁸, use B in place
of the 4.1·10⁻¹⁵ bound above. The
conclusions about outcomes still
hold whenever Z<2⁻⁴⁵.
Indeed this implies B<.001, closing
the same continuity argument, and
(7) uses Z directly.

Check 71 exp(−.46645·90)<.01 again
and use F≤2⁻⁴⁸ in both launch energy
error bounds for these extensions.

In `budgets.csv` give 936 rows in
increasing T, i, j order for

* T=90,…,108 and 112,128,160,192,
  256,320,512,
* i=0,55,56,57,58,59,
* j=0,48,49,50,51,52.

Let R=2^(−i) and F=2^(−j) with
index zero setting that term to
**zero**. Use integer columns

    T i j u30 v30 b30 z30 pass

for U,V,B,Z rounded separately **up**
in units of 10⁻³⁰, and pass equal to
one if the saved value of Z is
strictly below 2⁻⁴⁵ in original
units, zero otherwise. Certify
strictly which side of the threshold
the exact Z occupies and require
agreement. A pass persists at every
larger real T by monotonicity.
Failure of this sufficient inequality
alone says nothing about the actual
outcome.

Predict the following from these
tests.

* At i=57,j=50 the first pass in
  the table occurs at T=94, and
  the estimate on B₀(96) in (6)
  passes with the unrounded strict
  margin also certified by b30.
* At i=57,j=49 the first pass is
  at T=97. At T=96, i=56,j=51
  fails but i=56,j=52 passes.
* No row with i=55 or j=48 passes,
  even when the other radius is zero.
  Check this also at the limit of
  (9) with U=V=0 by exact comparison.

### How small is the required error?

For a radius h>0 give −log₂ h, so
a difference of one means a factor
two in allowed error. For (2), (8)
and the ratio of the faster to the
slower exponential these numbers are

    P=50+ΛT/log 2,         Q₁=ΛT/log 2−log 13/log 2,
    G=(Λ−λ)T/log 2.                                          (10)

Use the same simple rate intervals
as in the proof. For P and Q₁
substitute .46645 and .46646 for Λ.
For G use 1.72·10⁻⁷ and 1.73·10⁻⁷
for its rate difference. Thus even
for long preparations the G column
does not use subtraction of two
loose bounds on the growth rates.

In `radii.csv` give 28 rows for
T=94,96,97,1200000 and T=2^k for
k=7,…,30, in increasing T order.
Use integer columns

    T plo phi qlo qhi glo ghi

for the six endpoints, rounding
each lower down and upper up in
units of 10⁻⁹.

Predict from the stored bounds

* 114<P<115 at T=96.
* G<.30 through T=1200000. The
  first table entry with G>1 is
  at T=2²². The last has G>260.

These numbers describe scales in
the full state norm. They are not
a sufficient bit budget for a
specific numerical implementation.

### Independent arithmetic

Use exact fractions or outward
enclosures, retaining at least 512
fractional bits for any rounded
working values. Round tables only
once on each final expression.

* For exp(−x), 0≤x≤256, let the
  driver bound exp(x/2048) by
  Taylor through degree 100 and
  twice the next term for the
  upper correction. Later ratios
  are below 1/2. Square eleven
  times and take reciprocals.
  In the checker bound exp(−x/4096)
  directly by alternating sums
  through degrees 101 and 100,
  then square twelve times.
  Positive exponential comparisons
  can use reciprocals too.
* For logarithms use the first
  128 terms of 2 atanh z for
  log((1+z)/(1−z)). Bound the
  remainder in absolute value by
  2|z|²⁵⁷/[257(1−z²)]. Use log 2
  directly and log 13=3 log 2
  +log(13/8) in the driver. In the
  checker use log 2=log(3/2)+log(4/3)
  and log 13=4 log 2−log(16/13).
* Let the driver use (9) and (10).
  In the checker form the costs in
  (6) before collecting the R terms,
  test the scaled remaining room
  in (7), and compare the saved
  logarithm bounds after multiplying
  back by log 2. Verify each adjacent
  tick and each pass condition.

Check all headers, entries, order,
row counts, analytic constants and
forecasts by default. Use extra
reporting on `--details` in the checker.
Retain all misses, including equality
on strict predictions. Leave any
conclusion depending on unresolved
rounding, failed checks or disagreement
open. Aim for seconds per calculation.
