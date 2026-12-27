# 588 · Two arrivals and one hidden angle

**Every time derivative of every
intensity can agree, yet a continuously
coupled receiver can tell the states
apart later.** This is an exact example
in the classical field equations.
The history becomes useful only when
two previously separate influences
reach the same place.

We can also describe exactly which
preparations remain interchangeable
forever for a specified class of
observers. With the pulse shapes and
positions fixed here, their observable
identity is one number, the cosine
of the angle between two initial
velocities. The full state still
contains a choice of orientation.

One [prediction](PLAN.md) needed a
correction. On a ring the pulses can
meet from the other side first. We
kept all the planned midpoint tests.

## What the observer can do

Write a complex value as a real plane
vector. Use the ring of length 96,
position s and time t. Keep the
[575 coupling](../575-enclosure/)
on from the start. A real receiver C
starts at 1 with zero velocity. The
complex carrier v starts at zero.
Write I=|v|². The equations are

    C_tt − C_ss = (1−C²−2I) C,
    v_tt − v_ss = (1−2C²−16I) v.

The real receiver stays real. The
[existence and energy argument](../569-certificate/README.md#the-continuous-model)
applies to this launch. We use the
one-dimensional wave integral below.
In particular a point only depends
on its past cone. This also follows
by iterating that integral in the cone
over short intervals where the locally
Lipschitz forces give contractions.
For background see the [wave equation
notes on domains of dependence](https://gravity.univie.ac.at/fileadmin/user_upload/i_gravity_physics/material/teaching/WS_2012/Wave_eqn_notes.pdf#page=3).

For the equivalence claim allow
observers with fixed initial data
independent of the unknown directions.
They can read I and their own fields.
They can change the real scalar
coefficient multiplying v through
couplings that use v only via I.
Include the displayed experiment.
Require unique evolution. For a claim
about arrival times use local wave
equations of speed at most one with
local forces, as displayed.

Any constant real orthogonal map O
on v takes solutions to solutions
with exactly the same I and observer
fields. This covers rotations and
reflections, including complex
conjugation. Even feedback based
solely on these records makes the
same choices in both trials.

Reading the signed charge or the
complex field directly is a different
instrument. For instance reflection
reverses signed charge in general.
One could add a known complex reference
wave to the carrier's velocity at launch.
The squared length then contains a
dot product with the reference. This
breaks the symmetry by supplying an
oriented input on the carrier channel.
An independent receiver coupled only
to I has no such action.

## A family of preparations

Take two unit vectors a,b in the
plane and choose

    v_t(s,0) = a f(−s−d) + b f(s−d),
    c = a·b,    d ∈ {1,3,7,15,31}.

Use f(r)=χ(r) F″(r) with F zero
for r≤0. On r>0 take one of

    F(r) = r⁴ 2^(−1/r)                      flat
    F(r) = r^(p+2)/((p+1)(p+2))            power

with p=2,4,8,16,32. Fix a smooth
cutoff χ between zero and one,
identically one through 1/8,
positive for r<1/4 and zero from 1/4.
For instance use

    χ(r) = b₀(1/4−r)/(b₀(1/4−r)+b₀(r−1/8)),
    b₀(z) = exp(−1/z) for z>0, zero otherwise.

Then 0≤f≤1. In the flat case F″ is
2^(−1/r) times 12r²+6r log(2)+log²(2).
Only r≤1/4 matters for f.

The velocity supports are disjoint.
Every launch at fixed f,d has carrier
energy ∫f², momentum zero and charge
zero. The initial interaction energy
vanishes. Total energy and momentum
stay equal between trials. Individual
energies can change during coupling.

If two preparations have the same c
there is a single O taking their ordered
vector pairs into one another. Rotate
the first vector into place, then
reflect about it if required. This
works also for parallel vectors. Below
we show that **every different c**
can be distinguished by C alone.

### When does the record first change?

Up to the first meeting, each backward
cone contains nonzero data from at most
one lobe. An orthogonal map specific
to that cone suffices to match its
initial data. This gives identical I
and identical receiver fields, even
with backreaction. At the meeting time
itself use continuity.

At the midpoint s=0 these statements
hold through t=d. For all sites at
once they hold through

    min(d, 48−d−1/4).

The second term is half the gap around
the other side of the ring. At d=31
the all-sites delay is **16.75**, while
the central delay is still 31. To see
that the shorter delay is sharp at
the antipode, apply the proof below
there with d replaced by 16.75 and
the front profile by f(1/4−r) on
0≤r≤1/4. It too is bounded between
zero and one and positive for small
positive r. Its integral supplies L
in that version of the proof.

For the flat profile the data are
smooth and the solution remains smooth
on finite intervals by differentiating
the semilinear equation and applying
energy estimates successively. Equality
through the meeting time therefore
implies equality of **all** time
derivatives there. The power launches
have only finite regularity. We reserve
the all-derivatives claim for the
smooth launch.

## Quantitative proof after the meeting

Observe at s=0, t=d+δ where

    0<δ≤1/(64(d+1)).

Use null coordinates u=t−d−s and
w=t−d+s on the past cone. Both
coordinates are at most δ there.
Put L(r)=∫₀ʳ f(z) dz/2 for r>0 and
zero otherwise. Write J(δ)=∫₀^δ L.
At this midpoint L(δ)=F′(δ)/2 and
J(δ)=F(δ)/2. For two choices with
Δc=c₁−c₂>0 we prove

    1.7 Δc L(δ)² ≤ I₁−I₂ ≤ 2.3 Δc L(δ)²,
    1.2 Δc J(δ)² ≤ C₂²−C₁² ≤ 3.2 Δc J(δ)².

These are bounds on continuous fields.
The [arithmetic check](check.py)
checks the constants. The argument
for the inequalities follows here.

### Bounds on a single solution

The Duhamel operator D integrates
a source over a backward cone with
weight ds dt/2, or du dw/4. In this
cone the initial-velocity contribution
is a A+b B. Extend L by zero to
nonpositive arguments. By the endpoints
of the interval on the initial line,

    A = L(u)−L(u−2t),   B = L(w)−L(w−2t).

In particular 0≤A≤L(u) and 0≤B≤L(w).
Both upper bounds are attained throughout
the overlap u,w≥0, since u−2t=−2d−w
and w−2t=−2d−u. With g=1−2C²−16I,
write

    v = a Y + b Z,
    Y = A + D(gY),   Z = B + D(gZ).

Define the scalar solutions with g
from the full solution. This works
also when a,b are collinear. Uniqueness
gives the stated decomposition.

Outside the strips u≥0 or w≥0 the
fields are vacuum. At each past time
each strip within the cone has width
at most δ. Thus D on sources there
has supremum norm at most δ(d+δ),
which we bound loosely by 1/32.
Assume |v|≤1/8, |C−1|≤1/8 up to
first exit. Then |g|<2 and the receiver
source has absolute value below one.
Since L(u)+L(w)≤δ≤1/64, the integrals
give |v|≤δ+2/(8·32)<1/8 and
|C−1|≤1/32. This closes the assumptions.

At any point, L(u) is an upper bound
on the initial Y contribution throughout
its past cone, by monotonicity. Hence
the supremum of |Y| there is at most
L(u)/(1−2/32). Substituting back at
a point of the overlap gives

    (14/15)L(u) ≤ Y ≤ (16/15)L(u).

The same bounds hold for Z with w.

### Comparing the two solutions

Up to either incoming front the two
solutions have the same C, I and g.
The auxiliary Y and Z therefore agree
across the trials there as well. At a
point with u,w≥0 we need only integrate
differences on the rectangle from
(0,0) to (u,w). Its D weight μ=uw/4
is at most 1/(4·64²). Write M and N
for the suprema on this rectangle of
|I₁−I₂| and |C₁−C₂|.

The receiver force has slopes bounded
by 4 in C and 2·9/8 in I. Consequently

    N ≤ μ(4N + (9/4)M) ≤ 4μM

where the last inequality follows by
solving the first. Thus |g₁−g₂|≤17M.
The supremum H of |Y₁−Y₂| satisfies

    H ≤ μ(2H + 17M·(16/15)L(u)),
    H ≤ 20μM L(u).

Use the same argument for Z. Compare
the two intensities by first changing
c at fixed Y₂,Z₂ and then changing
the scalar amplitudes. The latter
change is bounded throughout the
rectangle by

    2·(16/15)·20 μ M (L(u)+L(w))² ≤ μM.

The former change is 2Δc Y₂ Z₂.
Taking suprema gives
M≤2(16/15)² Δc L(u)L(w)/(1−μ)
which is below 3Δc L(u)L(w) when
both fronts are present. At the
point itself this proves

    1.7 Δc L(u)L(w) ≤ I₁−I₂ ≤ 2.3 Δc L(u)L(w).

Indeed the two bounding coefficients
are 2(14/15)²−3μ and 2(16/15)²+3μ.
For the receiver, subtract the first
force from the second. Its intensity
term is 2C₁(I₁−I₂). The remaining
term has magnitude at most 4N and
hence at most 48μ Δc L(u)L(w).
The total lies between 2.9 and 5.3
times Δc L(u)L(w). Apply this pointwise
estimate throughout the overlap.
At the midpoint its D integral lies
between 2.9/4 and 5.3/4 times Δc J².
Multiplying by C₁+C₂ proves the
receiver intensity bounds.

This is one evolution for each input.
The receiver participates throughout.
No intermediate measurement, switch
or reset appears in the proof.

## What precision does this take?

Allow an absolute error of 2⁻ᴮ in
each reading. Two possible true
values can be confused when their
gap is at most twice this error.
The [table](tests.csv) uses k with
δ=2⁻ᵏ and dc=5Δc. For each measurement
it records the largest B at which
the upper bound still permits the
same noisy report from both inputs,
and the first B at which the lower
bound ensures disjoint reports.
Intermediate B can be unresolved.
For F′ in the flat case use
2/3≤log(2)≤7/10.

Here are examples for Δc=2.

| d | δ | Front | B sufficient for I | B sufficient for C² |
| ---: | ---: | --- | ---: | ---: |
| 1 | 1/128 | p=2 | 47 | 65 |
| 1 | 1/128 | p=32 | 474 | 499 |
| 1 | 1/128 | Flat | 287 | 314 |
| 1 | 1/256 | Flat | 547 | 578 |
| 31 | 1/4096 | Flat | 8243 | 8290 |

These are absolute precision budgets
on a calibrated measurement. At the
last setting even B=8288 allows
confusion of the two receiver readings.
The field equations distinguish the
directions sooner than a realistic
sensor could. A known f and d,
spatial alignment, timing and a way
to resolve values close to one are
all supplied. For the receiver the
field comparison covers C² at one
site. An instrument that records it
for later use would be another system.

## Trying to break delay on a grid

An ordinary lattice with continuous
time behaves differently. Replace the
second spatial derivative by the
nearest-neighbor second difference at
unit spacing on 8m+1 periodic sites.
Place velocities (5,0) and (u,w)
at sites −m and m with u²+w²=25.
Use u=−5 as reference.

The scalar propagators from either
site reach the midpoint in their
Taylor series first at degree 2m+1.
Each new spatial step takes two time
integrations. On-site terms cannot
move the first nonzero coefficient
earlier. The unique shortest path has
unit edge weights, so this term is
t^(2m+1)/(2m+1)! for unit velocity.

To check that feedback cannot change
the first differing coefficient, the
sum of the distances from **any**
site to both sources is at least 2m.
Thus the cross term of the two scalar
propagators starts nowhere before
degree 4m+2. If the first intensity
difference anywhere had lower degree
n, then C and the scalar propagators
could first differ at degree n+2 or
later by their second-order equations.
Neither mechanism can produce a
difference at degree n. The same
argument excludes a change of scalar
propagators at degree 4m+2.

At the midpoint the carrier intensity
derivative gap at order n=4m+2 is

    10(u+5) binomial(n,2m+1).

The receiver's force includes −2IC.
Its intensity C² has the reversed
gap four times as large at order n+2.
The [driver](identity.py) differentiates
the full discrete equations using
integer derivatives. The checker
uses ordinary rational Taylor series
on a shrinking interval of a line,
wide enough to avoid any need for
boundary values. All [32 pairs](controls.csv)
agreed, from orders 6 and 8 through
34 and 36. The polynomial lattice ODE
has analytic solutions near launch.
Even these high orders imply a signal
at arbitrarily small positive times.

## How far does one number go?

On this two-lobe family with f,d
known, any description predicting all
allowed responses must distinguish
every c. Conversely c suffices. This
classifies the states up to the stated
observer equivalence. It does not give
a finite-bit code for a real angle.

For general smooth carrier data a
sufficient description is the kernel
of all dot products among v(s,0) and
v_t(s,0) over all positions. Equal
kernels give an isometry of the spans.
Indeed a linear combination has squared
norm determined by the kernel, so
every linear relation is respected.
Extend the isometry to the plane.
The resulting global orthogonal map
preserves every allowed response.
Whether the entire kernel is necessary
is a further question.

There is **no fixed finite length**
of continuous real coordinates adequate
for all smooth states. Place n disjoint
known smooth bumps in the initial v
with n independent positive amplitudes.
The blank C has (C²)_tt=−4I initially.
Its intensities distinguish every
amplitude at the respective centers.
A continuous sufficient encoding into
fewer than n reals would give a
continuous injection from an open
subset of ℝⁿ into a lower dimension,
contradicting [invariance of domain](https://www.math.unipd.it/~barilari/notev242.pdf#page=23).
Allowing discontinuous encodings and
unbounded precision changes the question.

The distinction between exact recovery
and conditioning is familiar in
[Krener and Ide's observability work](https://www.math.ucdavis.edu/~krener/101-125/125.CDC09.pdf).
The delayed construction here uses
smooth fronts, finite propagation and
the particular radial interaction of
this model. No novelty claim is needed.

    python run.py 588
    python -B experiments/588-identity/check.py --details
