# 550 · The decision appears first in position and velocity together

**One forced oscillator can choose the
branch of [543's camera](../543-causal/).**
It receives opposed pulses from two raw
peak heights. The dynamics amplify the
first pulse while waiting for the second.
Their relative effect tells us which
competing wait we might have to handle.
We can read the decision in time from a
combination of position and velocity.

There is an important timing limit.
When a particular decision is required,
the oscillator eventually settles into
the corresponding state, +1 or −1.
At the deadline its position is still
**negative for either decision**. A
detector of the settled sign alone would
arrive too late.

This device needs a **matched physical
clock**. The original camera could ignore
any continuous increasing retiming. Here
the wave and device run in the same time
units. External components still supply
the maximum detector, counter, calibrated
pulses, gain, reset and final readout.
The oscillator implements one comparison
in the decision, leaving the other tests
and choice of index to the camera.

## What is being compared

Use [the planned device](PLAN.md). For
j=0 there is no shorter wait, so branch 2
is always safe. For j≥1 write U=uⱼ≥4100,
h=1/U², m=mⱼ, L=.99m, R=5/2 and k=n/R.
Recall xᵢ=−2 log(bᵢ/F) for measured peak
heights bᵢ and F=exp(−πR/4). Put

    D=x_L−x₀,   q=πL/D,
    Q₋=3(U+2)²+.04,   Q₊=3(U+6)²−.04.

The two possible final speeds are within
.0334 of q by [543's pilot bound](../543-causal/README.md#what-the-pilot-can-predict).
For a shorter competitor to pass, the
true speed must be below 3(U+2)². For
a longer competitor it must exceed
(3U+18)²/3=3(U+6)².

| Value at the pilot | Safe test |
| --- | --- |
| q≤Q₋ | Branch 1, choose the even true index |
| Q₋<q<Q₊ | Either, because neither competitor is possible |
| q≥Q₊ | Branch 2, check the danger from a higher label |

The strict overlap allows a physical
comparison with error. We use this table
even at equality. Choose the middle of the
two corresponding **gaps**,

    D*=πL(1/Q₋+1/Q₊)/2.

On either outer row |D−D*|≥1980h.
In fact m=1989900(U+10)/4110, so
479U<L<482U and

    πL(Q₊−Q₋)/(2Q₋Q₊) > 3.1415·479·24 h/[18(1+6/4100)⁴].

## A second ring with two pulses

Use the spatially constant real mode of
[the same damped equation](../540-tail/PLAN.md)
with an added spatially uniform force f.
Start at u=v=0 and let

    u′=v,    v′=u−u³−v/2+f,
    λ=(√17−1)/4,    a=λ+.5,    z=v+a u.

The last combination obeys

    z′=λz−u³+f,    u′=z−a u.

Write G=exp(a D*). At offsets 1 and L
apply rectangular forces lasting h, with
areas −A₁ and +A₂ respectively,

    A₁=.1 b₁(1+ε₁),   A₂=.1 G b_L(1+ε_L).

The first peak used is b₁ so j is already
known. Both gain errors obey |ε|≤100h.
Begin each force at the downward .04
gate exit plus any delay in [0,10h].
The two pulses do not overlap. At the end
of the second pulse read z. Negative selects
branch 1, positive branch 2. A tie can use
either. The forces contain no q test or
binary answer.

### Timing budget

Measure time from the first pulse onset,
with τ the delay to the second onset.
The [gate and center bounds](../543-causal/README.md#guarantees-for-the-true-label)
give nominal peak times tᵢ at the phase
centers, coordinate errors
|xᵢ−(tᵢ−πR/2)|<4.42/(k√k), and gate
exits from tᵢ to tᵢ+2/k. Also

    U−1.5<√k<3U+21.5,     .999U²<k<9.04U².

Thus the two gate delays differ by at
most 2/k. Accounting for the one-return
shift from offset zero to one,

    |τ−D| < π/(k−.25)+2/k+8.84/(k√k)+10h < 16h.

From |q−k|<.35 and the bounds on L,
166/U<D<1520/U. Hence τ>165/U and write
completion occurs before 1530/U. Between
the pilot center and the center at offset
m there are .01m returns. The time is
between 1.67/U and 16/U, by dividing
.01πm by k±.25. Even after 2/k+11h for
the gate, delay and pulse, the decision
precedes the first distant center. Total
elapsed time to that center is below 1550/U.

### The sign at write completion

The gain obeys G<1.18 since D*<.124.
Using the starting window and b_L<b₁,
.0136<A₁<.0151 and A₂<.018.
The log ratio competing in the growing
coordinate is

    log(A₂/A₁)−λτ
      = a(D*−D) + (x₁−x₀)/2 + λ(D−τ)
        + log[(1+ε_L)/(1+ε₁)].

The last three terms together cost less
than 216h, by x₁−x₀<3.15/k and the log
bound 200h/(1−100h). On either required
row this leaves the correct sign and
magnitude greater than 2300h.

At write completion the two forcing terms
in the integral for z give

    (A₂−A₁ exp(λτ)) (exp(λh)−1)/(λh).

The last factor is at least one. The
magnitude is at least
.0136[1−exp(−2300h)]>31h on the required
rows. We must still allow the cubic term.

For all elapsed t through the deadline
we have |z|<.046 and |u|≤.046t. Indeed
the former gives the latter by integrating
u′+a u=z. The integral for z then gives

    |z(t)| ≤ 1.35 [.0331+.046³t⁴/4] < .046

since exp(λt)<1.35. This excludes a
first crossing. Before the second pulse
the same bound with .0151 gives |z|<.021.
So through completion |u|≤.022t, using
.025h<.001τ for the last pulse. The
omitted cubic in z now costs at most

    1.35·.022³(1530/U)⁴/4 < 2h.

This proves the required sign and
|z|>20h. Moreover |u|<34/U at completion
and |u|<35/U through the deadline. With
σ the required sign and w=σz, after the
force ends

    w′ ≥ λw−(35/U)³ > 0    whenever w≥20h.

So the decision persists through the
deadline. An additive read error of 20h
or less cannot change a required decision.

## Two meanings of storage

### Position alone has the wrong sign in time

The linear impulse response in position is

    K(t)=[exp(λt)−exp(−a t)]/(λ+a).

By the mean value theorem .61t≤K(t)≤1.35t
over the interval above. From completion
to the deadline the first pulse has age
at least 164/U and the second at most
16/U. The integral of K against the cubic
has magnitude at most

    1.35·.046³(1550/U)⁵/20 < .001/U.

Thus

    Uu < −.61·164·.0136+1.35·16·.018+.001 < −.9.

The displacement is negative and smaller
than .1 in magnitude for both outcomes.
Even a precise read of its sign would
fail on the required positive cases.

### The unforced dynamics eventually settle

For a required result write y=σu, p=σv,
w=p+a y after completion. Then w>20h at
completion and the energy

    E=p²/2−y²/2+y⁴/4,    E′=−p²/2

starts below .002 by |z|<.046 and
|u|<34/U. We show it becomes negative
in the correct well.

If y is initially negative, w′≥λw while
it stays negative. Hence y′=w−a y>0
and y reaches zero with positive velocity.
If y starts positive with p<0, while it
decreases and stays positive we have
w′≥λw−(34/U)³. This is strictly positive
at 20h and forces w to increase beyond
a·34/U if the descent continued. So y
cannot reach zero going downwards, and it
turns at p=0 with negative energy.

It remains to consider 0≤y<.01 moving
outward. While 0<y<.5, p cannot turn
negative because p′=y−y³>0 at p=0.
If E stays nonnegative up to y=.5,
then p≥y√(1−y²/2)>.93y. In particular
it reaches .5 in finite time. From .01
to .5 the energy loss would exceed
.93(.5²−.01²)/4>.002, a contradiction.
Thus E becomes negative while y>0.

Energy then keeps y bounded away from zero.
Both y and p stay bounded by the energy
sublevel. Since p′ is bounded and the
integral of p² is finite, p tends to zero.
Every limiting position must have y−y³=0,
otherwise the acceleration stays separated
from zero for a fixed short time near a
subsequence, contradicting p→0. Therefore
y tends to 1. The result is stored in the
limiting sign under these ideal unforced
dynamics. Further forcing or physical
disturbances after writing are outside
this guarantee.

## What this would cost

Within a wait bin U grows in proportion
to √n up to constant factors. Pulse
duration and allowed delay errors are
of order 1/n. A finite area in that
duration requires force of order n.
The allowed relative gain error and the
sufficient absolute read error in z
scale as 1/n. Combining u and v to this
accuracy is part of the apparatus. The
peak sensor still needs the original
n^(−3/2) scale. An exactly rectangular
pulse is an idealization, with abrupt
switching. A bandwidth estimate for a
particular physical source would require
its own waveform and calibration.

No mechanism here times the counter,
sets G, resets the second ring, makes its
input spatially uniform or implements
the remaining branch tests. A brightness
measurement |u|² of the settled state
also loses the sign. This is an example
of an operation in an externally driven
mode of the equation, not evidence of a
self-contained camera.

## Simulations and checks

All 144 required decisions in the
[tests](tests.csv) were correct. The
smallest displayed signed margin σz/h
at completion was about 33.205. All 36
middle cases allowed either branch and
changed sign with the prescribed gain
and delay changes as predicted. Position
at the deadline was negative in all 180.
Center damping plus the prescribed sensor
offsets is feasible by 534 because
2/k²<.1 n^(−3/2). Both chosen onset times
are between 3h and 9h after their centers,
so the permitted delay after the gate
can realize them.

Among the [controls](controls.csv) using
G=1 gave all eight negative outcomes,
four wrong. Changing the rate between the
two rings in the adverse direction gave
eight wrong signs out of eight. These
deliberate changes illustrate the dependence
on calibration and elapsed time.

The [driver](latch.py) solves for u,v
by degree 52 series in local time on each
constant-force segment, at 115 decimal
digits. The [checker](check.py) instead
uses u,z, degree 40 and a 300-bit fractional
grid. For each segment it substitutes the
polynomials back into the two equations,
including every term in the cubic through
degree 120. On the unit interval the sum
of absolute residual coefficients bounds
the defect. It is below 10⁻⁴⁰ in both
coordinates. Both polynomials stay below
.1 in absolute value.

For clarity, each normalized segment has
duration factor d<.38 and its force enters
as the signed area. On |u|≤.2 the right
side has maximum row sum of absolute state
derivatives at most
d max(1+a,λ+3·.2²)<1. Coefficient inputs
to this check cost less than 10⁻⁶⁰ in the
defect. The checker bounds π by arctangents
through 210 terms at 1/2 and 1/3, truncates
roots on the binary grid and uses 120 terms
for exp at arguments of magnitude ≤2.
The exponential tail is below a grid step,
and rounding a recurrence term costs at
most one step before propagation by factors
≤2/j. These errors stay below 10⁻⁸⁰ in
the elementary constants. The segment data
use fixed rational multiples of those
constants, with time factors below one,
gain below two and no small gap inversion
in the checker.

With initial error zero the integrated
error through at most four normalized
segments is below 10⁻³⁷, since exp(4)<55.
This also keeps the solution inside the
.2 region. The checker requires the same
displayed integers across that error
interval. Eventual storage follows from
the energy argument, independently of the
finite-time integration.

    python run.py 550
    python -B experiments/550-latch/check.py --details
