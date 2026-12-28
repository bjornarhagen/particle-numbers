# 652 · A long wait selects the useful part of a memory

**A single nonlinear receiver
beat the best current-pair rule
by one extra correct answer per
720 trials in expectation.** The
decision uses just two velocity
thresholds. The gain relies on
an intentionally chosen waiting
time, a lossless oscillator and
a persistent noise law.

The cost is extreme. At h=1/32
we waited about 1.19 million
periods. A simple cubic calculation
on two saved differences gives
the same decisions on the nominal
grid. The receiver has no speed
advantage and learned no rule.

## Which previous input is useful?

Use the two laws of [650](../650-evidence/).
Each pair has a fresh label
s=−1,0,1 uniformly, a test Y and
an example X=Y−s+q. The noise
weights below are divided by 40.
Choose A or B equally for both
pairs and draw independently
within that law.

    q   −2  −1   0   1   2
    A    1  16   6  16   1
    B    4   4  24   4   4

Write the previous difference
as o and the current one as
d=Y−X. Only the fresh s is
scored. Every Y is independent
of these variables. With only
the current pair, sign d maximizes
the probability of being correct,
giving zero at d=0. Its accuracy
is 7/12 averaged over both laws.

These are the probabilities
of one **signed** previous value
times 120, listed by magnitude.

| | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| A | 38 | 23 | 17 | 1 |
| B | 32 | 32 | 8 | 4 |

For example o=2 comes from
s=0,q=−2 or s=1,q=−1. Call
the corresponding old weights
a and b. For d=±1, switching
from sign d to unchanged changes
the correct count by

    (16−6)a + (4−24)b = 10a−20b

in units of 1/(2·120²). At d=0
switching from unchanged to
either change gives exactly the
same difference. At |d|≥2
sign d remains optimal under
both laws. The only beneficial
old values are ±2, each worth
10 in those units per useful flip.
All six flips together earn
60/28800=1/480. This is the
upper bound using complete
unlabeled pairs, reached by the
designed reader in [651](../651-history/).

### A restriction on one linear measurement

Consider any score αo+βd+c with
two ordered thresholds giving
−1,0,1. Hold d fixed. The answer
must be monotone in o, in either
direction or constant. If both
endpoints o=±3 give the baseline,
so does every interior value.
Otherwise for d=−1,0,1 at least
one endpoint costs at least 70,
since 10a−20b=−70 there and
choosing the opposite change
at d=±1 is even worse. The two
possible improvements inside save
at most 20 combined. Summing over
d proves the 7/12 upper bound.
It also holds after conditioning
on the two independent Y values
and averaging. It does not bound
nonmonotone readouts.

## Using the free period

The project proposed this test
after the period calculation in
[646](../646-phase/). Keep
[632](../632-contrast/)'s rotating
sources and uniform receiver.
Use δ=.01, Ω=√2, T=π/Ω and
contact widths b=.4h then h.
The launch schedule is external.

    start                   level        duration
    0                       old X            b
    T                       old Y            b
    2NT + e                 current X        h
    (2N+1)T + e             current Y        h

Start C=1 at rest. Carry only C,C′
between launches. At final release
read D=−C′/(2δh). Answer sign D
outside [−.5,.5] and zero inside.
No intermediate measurements or
inputs based on the state are
supplied.

The exact linear oscillator with
rectangular drives −2δ times
each launched level gives

    D_lin = d sinc(Ωh)
          + .4 o sinc(Ωb/2) cos(Ω(e+h−b/2)),

by integrating the velocity impulse
response cos(Ωt). Here sinc x
means sin x divided by x. This
falls under the linear bound
regardless of N.

For the nonlinear receiver write
V=C′+i(C²−1)/√2 and r=|V|.
The first pair gives

    V=−2δbo+O(h²).

This follows from first-order
velocity kicks half a small period
apart. During the long gap r
stays constant. The phase speed
is ΩC, and C=√(1+√2 r sin θ)
at phase θ. The full period P
therefore has excess

    Δ=P−2T=3πr²/(4Ω)+O(r⁴).

Subtract N−1 full periods from
the long gap. The remaining time
is exactly T+e−b−(N−1)Δ. This
step avoids accumulating an
integration error on millions
of turns. It is a simulation
shortcut with no effect on the
physical schedule.

With N=O(h⁻²) the residual gap
is bounded, and

    Ω(N−1)Δ = 3πδ²b²No² + O(h).

In that remaining bounded time
C=1+O(h), so ordinary rotation
predicts the phase to O(h).
The current pair adds its own
velocity kicks and another half
period. Normalizing the velocity
gives

    D = d+.4 o cos(Ωe−3πδ²b²No²) + O(h).

This also holds at o=0 since the
old response then has size O(h²).
Crucially, we used the exact
period *before* approximating
the bounded part of the motion.

Take e=0 and N nearest to
1/(54δ²b²). The limiting previous
contribution is .4 o cos(πo²/18).

| | o=0 | o=1 | o=2 | o=3 |
|---|---:|---:|---:|---:|
| Added score | 0 | .39392 | .61284 | 0 |

Negating o negates the addition.
Only o=±2 crosses the half-unit
decision boundary. At o=2 it
switches d=−1 to unchanged and
d=0 to increase. The mirrored
case o=−2 makes the other two
useful switches. Four of the six
possible gains give 40/28800,
or **1/720**, above 7/12. The
finite alphabet has a strictly
positive minimum limiting margin,
so these decisions persist at all
sufficiently small h in the model.

**A simpler calculation after
seeing the results.** If a reader
can retain o and see d separately,
apply the same cuts to

    d + o(9−o²)/18.

The extra term at o=1,2,3 is
4/9,5/9,0. This reproduces the
same four switches exactly. This
control exposes how little logic
is required once an external
nonlinear step is allowed.

## Finite checks

The [plan](PLAN.md) fixes three
new old Y levels, three current
Y levels and all seven signed
differences for each. There are
441 distinct trajectories per
setting. The [scores](tests.csv)
do not depend on the law once
these inputs are given. Apply
the exact [probability weights](controls.csv)
to those same trajectories.

| h | N | Time to read | Max score error vs prediction | Minimum threshold distance |
|---|---:|---:|---:|---:|
| 1/128 | 18,962,963 | 84,250,227 | .01233 | .10508 |
| 1/32 | 1,185,185 | 5,265,640 | .04842 | .10265 |
| 1/8 | 74,074 | 329,104 | .18106 | .06823 |

All nominal decisions matched
the limit, even at the largest
width. The following percentages
average AA and BB equally under
persistence. Safe counts require
the correct label under *every*
score error of the given size.
These are weighted enumerations,
not samples. All modified settings
use h=1/32.

| Setting | Wave correct | Safe ±.02 | Safe ±.11 |
|---|---:|---:|---:|
| Nominal, 1/128 | 58.4722 | 58.4722 | 45.8889 |
| Nominal, 1/32 | 58.4722 | 58.4722 | 45.8889 |
| Nominal, 1/8 | 58.4722 | 58.4722 | 50.0833 |
| Reset before current X | 58.3333 | 58.3333 | 58.3333 |
| N=3 | 57.5000 | 57.5000 | 44.9167 |
| Shift e=−.30 | 58.3333 | 58.3333 | 56.9167 |
| Shift e=+.30 | 57.5000 | 57.3765 | 56.3565 |
| 80% of N | 58.4722 | 58.4722 | 44.4722 |
| 125% of N | 58.4722 | 58.4722 | 40.2500 |
| 50% of N | 57.5000 | 57.5000 | 44.9167 |
| 150% of N | 57.3611 | 57.3611 | 49.0833 |

The matched linear calculation
gave 57.5% in every nonreset
setting. One prediction failed
as a finite approximation. At
e=+.30 the phase estimate still
gave 58.4722%, but 36 of 441
actual decisions disagreed.
The approximation was close
to a threshold for |o|=3.

## Costs and failure modes

**Clock.** Choosing a different
integer N by many whole turns can
still work. Slipping by part of
a turn can instead erase the gain.
In the limit, to preserve every
nominal decision even with ±.02
score error, the o=2 contribution
must exceed .52 in magnitude.
Nearby errors of either sign are
safe for

    |e| < (acos(.65)−2π/9)/√2 ≈ .11673.

For o=3 the magnitude must stay
below .48, giving the looser limit
asin(.4)/√2≈.29099. The unit old
difference always contributes at
most .4. Without score noise the
first limiting bound becomes
.13968. These are local timing
bounds around the nominal setting
in the small-h limit, with e
shifting both current launches
together. They are not finite-h
guarantees.

For scale, holding a five-million
unit wait within .1 time unit
requires about two parts in
100 million in timing if error
accumulates steadily. The units
are model time. At h=1/32 a
score error of .02 means velocity
error .0000125. The apparatus
must prepare four signals, switch
them in and out at prescribed
times, and maintain the old
oscillation over this interval.
Each fresh source at intensity I
costs 1/64+12I² before switching.
The model does not price the
clock or protection from loss.
The [651 alternative](../651-history/)
uses a more complicated reader
and only three half-periods
between first and last launches.

**Changing laws.** Switching A to
B or B to A without notice gave
54.7222% when averaged equally.
With independent old and current
laws the average was 56.5972%.
The current-only rule keeps
58.3333% in both cases. Under
an equal initial mixture with
probability p of retaining the
same law, the nominal reader earns

    [421p+394(1−p)]/720.

It needs **p>26/27** to beat
420/720. For illustration, if a
single permanent reversal occurs
at a constant hazard λ per unit
time during the long gap, survival
is exp(−λ times gap). At h=1/32
the hazard would have to stay
below about 7.17×10⁻⁹ per time
unit. No such hazard is measured
here. An unknown persistence
time is a serious cost.

**Damping.** Add any fixed
positive linear drag −γC′
during the long gap. For small
h the old release lies near the
stable equilibrium C=1 with
energy O(h²), and free drag only
decreases energy. It remains in
the positive well. The local
estimate in [648](../648-loss/)
with zero forcing gives exponential
decay of a norm equivalent to
|V|, at rate at least
.39γ/(2+γ²) once close enough.
The wait grows as h⁻². Thus even
after dividing by h the old signal
vanishes. The next two contacts
act on a state arbitrarily close
to reset on that scale. A fixed
positive loss rate defeats this
limiting memory mechanism.

## Verification

Run `python3 rotation.py` and
`python3 check.py --details`
with standard Python and 632
alongside. For x=2r², the driver
uses the first six terms k≥1 of

    Δ/(2T)=Σ binom(4k,2k) binom(2k,k) (x/64)^k.

This follows by integrating the
binomial expansion of the phase
formula over a turn. The tail
is at most x⁷/(1−x) since each
coefficient of xᵏ is at most 1.
The driver checks x<.001.
The checker instead pairs opposite
half-turns and computes the small
excess directly by rationalizing
the difference from two. It uses
32 and 64 midpoint samples per
half-turn. The free period itself
is not subtracted numerically
from a nearly equal constant.

Direct complex RK4 at rates 256
and 512 and intensity Taylor
integration at rates 8 and 16
agreed on all decisions and all
44 rows of weighted counts. Maximum
refinement was below 1.34×10⁻⁹
and cross-method differences below
8.8×10⁻¹¹. Energy residuals were
below 9.7×10⁻¹⁴ and angular
invariant errors below 1.4×10⁻¹⁷.
The closest threshold distance
exceeded .01262. At N=3 the
largest score difference between
skipping and direct integration
was below 2×10⁻¹¹. The longest
cases rely on period reduction,
with no direct integration of
millions of turns. These finite
checks are numerical.

[Topic guide](../../ADAPTATION.md) · [Sources and methods](../../SOURCES.md#study-652)
