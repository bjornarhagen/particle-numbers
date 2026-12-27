# 638 · How far does a fixed oscillator get?

**A fixed linear oscillator explains
nearly all the decisions we tested.**
For the final energy test it agreed
with the nonlinear wave on 1,414 of
1,440 cases. Both gave the right
answer on every one of the 432 cases
with the reference on time and the
first timing error at most .35.

The task was to compare two intensities,
using a schedule and decision rules
we supplied. The oscillator stores a
value in motion. No part of this
test requires it to learn a rule.

## What goes into one trial?

Write δ=.01 and measure intensities
in units of δ. We choose a first
level X, a fresh Y and optionally a
third, known reference 12. Prepare
X=Y−s with s=−1,0,1. Our program
knows the answer to construct and
score the trial. Only the dynamics
see the inputs, one at a time. The
reader gets just the state or energy
specified for that comparison.

Use Ω=√2, T=π/Ω and pulse length h.
The starts are spaced d=T+u then
e=T+v apart. The [plan](PLAN.md)
fixed eight new Y values, six new
durations and ten clock settings
including stress cases. The clocks
are external. The decoder knows h
and δ but gets neither clock error.
No threshold depends on s or on a
measured training sample.

The three response models start at
rest. Put x=C−1 in the nonlinear
model and p=x′ throughout.

* **Impulse.** Add −2hδZ to p at
  the end of a pulse of level Z.
  Between kicks use x″=−2x.
* **Linear.** During the pulse use
  x″=−2x−2δZ. Use x″=−2x otherwise.
* **Wave.** Use the coupled rotating
  launches from [632](../632-contrast/).
  The receiver has nonlinear restoring
  force and the interaction changes
  both fields. The sources are present
  only during their own contacts.

### A direct calculation for the simple models

Define z=−(p+iΩx)/(2hδ). The impulse
adds Z. Free motion multiplies z
by exp(iΩt) in time t. Thus the
release values after two and three
impulses are

    z₂=Y+X exp(iΩd),   z₃=12+z₂ exp(iΩe).

For the rectangular force, z′=iΩz+Z/h
during each pulse. Integration gives
the same two answers multiplied by

    exp(ia) sin(a)/a,   a=Ωh/2.

This factor is common because all
durations agree. It accounts for the
spread of time each bit of the force
has been rotating at release. At
u=v=0 the impulse records are exactly
s and 12−s. In the linear model even
at the longest duration h=1/3, the
factor has modulus above .99 and
real part above .96. Both the
subtraction and its conversion to
energy are then elementary effects.

For the simple models E=p²/2+x²,
so √[E/(2h²δ²)]=|z|. In the full
model E=p²/2+(x+x²/2)². The fixed
readers are

| Code | Reading | Question |
| --- | --- | --- |
| D | Real part of z₂ | Which direction? |
| B | √[E₂/(2h²δ²)] | Any change? |
| F | Distance of z₂ from 12 | Which direction? |
| R | √[E₃/(2h²δ²)] | Which direction? |

D uses cuts ±.5. B reports change
above 1/√2. F uses displacement and
velocity as in [635](../635-delay/).
F and R both use the thresholds of
[636](../636-reference/) derived for
a first timing error up to .4 and
no third timing error. They are fixed
even when the test violates that
assumption. The first three readings
are alternative passive observations
of the same pair. None is fed back
into the third contact.

## Held-out decisions

The [tests](tests.csv) give these
counts out of 1,440 per column.
The stress settings are intentionally
overrepresented. There is no random
population behind these rates.

| Reading | Impulse correct | Linear correct | Wave correct | Only linear correct vs wave | Only wave correct vs linear | Different decisions, linear vs wave |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| D | 768 | 798 | 797 | 1 | 0 | 9 |
| B | 1,104 | 1,104 | 1,095 | 9 | 0 | 9 |
| F | 1,104 | 1,060 | 1,035 | 26 | 1 | 32 |
| R | 1,104 | 1,094 | 1,091 | 14 | 11 | 26 |

Two different wrong three-way
answers also count as a disagreement.
For the wave, requiring stability
of a correct decision to any ±.05
score error leaves respectively
791, 1,095, 1,012 and 1,071 hits.
In order D, B, F, R the largest
absolute differences between wave
and linear scores were about .723,
1.31, .398 and 1.20. Similar
decisions can conceal quite different
analog values.

### Checks of the predictions

* At nominal timing and j≤4, all
  models passed all four readers
  on all 72 trials, including the
  .05 error allowance. For u=±.35,
  v=0, all three passed R on all
  144 corresponding short trials.
  These include cases where D is
  poor. At u=.35, j≤4 the wave got
  only 24/72 on D. This tiny set
  of selected clocks is no guarantee
  on the entire interval.
* Across all 144 nominal comparisons,
  linear B was perfect, while wave B
  failed three times at h=1/3. For
  X=Y=9.17 at this duration both
  linear pulses cancel exactly. The
  nonlinear B score is about .804
  and falsely reports a change.
* F and R gave different decisions
  in 194 wave trials and 193 linear
  trials. Even at v=0, F compares
  to an external point while R uses
  a finite reference contact. Full
  period spacing at j≤4 left D with
  24/72 correct for all models.
* All prespecified predictions passed.
  The counterexample is to the broader
  interpretation that these decisions
  require nonlinear processing. A
  separate question is whether the
  analog departures specifically
  require two-way wave interaction.

## Information and control checks

Each Y and clock setting occurs
with all three answers. A rule
using only Y and the clock can
achieve at most one third on a
direction and two thirds on change.
The earlier level X is less clean.
Across one 24-input block it takes
ten distinct values, each paired
once with each possible label in
its range. Thus a lookup using X
alone gets at most **10/24** on
direction. Only X=5.17 through
10.17 in unit increments have all
three labels. This edge effect is
unavoidable in the means given
X=Y−s and the same distribution
of Y at each s. A draft design
with distinct fractional parts of
Y leaked every label through X.
We rejected it before trials.

In the [controls](controls.csv)
blocking the first contact or
erasing its result produced identical
scores. Each model got 72/216
correct on D, F and R, and 144/216
on B in either case. Pairing each
history with every label also gave
216/648 on each direction. Wave B
got 411/648 here. For each fixed Y
and replacement history the *same*
physical calculation was scored
against three targets. These are
exact arithmetic controls for broken
input links. They cannot be counted
as independent trials. Likewise
the second release precedes any
third clock error and is reused
across such conditions.

## What is being paid for?

The models share the input levels,
duration, clock, readout and target,
not the physical preparation. The
simple drive supplies the levels
directly to the force. Its work on
the oscillator in a rectangular
pulse is −2δZ times the displacement
change. For an impulse it is the
change of kinetic energy across
the kick. Work may have either
sign. The wave system instead pays
for the rotating initial velocities,
fresh sources, couplings and their
timed removal as in 632 and 636.
Reset also removes stored energy.
All three use one position and
one velocity for retained state.
The extra source fields increase
cost during nonlinear contacts.
The imposed .01 change scale, .12
reference, thresholds and observation
precision are part of the task. This
is a comparison of predictive
mechanisms with no claim of equal
energy or hardware efficiency.

## Reproduction

Run `python run.py 638` and
`python -B experiments/638-oscillator/check.py --details`.
The [driver](oscillator.py) uses
the 632 complex RK4 solver at 256
and 512 steps per unit. The
[checker](check.py) uses the 632
real intensity Taylor recurrence
at 8 and 16 steps per unit, in
reverse case order. It rotates
real coordinates about shifted
equilibria for the simple models
instead of using the common complex
factor. This comparison shares the
two previously tested solvers. The
independent equation audit is in
[637](../637-audit/).

Each model's four scores are
rounded to 10⁻¹². The digits of
the decision code, padded on the
left to four positions, encode
D+1, B, F+1, R+1 using their
classified labels. Decisions
agreed at both resolutions and
after rounding. RK4 energy errors
stayed below 2.6 × 10⁻¹², Taylor
balance errors below 1.5 × 10⁻¹⁶.
The largest score refinement
differences were below 2.8 × 10⁻⁹
and 6.7 × 10⁻¹² respectively.
Fine replay differences stayed
below 1.9 × 10⁻¹⁰.
