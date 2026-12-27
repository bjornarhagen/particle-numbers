# 567 · A carrier can write a record to a fresh field

**A second interaction transferred the
original sign product without an
intermediate decision.** At the calibrated
delay the final receiver alone gave 28
correct answers in 28 held-out trials.
The same reader got only 16 of 32 at
each of the other two delays.

The carrier v is the only state that
passes between the two stages. The
experiment still needs a schedule,
external switches and fresh fields.
[570](../570-corridor/) tests simultaneous
fields with travel between separate
interaction regions.

## What passes between stages?

Use the [two-field dynamics](../551-packets/).
The input u contains two approaching
phase pulses with signs σ,ρ. The goal
is to recover σρ. The [schedule](PLAN.md)
is fixed before any wave evolves.

| Time | Active pair and operation |
| --- | --- |
| 0 to 16 | Couple u and v with g=2 |
| 16 to T | Set g=0, remove u and its velocity, let v travel |
| T to T+2 | Put C=1 and C_t=0 in the first slot and set g=2 |
| T+2 to T+4 | Set g=0, discard v and its velocity, evolve C alone |

We keep the full complex v and v_t
between stages. Field diagnostics,
including the energy and momentum,
never enter a force, a switch or the
initial state of C.

At the second contact the equation gives

    C_tt(T) = −2 |v(T)|²
    1−|C(T+s)|² = 2s² |v(T)|² + O(s³).

Thus even a blank receiver can respond
to a difference in carrier intensities.
The short-time expansion explains the
start of transfer. The simulation tests
what survives the full interaction and
a further two units of free flight.

Reversing both input signs conjugates
u. It leaves v unchanged, including
its velocity. The new C therefore
cannot tell those two inputs apart.
For independent fair signs, even an
accurate product reading reveals neither
individual sign.

## Reading C

Measure 1−|C|² at the 369 sites x≤−2.
One calibration pair at T=20 sets a
fixed projection as in [565](../565-release/).
Normalize the two profiles and take the
unit vector pointing from opposite to
matching signs. The sign of the projection
of a new reading onto this vector gives
the answer. This costs a timed, calibrated
spatial measurement and a stored vector
of 369 weights. The comparison needs no
carrier strength b.

The [tests](tests.csv) also compare
opposite products directly with the
other inputs fixed. Distances are norms
with spacing 1/8. Divide distances by
b² to make different launches easier
to compare. The measurement precision
for a fixed normalized margin tightens
with decreasing b.

| T | Flight duration | Calibrated projection |
| ---: | ---: | ---: |
| 18 | 2 | 16/32 |
| 20 | 4 | 28/28 held out |
| 22 | 6 | 16/32 |

At 20 we exclude both calibration inputs
and their conjugate copies. At each delay
half the trials are symmetry copies.
Distance in the field and accuracy of
one chosen projection are different
questions. For the calibration launch
at T=18 the two receiver profiles had
distance .331867 but both projections
were positive. At T=22 the distance was
.282073 but both projections were negative.

Across the 96 main trials, the smallest
carrier intensity distance on the left
was .09636. The smallest whole receiver
distance in (C,C_t) at separation was
.17649. After free evolution it was
.18263. The smallest left receiver
intensity distance was .27830.

## Is there another path to C?

* Keeping the original u and u_t alive
  with g=0 until T gave the same v,v_t.
  The second stage receives just those
  two arrays and an independent vacuum.
* Blocking the second interaction left
  C in the vacuum.
* Replacing the carrier with a wave
  that had flown uncoupled from launch
  still produced a receiver response,
  identical for both products. This
  control uses the same probe strength,
  charge and flight duration. It costs
  a separate preparation.

The [controls](controls.csv) track both
switches and discarded field energies.
Removing a coupling deletes its cross
potential as in [566](../566-invariants/).
Introducing C in the vacuum adds no
initial cross energy. These operations
require external intervention. In the
model, neither the work nor the discarded
fields drive C.

## Two carriers with the same rounded readout

In the [clock test of 566](../566-invariants/README.md#what-if-release-is-possible-only-on-clock-ticks)
one matching and one opposite launch
give the same energy and momentum per
absolute charge at 16 fractional bits.
They use b=1/30, shift −5/8 and phase
amplitudes .68 and .71. We ran both
sign products under **each** schedule,
always introducing C at T=20.

| Release time | Matching A,B | Opposite A,B | Final receiver distance at fixed release |
| --- | --- | --- | ---: |
| 13624/1024 | 2.411694, −2.168327 | 2.354070, −2.095364 | .110304 |
| 15281/1024 | 2.354060, −2.095365 | 2.355024, −2.104642 | .212656 |

The matching late and opposite early
carriers both encode as (154276,−137322)
at that precision. Their final receiver
images differed by .111076. The wave
can convey information omitted from
those two rounded numbers. The release
times themselves differ. Holding signs
fixed and changing the release also
changed the images, by .191814 for
matching and .116407 for opposite.
The selected pair alone cannot rule out
a timing cue. The two fixed-schedule
comparisons in the table remove that
ambiguity.

## Checks

The [driver](relay.py) uses Fourier
evolution on 768 and 1536 sites. The
[checker](check.py) uses 1536 and 2304
sites and evolves v/b with finite
differences. Both take 1/1024 time
steps between 12.875 and 15.5 for the
selected releases. Each method directly
checks the rounded coincidence.

The largest change on refinement was
below 4.34·10⁻⁷. Agreement with stored
values was within 3.35·10⁻⁸. Relative
energy error on the finer Fourier grid
was below 8.55·10⁻¹⁰, conjugation error
below 2.77·10⁻⁹ and edge error below
1.49·10⁻¹². Both solvers recorded zero
difference in the carrier when removing
the old signal early or late.

    python run.py 567
    python -B experiments/567-relay/check.py --details
