# 581 · What the receiver keeps after separation

**Both receiver integrals separated
the two signs in the nominal run.**
They stay constant after the coupling
ends. The distinction survived three
more units of independent evolution.
Changing when the interaction began
or ended broke both calibrated readers.

## The comparison

Take the rounded launch from
[576](../576-receiver/). The amplitude
.733545590307 and release time
14.373377415985 come from [574](../574-coincidence/).
Keep the other amplitude .66 and
b=11/96. Fix σ=+1 and compare ρ=±1.
Reversing both signs would conjugate u,
giving the same carrier v again.

At release switch off the first
interaction. Remove u and its velocity.
The only data passed to the next stage
are v and its velocity. At time T
prepare C=1, C_t=0 and couple it to v
for duration h. Switch off the coupling.
The two fields then evolve independently.
Neither switch takes any input from the
waves. The [blocked control](controls.csv)
uses the same carrier with zero coupling
to C throughout.

## The same start and duration

At T=20, h=2 the incoming carrier
integrals agreed to better than
10⁻¹² on the finer Fourier grid.
The [outgoing receiver](tests.csv)
gave the following readings. All
entries are in units of 10⁻⁶.

| Signs | E_C | P_C | Switch work W | E_v−E_in | P_v−P_in |
| --- | ---: | ---: | ---: | ---: | ---: |
| Matching | 505.711 | −51.025 | 453.462 | −52.249 | 51.025 |
| Opposite | 533.044 | −58.670 | 474.945 | −58.099 | 58.670 |

Energy differed by 27.333 units.
Of that gap 21.482 came from a
difference in switching work. The
remaining 5.851 came from greater
energy loss by the carrier for
opposite signs. The momentum gap
of 7.645 was balanced by an opposite
gap in the outgoing carrier.

This is numerical evidence for the
rounded launch and these delays.
[575](../575-enclosure/) addresses a
nearby exact match in the incoming
integrals. The finite-delay values
here have no continuum error bound.

## Changing the schedule

At nominal calibration a reading
below 519.377 in energy or above
−54.847 in momentum indicates matching
signs. Use each rule separately at
full precision. The two calibration
trials are excluded from these totals.

| Held-out schedules | E_C correct | P_C correct |
| --- | ---: | ---: |
| h=2, T=18,19,21,22 | 4/8 | 5/8 |
| Seven other durations, T=18,…,22 | 36/70 | 35/70 |

The [planned search](PLAN.md) for
an ordering reversal found none
among 40 schedule pairs. Matching
signs always gave smaller energy
and less negative momentum in the
saved table. Both readings moved
with the contact time. For h=2 the
ranges overlap even with just the
start time T unknown.

| T | E_C matching | E_C opposite | P_C matching | P_C opposite |
| ---: | ---: | ---: | ---: | ---: |
| 18 | 541.972 | 567.268 | −59.010 | −68.639 |
| 20 | 505.711 | 533.044 | −51.025 | −58.670 |
| 22 | 474.322 | 501.785 | −44.559 | −50.734 |

If these endpoint inequalities hold
in the continuum, both energies pass
through 520 as T varies, and both
momenta pass through −55. Continuity
would rule out decoding from either
single integral alone under arbitrary
T in this interval. The times for an
energy tie and a momentum tie need
not coincide.

### Combining the readings after seeing the data

At h=2 the time shifts move E_C and
P_C in opposite directions. A weighted
sum partly cancels them. In the same
units try S=4E_C+19P_C. The lowest
matching S was 1046.691 and the highest
opposite S was 1043.192. A threshold
of 1045 separated the ten readings.
Both weights and threshold were chosen
after seeing the results. At each of
the other seven durations this rule
gave only 5/10 correct. This observation
needs fresh tests at h=2.

## Why the receiver can keep a record

For real C the second interaction gives

    C_tt = C_xx + (1−C²−2|v|²) C.

Once released, C follows the same
equation with the last term in the
parentheses removed. On the periodic
domain the [receiver energy and momentum](PLAN.md#observables)
are then **exactly constant** for
smooth solutions. For energy, integrate
by parts to get

    dE_C/dt = ∫ C_t [C_tt−C_xx−(1−C²)C] dx.

For momentum, replace C_t by −C_x in
that integral. The additional terms
are spatial derivatives with zero
integral. Both brackets vanish in free
flight. C is real so its charge is
zero. The integrals require the full
ring, including spatial derivatives
and velocities.

### The switch can do work

Write I=|v|². During the second contact
the interaction energy is ∫(C²−1)I dx.
Turning it on against the vacuum costs
zero. Turning it off adds work

    W = ∫ (1−C²) I dx.

The same clock schedule can cost
different amounts on the two inputs.
Let E_in and P_in be the carrier
readings before contact, E_v and P_v
its free readings just after it. Then

    W−E_C = E_v−E_in
     −P_C = P_v−P_in.

There is no momentum kick because the
switch is uniform in space. The first
switch also does work and the discarded
u takes energy away. The simulations
account for those separately.

### What drives the first signal

Now use I and I_t **at the start**
of contact. Smooth short-time expansion
gives

    C = 1−I h²−I_t h³/3 + O(h⁴).

Consequently E_C and W both start
with M h², where M=2∫I² dx. The
switch supplies all of that leading
energy. In fact, while coupled,

    dE_v/dt = ∫ (1−C²) I_t dx.

Integrating the leading term gives

    W−E_C = (2h³/3) ∫ I I_t dx + O(h⁴)
          = h³ M′(T)/6 + O(h⁴).

Here M′ is along free flight before
contact. For momentum the nominal
cubic term is −2h³∫I I_x dx, zero by
periodicity. In the quartic term use
∫I I_xt dx = −∫I_t I_x dx to get

    P_C = K h⁴ + O(h⁵)
    K = −∫ I_t I_x dx / 3.

Thus the force samples the intensity
profile. The two leading coefficients
probe how concentrated that profile
is and how its motion aligns with its
spatial slope. The expansion gives
no accuracy guarantee for h=2.

For each duration the table shows
the largest relative difference from
the leading term across all ten inputs.
The 20% prediction at h=1/16 held.

| h | E_C vs M h² | W vs M h² | P_C vs K h⁴ |
| ---: | ---: | ---: | ---: |
| 1/16 | .217% | .275% | .489% |
| 1/8 | .590% | .726% | 1.163% |
| 1/4 | 1.793% | 2.146% | 3.041% |

## A failed boundary prediction

The [plan](PLAN.md) expected field
and velocity deviations below 10⁻⁷
at |x|≥40. The first Fourier check
failed there, reaching .00010939.
We kept this monitor and separately
tested the edge of the causal cone.

Both pulses have support radius 8,
centered at ±9. Initially the fields
and velocities equal the vacuum for
|x|≥17. The principal part of each
equation is the wave operator with
speed one. Lower-order terms are
local and vanish in the vacuum.
Uniqueness on a backward light cone
therefore gives vacuum for |x|≥17+t.
Every switch preserves the vacuum
there and clearing u removes a field.
The latest observation is at t=29.
Thus the continuum front can reach
46, still short of the periodic seam
at 48. A signal near 40 is allowed.
The new numerical check uses |x|≥46
with the same tolerance.

The finer [Fourier solver](output.py)
gave .0001093900 at the original
monitor. The finer [finite differences](check.py)
gave .0009546765 when monitoring
the scaled carrier v/b and its scaled
velocity. Multiplying by b gives the
same physical size. At |x|≥46 both
methods stayed below 5.2·10⁻¹³ at
both resolutions.

## Other checks

The two solvers used 576's time steps
and grids. For all 80 schedules the
energy and momentum balances after
the second switch held to 1.7·10⁻¹¹
or better in raw units. Maximum free
drifts over three more observations
were below 4.8·10⁻¹³ for C and
1.3·10⁻¹¹ for v. No answer changed
during that free flight. Blocking
the second contact left the receiver
in the vacuum, with zero energy and
momentum.

Across refinements the largest changes
were below 8.1·10⁻¹² for the readings
and 9.2·10⁻¹¹ for the controls. The
independent finer calculation agreed
with the stored readings to 1.7·10⁻¹²
and controls to 3.3·10⁻¹¹. Both
calibrated answers agreed throughout.
The continuum errors remain uncertified.

    python run.py 581
    python -B experiments/581-output/check.py --details
