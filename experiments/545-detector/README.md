# 545 · A second wave as a detector

**One wave can leave a readable record in
another and push back on it.** With matched
detectors we could reliably tell which arm
had been blocked in separate calibration
runs. When both arms were open, the
classical signal had full fringe visibility
at every coupling tested.

The second control went the other way.
Varying the initial detector strengths
from run to run nearly wiped out the
average fringe. Sorting by the original
strengths brought it back. Both effects
follow from classical dynamics.

## What the fields do

The signal u and detector v on each path
obey [04's two-field equations](../04-core/)
with damping set to zero. Each is a single
turn on a unit ring. The squared lengths
are spatially constant, so the nonlinear
forces keep the same spatial harmonic.
Use the exact two-complex-coordinate
reduction in the [plan](PLAN.md).

The arms are independent until we combine
the signals at readout. The ring fields
couple locally during eight time units.
Their subsequent separation is modeled by
switching off the coupling. This leaves
four independently evolving fields. It
does not demonstrate freely separating
localized particles.

The force on the signal includes −g|v|²u.
The force on the detector includes
g(1−|u|²)v. Thus blocking the signal can
change even the initial detector
acceleration, and a detector with a
larger seed changes the signal's phase
advance. If v and its velocity both start
at zero, the detector stays silent.

## Matched detectors

With both arms open and matched seeds,
the initial conditions agree on the two
rings. Uniqueness of the equations gives
u_A=u_B and v_A=v_B at all times. The
signal charge Im(conj(u)u′)=1 prevents
both signal amplitudes from vanishing.
The sum output then has intensity

    I+ = |u_A|²(1+cos φ).

The entire signal can change relative to
free rotation while the contrast stays
exactly one. No arm label distinguishes
the two detector components on this run.

In separate runs we either blocked one
arm or put the full initial signal power
into one arm. For equal prior odds, the
closest of the two detector reference
vectors maximizes success with independent
equal Gaussian noise on the measured
components. Projection along their
difference gives a distance L/2 from each
mean to the decision boundary. With noise
standard deviation .04 the score is

    D = 2 P(correct)−1 = erf(L/(.08√2)).

With a hard bound .04 on the entire error
vector, the reference balls are disjoint
exactly when L>.08. These are two different
error models. All tests use the two
components of v at a fixed site on each
ring. They assume a phase reference.

| g | Time after switch | Block D | Reroute D | Both-open change from free rotation | Visibility |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 | 0 | 1 |
| .015625 | 0 | .126783 | .204370 | .004927 | 1 |
| .125 | 0 | .795982 | .960614 | .039389 | 1 |
| .375 | 0 | .999803 | 1.000000 | .117960 | 1 |
| .375 | 12 | .999426 | 1.000000 | .124038 | 1 |

A Gaussian score printed as 1 is rounded.
At .375 the block and reroute distances
were .297806 and .475919 at switch-off,
then .275472 and .448012 twelve time units
later. Both support error-free decisions
under the hard bound at the two times.
All fourteen tested strengths from .375
through 2 passed the [joint prediction](PLAN.md#predictions)
at both times. For the weaker partial
response test 0<D<.9 there were 16 block
and 12 reroute successes in the 80
[matched cases](tests.csv).

This is a difference from [544](../544-eraser/).
There the two detector states label the
alternatives within the joint quantum
amplitude. Here both signal fields are
present on an open two-arm run. The
single-arm calibration measures different
initial preparations. Applying the quantum
inequality to this classical D would
conflate those experiments.

## A classical effect that looks like an eraser

Start the two detector seeds at .10 and
.60 and swap them with probability 1/2
independently of the phase setting. No
random phase is applied to the signal.
Use both classical intensities at all 16
phases, then compare their full sinusoid
with the formula

    C = 2 conj(u_A) u_B / (|u_A|²+|u_B|²),
    (I+−I−)/(I++I−) = Re(C exp(iφ)).

Swapping the seeds conjugates C and
preserves the total brightness. The
separate visibilities are |C|. Their
unsorted visibility is |Re C|. A large
imaginary part can vanish in the average.

For example at g=1.375, six time units
after switch-off we got

    C = .028261 + .997794 i.

The two groups each had visibility
**.998194**. The average had visibility
**.028261**. At eight of the 80 swapped
settings we found the predicted group
contrast above .9 and pooled contrast
below .15.

The detector charge on arm A identifies
the seed order. It is b²√(2+16b²) at
launch and stays constant because the
force is radial. We use an ideal charge
readout for this extra label, including
in the swapped calibration. It requires
the detector's velocity too. The label
exists before interaction and is independent
of which arm is blocked. Sorting instead
on an independent fair coin gives the
unsorted fringe in each group. Every
group is kept and recombined in the checks.

This is ordinary cancellation between
shifted fringes. The late choice to read
a record cannot alter an earlier intensity.
The distinction between overlapping
fringes and a path record is also important
in the optical comparisons of [Gogo, Snyder
and Beck](https://people.reed.edu/~beckm/QM/qe/qe.pdf).
Our classical rings have no photon model.

## Numerical checks

The [driver](detector.py) uses fourth-order
Runge–Kutta on the complex coordinates
and velocities. The [checker](check.py)
solves the radial equations with conserved
charges and integrates the angles. It
extrapolates the modified midpoint method
with 2, 4, 6 and 8 substeps per interval.
At zero charge in this setup the field and
velocity start at zero and remain there.

| Method | Steps per unit | Largest change on refinement | Largest charge or energy error at either resolution |
| --- | ---: | ---: | ---: |
| Cartesian | 384, 768 | 6.25·10⁻¹⁰ or less | 9.96·10⁻¹¹ or less |
| Polar | 16, 32 | 4.59·10⁻⁹ or less | 3.02·10⁻⁹ or less |

The charges are constant by construction
in the polar calculation. Energy includes
work by the external switch. At fixed
field values turning on g adds energy
g(|u|²−1)|v|²/2 per unit length, and
turning it off subtracts that expression
evaluated at time 8. We measure classical
brightness separately as the squared
field amplitude at each port.

The two calculations agreed on all 240
rows to the last saved unit. All 80
zero-seed [controls](controls.csv) stayed
silent, and at zero coupling the path
response vanished in all three preparations.
See the [table key](PLAN.md#output-and-checks)
for scales and readout costs. Agreement
of two numerical methods at sampled times
gives no infinite-time error bound.

    python run.py 545
    python -B experiments/545-detector/check.py --details
