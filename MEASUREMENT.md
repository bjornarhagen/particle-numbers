# What does the detector actually learn?

**A pattern can disappear in an average
and reappear in two groups in both models.**
We have to ask what determined the groups.
We also have to check whether a different
measurement would tell the models apart.

To follow the classical record through
a second interaction, start with
[what can match at a common release](#can-both-inputs-release-at-the-same-instant),
[what pushes the next wave](#can-the-detector-use-its-record)
and [how a third sign enters](#can-the-receiver-add-its-own-sign).
For trials with independent local
choices, see [the Bell comparison](#a-classical-score-above-two).

## A scan anyone can check

Imagine two paths leading to a pair of
outputs. Shift the phase on one path by
a full turn in 16 steps. If one output
goes from bright to dark and back, we
have interference. Visibility is the
difference between maximum and minimum
divided by their sum. Full contrast gives
one. A flat line gives zero.
We use the extrema of the reconstructed
sinusoid. Its brightest point can fall
between two of the 16 sampled phases.

The two simulations use this same scan.
[544](experiments/544-eraser/) predicts
the probability of one port, counting
every outcome. [545](experiments/545-detector/)
measures the share of total signal
brightness there. A continuous brightness
is a different observation from a single
binary event. We never convert a classical
intensity into a quantum probability to
claim a match.

| Question | Quantum path and detector | Classical coupled rings |
| --- | --- | --- |
| What evolves? | Complex amplitudes on the joint alternatives | Two fields and their velocities on each arm |
| How do they interact? | Opposite rotations of the detector on the two paths | Local forces from [04](experiments/04-core/) |
| How does the signal change? | The path populations stay equal while coherence can fall | Each arm can change its amplitude and phase |
| What if nobody reads the detector? | A record in another system can suppress the fringe | The fields still exert forces, even when we save no readings |
| Which arm was open in calibration? | Detector states can be identical, partly distinct or orthogonal | The second field can distinguish two different launches |
| What if both are open? | The pure input can produce an entangled joint state | Equal fields and equal detectors remain equal by symmetry |

There is no conversion factor between
the quantum angle and the coupling of
the classical waves. We vary each over
its own range.

## A record does not need a reader

In the quantum simulation, prepare each
path alone first. Ask how often the best
possible detector readout would guess
the path, with equal prior probabilities.
Then open both arms and scan the phase.

| Detector angle | Correct guess | Both-open visibility |
| ---: | ---: | ---: |
| 0° | 50% | 100% |
| 45° | 85.36% | 70.71% |
| 90° | 100% | 0% |

For this pure, balanced input the two
detector states have overlap cos θ. This
is the visibility. Twice the success
probability minus one is sin θ. Their
squares sum to one, a special case of
[Englert's duality bound](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.77.2154).

At 90° the output probability is one
half at every phase. This calculation
uses no detector readout. Move the record
into a fresh qubit and the original detector
is blank. The fringe stays flat. Undo the
interaction coherently instead, before
moving the record, and full visibility
returns.

## How the fringe comes back in groups

Read the detector in the basis that
distinguishes the paths. At 90° neither
group has fringes. Choose another basis
that mixes the two path records equally.
Each group now has full visibility. When
one group reaches a maximum the other
reaches a minimum. Their combined counts
are still flat. Both measurement orders
give the same joint probabilities.

This is the sense in which the experiment
is a quantum eraser. It needs access to
both sets of records to see the conditional
pattern. Changing how the detector is read
cannot send a message to the other side.
For an optical implementation with paths
marked at real slits see
[Walborn and colleagues](https://arxiv.org/abs/quant-ph/0106078).

## How a classical detector can fool us

The two classical rings each carry a
signal and a detector. With detectors of
equal strength, blocking one signal arm
leaves a detectable difference. At coupling
.375, even 12 time units after the forces
between fields stop, a noisy detector
distinguishes the two blocked-arm launches
with over 99.9% success under the stated
Gaussian model. Both arms open give the
detectors identical histories and the
fringe full visibility. Calibration
compares two different inputs. It does
not reveal a hidden route inside the
both-open run.

Now let one detector start stronger than
the other. Choose which one by a fair coin
before the waves interact. At coupling
1.375, six time units after switching off
the interaction, the two initial orders
give almost opposite fringe shifts.

| Runs kept | Share of runs | Visibility |
| --- | ---: | ---: |
| All | 100% | 2.83% |
| First initial order | 50% | 99.82% |
| Other initial order | 50% | 99.82% |
| Either group from an unrelated coin | 50% | 2.83% |

The interaction generated the shifts. The
sorting label was already present before
the interaction. We can read it afterward
from a conserved quantity. This control
shows why conditional fringes alone are
weak evidence for entanglement. A related
experimental comparison is
[Gogo, Snyder and Beck](https://people.reed.edu/~beckm/QM/qe/qe.pdf).

## A measurement that tells the states apart

[547](experiments/547-settings/) takes
the quantum example and deliberately
removes the coherence between two joint
alternatives. The result can be prepared
by choosing one of two product states
at random. It has no entanglement. Every
joint probability in the original
both-open scan still agrees, including
the eraser groups. This agreement covers
two detector settings and every scanned
phase. It excludes the separate one-arm
calibration.

A third setting, called Y, finds a
difference. But a *different* mixture
can reproduce that correlation too.
Use a single preparation and four pairs
of settings, without changing the mixture
to suit the question. Each side makes
one independent choice and gives one
outcome of +1 or −1. The simulation
sums over the exact product distribution
of the settings. Every run counts.

For any local classical model the source
and local randomness can be fixed before
asking what each side would report. For
each possible source, the combination

    A₀(B₀+B₁) + A₁(B₀−B₁)

equals either 2 or −2. Exactly one
bracket is zero. Averaging over the same
source distribution at every setting
keeps the result between −2 and 2. This
is the [CHSH test](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.23.880).

| Source or rule | Score |
| --- | ---: |
| Pure quantum pair at full marking | 2.8284 |
| Mixture after interaction | 1.4142 |
| Mixed detector before interaction | 1.4142 |
| Classical wave records with the specified local readers, pooled | 1.05 |
| Deliberate detection control, every trial | 2 |
| Same control, only pairs with both detections | 4 |

The last row is invalid as a Bell test.
Every setting pair keeps half its trials.
Which half survives depends on the settings,
so different correlations use different
source populations. Even checking the kept
fractions and individual outcome frequencies
would miss the problem. See
[Branciard on postselection](https://arxiv.org/abs/1010.1178).

The score 1.05 describes one choice of
classical readers. The limit 2 follows
from the assumptions above. A computer
can calculate the quantum probabilities
because it holds the entire joint state.
That calculation is not a pair of isolated
classical devices. For a physical test
with separated laboratories see
[Hensen and colleagues](https://arxiv.org/abs/1508.05949).

## Can a wave take the record away?

[551](experiments/551-packets/) replaces
the two rings with a moving signal and
a moving probe on one periodic line.
Launch them nine units on either side
of the center, heading toward one another.
The main runs let them interact throughout.
The probe passes the signal and moves on.

By time 20 more than 98% of the measured
probe intensity was on the left. More
than 94% of the squared signal disturbance
relative to an empty run was on the right.
The residual force was small but nonzero.
In a second test the coupling was explicitly
turned off at time 16. A difference from
the empty run was still measurable on the
left four time units later.

Here a record means that two prescribed
inputs give different complex wave profiles
in the detector region. Reading that
difference requires a reference and a
sufficiently sensitive instrument. It is
not an assertion about permanent memory.

**The record depends on what we change.**
Halving the probe amplitude from 1/32 to
1/64 at the same time 20 gave these ratios.

| Change in the incoming wave | How much smaller was the probe record? | How much smaller was the disturbance to the signal? |
| --- | ---: | ---: |
| A change of amplitude | 2.00 times | 4.00 times |
| A change of phase alone | 7.97 times | 3.99 times |

The detector force sees the signal's
squared amplitude. The freely traveling
phase pulse leaves that amplitude unchanged.
The probe has to disturb the signal before
the difference can return to it. The
disturbance costs two powers of probe
strength and the response one more. An
independent calculation of this third-order
response matched the weak probe record
within 2% at both late times.

There is also an exact blind spot.
Reverse every phase of the incoming
signal by complex conjugation, including
its velocity. The detector equation
sees exactly the same squared amplitudes.
The entire detector history is unchanged.
An arbitrarily accurate measurement of
that history cannot distinguish the two.

## Can a wave compute something it cannot see directly?

There is a way around the sign ambiguity
in 551. Give the incoming wave **two**
phase pulses moving toward one another.
Choose their signs independently. Can
the second wave tell whether they match?

[556](experiments/556-parity/) tests this
on the existing two-field equation.
Reversing both signs still leaves every
detector value unchanged. If both inputs
are independent fair signs, the detector
alone has no information about either
one on its own. But when the pulses
overlap, the force changing the amplitude
contains the product of their phase
gradients. This term changes sign when
only one input is reversed. The second
field can respond to that difference.

The first rule, calibrated on two launches,
missed two of 60 trials. We used that
whole grid to choose a new threshold.
[560](experiments/560-reference/) froze
it before changing pulse strengths,
relative timing and detector strength.
Compare the detector's final brightness
Q at a specified place and time with
its initial brightness P at launch.
Report matching signs if Q≤.57453 P.

All **112 new trials** passed at the
specified time and place. Half are
symmetry copies. With a common positive
gain the factor cancels, provided dark
offsets have been subtracted. A drifting
gain or an additive error need not cancel.

### What if the detector is slightly out of place?

Of the other 1,568 readings at displaced
times or positions, 104 gave the wrong
answer. We then checked whether any
single fixed threshold would work. Even
holding the launch parameters fixed,
the largest matching value exceeded the
smallest opposite value at 25 of 28
launch settings.

For example, take b=1/20, initial shift
−7/8 and both pulse amplitudes .63. Move
from the early left corner of the test
rectangle to the late right corner.

| Signs | Q/P at (−8.5, 19.875) | Q/P at (−8.25, 20.125) |
| --- | ---: | ---: |
| Matching | .5790074 | .5010226 |
| Opposite | .6237646 | .5597954 |

Both rows cross .57. If these inequalities
hold in the continuous wave, continuity
forces two different sign products to
give the same P,Q at possibly different
unknown offsets. No decoder of just those
two numbers could always work with those
uncertainties. This inference depends on
the numerical endpoint estimates. A
known position and time, or more of the
shape of the field, could resolve it.

### Did the recording vanish when the detector left?

Look at three neighboring intensities
L,M,R. In [564](experiments/564-curvature/)
we asked whether the middle is brighter
than the average of its neighbors by
enough to identify the sign product.
The test uses (2M−L−R)/M. A common
positive gain cancels.

With the coupling left on, it got all
1,440 readings right across a grid of
sensor positions and times. Stop the
interaction at time 16 and repeat the
same observations around time 20. It
now always reports opposite signs.
That gets 50% right. We had predicted
at least 90% at the central point.

[565](experiments/565-release/) tests a
different question on **32 new launches**.
Which side is brighter? It compares
(L−R)/M at a smaller spacing with a
threshold fixed before the test.

| Reading at time 20 | Interaction on | Released at time 16 |
| --- | ---: | ---: |
| Brightness of the middle relative to its neighbors | 32/32 | 16/32 |
| Difference between the sides | 8/32 | 32/32 |
| Match to a profile of 369 sites, excluding calibration and its copies | 28/28 | 28/28 |

The last row uses a separate pair of
reference profiles for each protocol.
Half the launches are exact symmetry
copies. The second rule dropped to
214/288 after including nearby times
and positions on the released wave.
Even the ordering of the two central
brightness readings changed sign three
times in a sweep of release times.

**A record can survive a failed readout.**
After release the full detector is a
wave and its velocity. Its equation is
reversible. Reversing the velocity and
evolving four more units returned the
released wave to its earlier state
with the velocity reversed. Both solvers
put the error below 2×10⁻¹⁰. With the
coupling still on, reversing the detector
alone gave an error above .39. Reversing
both waves restored the return.

This is a statement about the exact
isolated model and a finite numerical
test. It assumes access to the velocities
and no further damping or outside noise.
A picture of brightness does not supply
that information.

### How long can the released record last?

In [566](experiments/566-invariants/)
the released detector has its own
conserved energy and momentum. During
the interaction the other wave can
change both. A third quantity, the
detector's charge, stays constant even
then. Charge alone carries no sign
information for this preparation.

Divide energy and momentum by the
absolute charge. Use one launch of each
kind as reference, with release at time
16. Ask which reference point is closer.
Both measurements require the whole
detector field and its motion.

| Time when interaction stopped | Right answers using both quantities |
| ---: | ---: |
| 12 | 6/12 |
| 14 | 0/12 |
| 16 | 10/10 after excluding calibration |
| 18 | 12/12 |
| 20 | 10/12 |

These times are **when the interaction
ends**. Once it stops, reading the record
later makes no difference in the ideal
undamped model. The equations imply
conservation. We also checked at four
successive times after release.

At 14 every prediction was reversed.
If the release time is unknown, a
different threshold cannot simply repair
the problem. In the energy and momentum
plane, connect two matching points and
two opposite points. We found crossing
segments for each of the six tested sets
of launch parameters. A straight line
cannot separate the answers. This leaves
open a nonlinear reader on this finite
grid.

### Could two different sign products leave identical readings?

A [follow-up to 566](experiments/566-invariants/README.md#could-even-a-nonlinear-reader-fail)
varies the **release time continuously**.
The timing can differ between the two
possible histories. The reader sees
neither the timing nor the path taken
to get there. It receives only the
final energy and momentum per unit
of absolute charge. The charge itself
is the same in both histories.

The two curves appear to cross. A
matching pair released around 14.92334
and an opposite pair released around
13.30535 give nearly identical readings
at time 16. We used winding to test if
that apparent crossing persists between
samples. Walk once around a rectangle
of possible pairs of release times.
Subtract the two readings at every
step. The resulting arrow makes one
complete turn clockwise around zero.
If the readings could never agree, we
could shrink the rectangle to a point
without ever letting the arrow vanish.
A point cannot make a turn.

The first test in 566 gave a **conditional
result**. If the sampled vectors are
within .002 of their true values, a
proved bound on how much the curves can
bend forces an exact collision. Two
numerical solvers agree much more closely
than that, but shared errors remain
possible. Such a collision would defeat
any decoder of these two numbers alone.
It would still allow a reader of the
whole detector wave to succeed.

### Can we bound the numerical error?

[569](experiments/569-certificate/)
addresses the missing .002 bound for
the **two different release times**.
It builds approximate waves defined
between the grid points and checks how
much they miss the field equations.
An energy inequality limits how much
that mismatch can grow. A second
calculation expands the full polynomial
error using the same candidate data.

Even the larger budgets give vector
errors below .000355 and .000101 for
the two signs. That leaves enough room
for the bend between samples and keeps
the winding unchanged. Under the stated
arithmetic assumptions this gives a
computer-assisted existence proof.
It does not give uniqueness or exact
decimal coordinates.

This distinction matters because a
solver can agree with a second solver
while both miss the true solution.
[Error bounds for a different weakly
nonlinear wave problem](https://arxiv.org/abs/2001.10868)
illustrate why the method and equation
matter. Here the estimates use our
actual coupled fields and launch.

One extra bit can distinguish the two
histories. At time 12, before either
release, compare the detector intensity
at position −2 to .00083. Above means
matching and below means opposite.
The error bounds leave the readings
on different sides. This requires an
early measurement and a way to keep it.

### Can both inputs release at the same instant?

**Yes, for a different shared launch.**
Keep the two pulse positions, strengths,
clock and detector identical between
trials. Change only the sign of the
second pulse. Can the detector have
the very same energy, momentum and
charge at release?

In [568](experiments/568-shared/) we
started with all six settings from 566.
Each reading on its own could match.
But momentum matched first, then energy
matched .072 to .106 time units later.
[578](experiments/578-exclusion/) bounds
the distance between the two normalized
pairs above .00368 at every common release
between 14 and 16 in those six settings.
That rules out a simultaneous match on
those intervals under the arithmetic
assumptions. It leaves other launches open.

So we tried two adjustments in sequence.

1. [Increase detector strength](experiments/571-joint/).
   A prediction based on the first two
   strengths failed. The two times came
   closer, then moved apart again. They
   kept the same order at all 37 settings.
2. [Set detector strength to 11/96 and
   vary the first pulse](experiments/574-coincidence/).
   Both trials use the same new strength.
   This time the order reversed.

The numerical estimate is a common
release at **14.37337742** with first
pulse amplitude **.73354559**, second
amplitude .66 and pulse centers −9, +9.
At one solver's fitted pair the other
measured a distance of about 1.63·10⁻¹⁰
between the two normalized readings.
The decimal values are estimates.

[575](experiments/575-enclosure/) goes
further. Move round a small rectangle
of release times and first amplitudes.
The difference of the two readings
makes one counterclockwise turn around
zero. This time the calculation bounds
the wave error **between amplitudes**
as well as between times. The loop
stays more than .0000538 from zero.
The combined error bound is below
.0000073. This forces an exact match
somewhere inside, with the arithmetic
assumptions in the proof. It does not
locate a unique root.

### What can a single point tell us?

Throughout that same small rectangle,
the detector intensity at position −4
at release lies in two separate ranges.

| Original pulse signs | Detector intensity |
| --- | ---: |
| Matching | .0079807 to .0080768 |
| Opposite | .0090397 to .0090654 |

A comparison to **.0085** works even
at the exact match. Lower means matching.
If we already know this family of
launches and only want the product,
this is one extra bit. It is minimal
in the sense that zero extra bits
cannot resolve an exact tie. Making
that comparison still requires a
calibrated sensor in space and time.

The winding used here counts turns
of the difference of two *readings*
as the launch settings change. It is
a proof technique. It says nothing
about a new winding of either physical
wave around the ring.

### What if we only get to look later?

Return to the **different-time** example
of 569. Let either product release at
any time from 12.875 to 15.5. Wait until
16 to inspect the isolated detector.
[573](experiments/573-centroid/) asks
where its energy is. The energy center
moves at momentum divided by energy.
This lets us remove its travel since a
known clock origin. The resulting
weighted moment K stays constant after
release while the wave stays away from
the periodic boundary.

K alone can also give identical answers.
But [579](experiments/579-moment/) shows
that one fixed comparison of K suffices
as a supplement to the energy and momentum
per unit of absolute charge. Use the two
readings to discard incompatible signs.
Only when both signs remain possible,
report matching for K above 20.74517.

With both readings rounded to the same
number of fractional bits, **12 suffice
and 11 fail**. The lower bound allows
any decoder of those codes and one bit
from a common threshold on K. It uses
pairs that require incompatible threshold
locations. It does not cover changing
the threshold after seeing the codes.
The 12-bit result uses nearest rounding
with ties upward. Allow arbitrary errors
as large as half a rounding step instead,
and this threshold needs 13 fractional
bits of accuracy.

These counts exclude the integer part,
the cost of computing K with a known
origin, the table of possible readings
and the lookup itself. The bit solves
a particular ambiguity. It cannot
reconstruct the original waves.

### Can the choice of origin save a lookup?

Surprisingly, yes on this same family.
Keep the clock and position calibrated.
Change the reference position from 0
to 3 and the reference time from 0 to
9.68. This changes the moment to

    F = K − 3A + 9.68B,

where A is energy and B is signed
momentum, each divided by absolute
charge. Now **F above −6.6026** means
matching. This one comparison covers
the entire release interval, with a
margin above .00215 after allowing
for errors in the calculation. We
chose the origins after inspecting
sparse samples. The [follow-up
calculation](experiments/579-moment/)
checks all times for that same launch.

This works because the spatial reading
and the other two readings vary together.
Their combination cancels much of the
effect of changing the release time.
We form the combination **before**
rounding. The 12-bit limit above applies
when the reader receives only the rounded
pair and a bit about the original K.
A single comparison on F still needs
the precise weighted field measurement.

### Can we change the launch too?

[580](experiments/580-origins/) varied
the strength of the detector and the
first pulses. The comparison got
255 of 264 readings right. In all 132
pairs the matching score was larger.
That helps when we can compare both
answers at the same launch and time.
With one unknown input the decision
needs a reference.

There is a specific obstacle. Three
matching readings and two opposite
readings have the **same weighted
average** in A, B and K. We use
positive weights summing to one
within each group. Any weighted sum
of the three coordinates gives the
same average on those two groups.
It cannot send one whole group above
a threshold and the other below.
This calculation is exact on the
recorded numbers and tolerates changes
up to .000021 in each coordinate.
The two wave solvers agreed more
closely. We have no rigorous error
bound for those 264 readings.

This leaves out a measurement that
we used earlier. Absolute charge tells
us the detector strength. Dividing
by it and then forgetting it removes
a possible calibration signal.

[583](experiments/583-offset/) put that
signal back. We fitted a new combination
of A, B and K to 580's data with a cutoff
for each of two charge values. Draw a
straight line between the cutoffs as
a function of absolute charge. Freeze
the rule, then test at five new detector
strengths, three between the old
strengths and two outside them.

On the original pulse settings the
rule got all **5,070** of those answers
right. With a fixed midpoint cutoff
it missed 118. Many observations
share a wave trajectory. These are
counts on a grid.

Changing a phase amplitude by .01
produced errors. Moving a pulse by
.125 could even reverse which sign
gave the larger score. Knowing
detector strength does not tell us
the pulse preparation.

### Can the detector use its record?

Yes, in these classical simulations.
[567](experiments/567-relay/) gives
the original pulses two independent
phase signs. A third wave travels
with them. Its launch is identical
in every sign comparison. Remove
both old pulses, let the detector
fly on its own, then couple it to a
fresh wave C. Nothing measures the
detector or chooses the next operation
from its state.

C starts at rest with value 1.
Its initial acceleration is −2|v|²
where v is the arriving detector.
Two different detector intensities
push C differently. This explains how
C can react even though the equations
never name the input signs. We also
checked a stricter requirement. Did
C still differ **after** the detector
was gone?

It did on every paired test. Resetting
the detector to a copy that had flown
without the pulses removed the sign
dependence. Blocking its contact with
C left C blank. Reversing both original
signs preserved the response. Retaining
the old pulses in a disconnected field
during the flight made no difference.

A reader calibrated with a four-unit
flight got 28/28 other launches right
at that delay. Use a two- or six-unit
flight and it got 16/32 each time.
These counts include symmetry copies.
The differences between waves persisted
even where this reader failed.

### Can another wave see through the tie?

For [575's exact common release](experiments/575-enclosure/)
we can bound a short response. Replace
the original signal by a fresh C. The
detector keeps its position and velocity
fields. Couple it to C for 1/65,536 of
a time unit, then release C. Allow a
free flight before contact and another
after it. Their combined duration can
be as long as the contact itself.

One velocity measurement of **C alone**
near position −4 then distinguishes
the products. In this short interval
the detector intensity can change
only a little. The new wave's velocity
records the resulting push. The proof
uses the wave equation to bound that
change and includes a small position
error. Its guaranteed raw velocity
margin is only about 3.6·10⁻⁹. This
is a result about the equations with
ideal switches and a sensitive reader.

[576](experiments/576-receiver/) instead
lets the detector fly until 20 and
couples for two whole units. In this
simulation we use the rounded fitted
pair from 574. Read C alone at 24,
after removing the detector at 22.
At position −10.625 the two intensities
are 1.018434 and 1.019696. Read sooner
or later and both can lie on one side
of the same threshold. Across 25 timing
choices the full profiles still differed.
The short proof gives no error guarantee
for this longer flight.

### Can we wait to read the receiver?

C has its **own** energy and momentum.
Both stay constant after separation.
[581](experiments/581-output/) used
the rounded match of 574 with contact
starting at 20 and lasting two units.

| Signs | Receiver energy | Receiver momentum | Work when switching off |
| --- | ---: | ---: | ---: |
| Matching | .000505711 | −.000051025 | .000453462 |
| Opposite | .000533044 | −.000058670 | .000474945 |

We checked both totals again one, two
and three units later. The decisions
held. When we blocked the interaction,
both readings stayed zero. Start the
contact at a different time, though,
and the same energy cutoff got just 4
of 8 other trials right at this duration.
Conservation removes the need to time
the **readout**. We still have to
time the **contact**.

### Why can energy show up again?

Take the detector intensity I=|v|² at
release. Over a very short contact of
length h, the acceleration −2I leaves
C with velocity close to −2hI. Kinetic
energy depends on velocity squared.
The leading energy of C is therefore

    2h² X,   where X = ∫ I² ds.

The free detector's energy includes
a term proportional to X. Other terms
depend on derivatives and on I. Two
waves can agree on the total and
apportion it differently. Throughout
575's rectangle matching signs give
X above .000194 and opposite signs
give X below .000183.

[582](experiments/582-quartic/) uses
575's arithmetic assumptions and
includes the exact collision. Let the
detector fly alone for up to 1/4096
time units. Couple it to C for 1/4096.
The energy of C is then higher for
matching signs by **more than
4.26 × 10⁻¹³**. The guarantee lasts
as long as C evolves in the isolated
undamped model. The gap is tiny and
the measurement covers the whole ring.

The coupling stores energy too.
Turning it off changes the energy by
an amount that depends on the fields
at that instant. Even with identical
switch times, this work also approaches
2h² X to leading order. In that limit
the switch supplies the leading energy
of the record. The incoming wave
determines how much gets written.

This uses the usual convention for
[work done by changing an external
parameter](https://sites.ifi.unicamp.br/mbonanca/files/2016/02/Jarzynski2004.pdf#page=6).
Here we compute the jump directly
from the interaction term. We use
no thermal or equilibrium hypothesis.

### What changes during free flight?

[584](experiments/584-delay/) followed
the rounded estimate from 574. The
two carriers kept the same totals to
numerical accuracy. But their intensity
profiles spread differently. At first
X was larger for matching signs. By
time 18 it was larger for opposite
signs. We found this reversal near
**15.24254**.

Use a fresh C at a time of our choice.
The contact has a duration, so it
samples a changing intensity. Which
instant does its energy reflect?
The short-time expansion predicts
the **middle of the contact** to
first order. If the contact lasts
1/8, we expect to start about 1/16
before 15.24254 for a tie. That gives
15.18004. The estimated tie was at
15.18034. A different coefficient
controls momentum. Its two reversals
were away from this one.

A second test kept the longer contact
of 581. The combination of energy
and momentum chosen on its five
contact times got 24/24 new answers
right when the duration stayed at
two. Changing that duration by just
1/64 reduced the score to 11/16.

### Can the fresh wave's energy tie too?

**Yes.** [585](experiments/585-reversal/)
returns to an exact incoming match.
It finds a smaller rectangle around
574's estimate, repeats the winding
test and bounds the subsequent free
flight from every launch in that box.
The result uses the same arithmetic
assumptions as the original proof.
There is no need to assume a unique
incoming match.

Fix one such launch. The detector
carries identical energy, momentum
and charge in the two trials during
the entire free flight. At each time
T below, consider a new trial with
a fresh C. Start contact at T and
keep it for 1/65,536 time units.

| Start time T | Which input leaves C with more energy? |
| ---: | --- |
| 14.375 | Matching signs |
| 15.21875 | Matching signs |
| 15.265625 | Opposite signs |
| 18 | Opposite signs |

The energy changes continuously as
we change the start time. Therefore
some start time **between 15.21875
and 15.265625** gives exactly equal
receiver energies. There is also a
tie in X and one in switch work in
that interval. The three times may
differ. The two grid times where
the bounds overlap are inconclusive.

This is a limit on a particular
measurement. Free flight is reversible.
The two detector states were different
at release and cannot become the same
full state at a later common time.
The energy of C can lose the distinction
even while those states stay different.

### What happens just after the tie?

[586](experiments/586-changes/) tests
the same carrier with a second fresh
receiver. Delaying the start of contact
by 1/8 decreases the energy for matching
signs and increases it for opposite signs
throughout a tested block around the tie.
The proof allows the first receiver to
disturb the carrier before the second
one touches it.

[589](experiments/589-slope/) proves
the ordering in this example. As we
vary the contact start, work ties first,
then energy, then X. At the energy tie
the slopes have opposite signs. The
[identity guide](IDENTITY.md) follows
this result into autonomous comparisons,
feedback and limits on what any
intensity receiver can learn.

### Can the waves do this without switches?

[570](experiments/570-corridor/) adds
a third field to the model. It uses two
fixed interaction regions separated by
a gap six units wide. All three fields
stay present. The first pulses interact
with the detector in one region. Only
the detector can carry their influence
to C in the other. There is no timed
change to the equations and no direct
coupling from the first pulses to C.

The detector is an extended wave. Some
of it still overlaps the first region
when another part reaches the second.
The gap separates **where** the two
interactions can occur. The switched
experiment gives the cleaner test of
memory after complete removal of the
original pulses.

C responded after the travel delay.
Removing either coupling or starting
with no detector eliminated the effect
of the signs. Our proposed readout,
the left fraction of an integrated
response, got only 12/28 held-out
launches right. Its ordering reversed
when the first pulse moved.

There is precedent for computing with
[collisions of optical solitons](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.58.6752)
in a different system of equations.
For a reusable logic circuit one would
also want signals that can drive later
stages, tolerate errors and recover
standard levels. See [Miller's discussion
of optical logic](https://ee.stanford.edu/~dabm/199.pdf#page=6).
The tests here establish transfer in
a model. They do not demonstrate such
a circuit, a laboratory device or a
quantum measurement.

### What survived new launches?

After seeing 570's results we chose
two simpler tests. One measures C at a
single point. The other adds squared
intensity changes over a region and a
time window. We fixed the rules before
[577's new tests](experiments/577-threshold/).
Both got 52/52 new launches right at
the specified timing and scale. Move
the point reading earlier or later by
a quarter unit and it got 26/52.
End the accumulation one unit early
and it also got 26/52.

### Can the receiver add its own sign?

In [572](experiments/572-parity/) C
itself starts with a signed moving
phase pulse. Read the imaginary part
of its outgoing field against a fixed
reference. Take a weighted sum at 129
positions and keep its sign. The aim
is to recover the product of **all
three** input signs with this one
comparison. The reader uses calibration
examples and no intermediate decisions.

The signed reading got 28/28 held-out
launches right. An error of one degree
in the phase reference reduced this to
14/28. Removing the expected background
in both phase components restored
28/28 on those tests. Moving the incoming
receiver by .125 gave both rules only
8/16. The large free pulse then leaked
through the weights and overwhelmed the
small effect being measured.

For intensity there is an exact limit.
Flipping just the third sign conjugates
C and leaves both other fields
unchanged. The entire intensity history
is identical. If the third sign is fair
and independent, even unlimited computing
power applied to those intensities
cannot beat a coin toss on the product.

## Can the effect appear in one deterministic launch?

Yes. [553](experiments/553-coherent/) uses
identical incoming signals in both arms.
Give their detector fields smooth strength
profiles that differ by half a lap.
There is no random choice of preparation.
Measure the total brightness over the
whole ring as we scan the relative phase.

At radius 24 and time 7.625, the full
output had **1.03% visibility**. Three
ways of using the very same fields give
different answers.

| How to group the light | Visibility in each group |
| --- | ---: |
| Weight the entire signal with one detector average | 1.03% |
| Weight each site by the relative detector intensities there | 54.71% |
| Separate the even and odd modes of the signal | 100% |

Why does the last method work? The
interaction makes the signal vary from
place to place. But the two arms remain
half a lap apart by symmetry. At every
even number of turns the two signal
components agree. At every odd number
they are opposites. These two parts give
opposite fringes. Each accounts for
about half the brightness at this time.

This is a precise match to a restricted
set of quantum measurements. Set cos θ
in 544 equal to the signed overlap C of
the two signal profiles. For C between
zero and one the quantum port and eraser
probabilities match the four normalized
classical intensities at every phase.
The detector interaction moved brightness
between spatial modes. The agreement
of the formulas follows from the geometry
of those modes.

The full recovery uses a coherent
operation on the **signal**. The partial
recovery uses both fields at corresponding
sites. Neither gives two separated
observers a binary outcome each. For
background on such wave representations,
see [Spreeuw](https://arxiv.org/abs/quant-ph/0009066)
and [Paneru and colleagues](https://arxiv.org/abs/1911.02201).

## A classical score above two

It is possible to get a surprisingly
large number from the fields of 553.
[557](experiments/557-ports/) puts two
filters on the **same signal**. One
mixes its arms. The other mixes sites
half a lap apart. Each filter has two
settings. In each setting pair we read
all four output powers. Give the two
ports of each filter signs and average
their product, weighted by power.

Combine those four averages as in the
CHSH test above. The score exceeded
two at **264 of 450** sampled radius and
time combinations. It reached 2.544.
Both numerical solvers put the same
samples above two. There was no discarded
power. Either filter's individual output
totals were independent of the other's
setting.

Now keep the individual totals but
remove the joint power readout. In one
control each side gives a sign using
its own random draw. In another they
use a shared draw made before the
settings are chosen. At radius 24
and time 7.625 we get

| Information available | Score |
| --- | ---: |
| Four powers from both filters together | 2.37566 |
| Individual totals and independent draws | 0.00015 |
| Individual totals and one shared draw | 1.99395 |

No change of a local response rule can
break two under the earlier assumptions.
The four powers contain information that
the separate totals leave out. A large
value of the same expression can indicate
that the arm and the shape of one beam
cannot be described independently. See
[the spin and spatial modes of a classical laser beam](https://arxiv.org/abs/0911.2440).

### How much could a calibrated filter imitate?

Here is an analytical follow-up. Suppose
we know the **complex shapes** of the
even and odd parts at this instant.
We can build filters specifically for
those two shapes. Change arm coordinates
to the sum and difference. In these
coordinates there are only two nonzero
entries in the normalized field when
both modes are populated.

| Arm | Even shape | Odd shape |
| --- | ---: | ---: |
| Sum | √((1+C)/2) | 0 |
| Difference | 0 | √((1−C)/2) |

The two entries are exactly the two
coefficients of a balanced quantum
path with detector overlap C, expressed
in suitable bases. For any independent
two-mode rotations followed by four
**joint** power readings, the normalized
powers therefore equal the corresponding
Born probabilities. This identity
requires coherent access to both arms
and spatial profiles. It makes no
prediction of binary clicks.

Put r=√(1−C²). In each two-mode basis,
Z compares the original intensities.
X compares intensities of the sum and
difference. Y adds a quarter turn of
phase before the X comparison. Using
the table, the matrix of sign products
weighted by power in X,Y,Z order is

    T = diag(r,−r,1).

Write each setting as a real unit vector
in these three axes. This is possible
because a two-port difference after a
unitary rotation is a traceless Hermitian
matrix with eigenvalues ±1. Expanding
in X,Y,Z gives a unit vector. The
correlation is aᵀTb. The two directions
b₀+b₁ and b₀−b₁ are perpendicular.
Write them as 2 cos α u and 2 sin α v
for perpendicular unit vectors u,v.
The absolute score is at most

    2 (cos α ‖Tu‖ + sin α ‖Tv‖)
      ≤ 2 √(‖Tu‖²+‖Tv‖²)
      ≤ 2 √(1+r²),

taking α between zero and π/2. The last
step uses u_z²+v_z²≤1. Choose the arm
settings Z,X and the shape settings
(Z±rX)/√(1+r²) to reach this value.
This is the two-mode case of the
[Horodecki criterion](https://www.osti.gov/etdeweb/biblio/76789).

The attainable score is **2√(2−C²)**.
At the same instant the calibrated
prediction is 2.82835. It falls to two
when one mode carries all the power.
This is an upper limit for the stated
readout, distinct from 557's fixed
filters. Calibrating anew for a different
wave costs information about that wave.

## Can a record hide in the correlations?

Take the quantum path of 544. Make eight
weak records of the path, each on a
fresh detector. Choose overlap .8 per
record. [561](experiments/561-records/)
propagates the full joint state.

The fringe falls to .8⁸, about **16.8%**.
One detector by itself gives an 80%
chance of guessing which single path
was used in calibration. Reading all
eight optimally gives about 99.3%.

Now process **only the detectors**.
Concentrate the difference onto one
qubit, then copy its basis value to
the seven blank qubits using controlled
flips. The two possible records have
the form

    c |00000000⟩ + s |11111111⟩
    c |00000000⟩ − s |11111111⟩.

Their only difference is the relative
sign. Omit any one detector and that
sign is invisible. Seven together give
only 50% success. All eight still give
99.3%. The original fringe stays at
16.8% throughout. This illustrates why
[the distribution of records](https://arxiv.org/abs/quant-ph/0408147)
matters as well as their total strength.

One detector can now reveal a useful
**phase correction** even though it says
nothing about the path. If it reads one
in the displayed basis, reverse the
phase in one arm. If it reads zero, do
nothing. This restores unit visibility.
The correction needs a message to the
interferometer.

There is a trap in using the fringe as
a test of reversal. Make the original
marking perfect and insert one unread
basis measurement after the copying.
Then run all gates backward. With an
even number of detectors the fringe
returns perfectly. With an odd number
it stays flat. The extra measurement
acts like a coin flip that may swap
the path records. In that branch the
phase changes sign once per detector
under the inverse gates. In **both**
cases the probability of returning to
the entire initial state is only 1/2.

## Two readers can have all the parts and still be stuck

In [563](experiments/563-access/) a
quantum detector has two readable parts
and a hidden part. Prepare two entangled
pairs. Each reader gets one member of a
pair. The other members stay hidden.
On one path only, exchange the two
readable systems and add a quarter turn
of phase. Each system has four levels.

Allow the readers to send instructions
to change the path phase **before** the
two paths meet. Keep every outcome.

| Access to the readable systems | Best visibility in this example |
| --- | ---: |
| No reading | 25% |
| Separate measurements with classical communication | 25% |
| One joint test | 100% |
| The same joint test with a 10% chance of reporting the wrong sign | 80% |
| Any joint test after an extra unread copy of one basis value into the hidden part | 25% |

Here separate readers may communicate
classically. They cannot share an extra
entangled pair or exchange quantum states.

The joint test asks a one-bit question.
Does the measured component keep its
sign or change sign when we exchange
the two systems? Each answer tells us
which phase to undo. The general proof
bounds **all** separate measurements in
the stated class, including adaptive
ones, by using the fact that the
expectation of exchange on a product
state is a squared overlap and cannot
be negative.

The extra copy has exactly the same
distribution for either path. But when
combined with the hidden partners it
reveals path information. That is
enough to limit what the readers can
recover. No one has to inspect it.
The unsorted fringe before correction
is 25% throughout.

The example uses quantum gates. Even
here the path and the two readable
systems taken together admit a mixture
of product states across that split.
The advantage concerns the ability to
measure the two detector parts jointly.
See [limited-access quantum erasure](https://arxiv.org/abs/1410.2313)
and [hiding data in joint states](https://arxiv.org/abs/quant-ph/0203004).
