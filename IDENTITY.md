# When do two waves count as the same particle?

**It depends on how another wave can touch them.**
In the original interaction the other wave feels the size of the
carrier at each point. It cannot tell if we rotate the whole
carrier by one common angle or reflect it. In the ideal experiment
below we can prove that these are the only ambiguities. The proof
needs a family of preparations and exact measurements.

This is also a story about counting. In a different experiment two
rhythms run together. At successive peaks of the first, the second
points in a different direction. Reading that direction once can
identify which of 512 peaks we are at. The state carries the
information. We supplied the rule that maps a direction to an integer.

Both examples are classical. The models, measurements and costs
differ. The [experiment index](EXPERIMENTS.md#when-do-two-waves-count-as-the-same-particle)
links to individual plans, checks and data.

| Start with a question | Where to look |
| --- | --- |
| Do two readings help? | [The energy tie](#a-tie-depends-on-what-we-measure) |
| What stays hidden even in an ideal experiment? | [The complete label](#what-can-a-receiver-ever-learn) and [the waiting time](#why-a-quarter-lap) |
| Can changing the instrument reveal a hidden motion? | [The blind receiver](#can-one-instrument-be-blind-forever) |
| Can a signal return to its source? | [A chain and a feedback loop](#what-moves-down-a-chain) |
| Can a blank keep a new answer forever? | [The limits of permanent memory](#can-a-blank-output-become-a-permanent-answer) |
| Can motion label a number? | [The two rhythms](#when-can-an-oscillation-count) |
| Can a wave acquire a reference? | [An unfamiliar signal, timing limits and an exact return](CALIBRATION.md) |
| Can an interaction calculate a result? | [Votes and sign products](#can-waves-compute-without-reading-a-bit-between-stages) |
| Do similar limits apply in quantum mechanics? | [Phase references](#what-changes-when-we-supply-a-reference) |

## A tie depends on what we measure

Start with [the collision in 585](experiments/585-reversal/).
Two initial pulses can have matching or opposite signs.
After they interact with a detector wave, the detector can leave
at the **same time** with the same energy, momentum and charge
in both cases. Call that outgoing wave the carrier. We can let
it travel and then couple it briefly to a fresh wave C.

At a particular start time T even the energy deposited in C
is the same. What if we start a little later?

* [586](experiments/586-changes/) rebuilt all 233 bounds.
  In 21 consecutive comparisons a delay of 1/8 made the receiver
  energy **fall for matching signs and rise for opposite signs**.
  We also found delays elsewhere with the opposite ordering.
* [589](experiments/589-slope/) extends the result to every real
  start from 15.078125 through 15.390625. Within the smaller
  crossing interval, the work of disconnecting C ties first,
  then C's energy, then the incoming fourth moment, a measure of
  how concentrated the carrier is. Each tie occurs once there.
  The slopes of C's energy at its tie have opposite signs.
* These are local computer-assisted bounds under the
  [arithmetic assumptions of 569](experiments/569-certificate/README.md#what-the-computation-assumes).
  They concern how a response changes with the **start of contact**.
  Once C has left, waiting longer to measure the same conserved
  energy cannot give that slope.

There is more information in longer sequences. In 586 we also
tested how the changes themselves change. Four starts separated
the signs using a second difference at spacing 11/64. At another
spacing, 1/2, even a sixth difference had opposite signs for eight
starts. That took seven readings over three time units. If each
reading has an unknown bounded error, forming the sixth difference
can multiply the error by 64. These comparisons across different
times do not establish what a second or sixth derivative does
at the exact tie.

We can use **one carrier and two fresh receivers**. We bounded
the disturbance of the first contact before predicting the second.
At duration 1/65536 the sufficient error allowance per energy
reading is just 2.28 × 10⁻¹⁷ in model units. A normalized graph can
make this tiny difference look easy to measure.

[594](experiments/594-clockwork/) adds a moving clock that supplies
the work of both contacts. Even an initial speed error of 1/32
leaves the correct comparison with equal windows. A second window
10% narrower gives the same answer for both inputs. The mechanism
needs matched windows, access to whole-ring energies and a pointer
prepared on a momentum scale of 10⁻¹⁸. A second design lets
two clocks compare by recoil. The proof assumes identical
initial positions and speeds and allows another 10¹⁷ time
units for their positions to separate. Both devices run
without instructions after launch. We added them to the equations.

## What can a receiver ever learn?

At each position on a ring of circumference 96, imagine the
complex carrier v as an arrow in a plane. A state gives the arrows
and their velocities. The original receiver C responds to the
squared lengths of these arrows. We observe C's own squared length.
Both waves travel at front speed one and affect each other locally.

| What agrees? | What can still differ? |
| --- | --- |
| Three conserved numbers | Which pulses wrote the record and how a later wave responds |
| The energy of a fresh receiver | The effect of delaying its launch |
| Every local intensity derivative at an instant | The relative directions of separated smooth pulses |
| Every intensity response for every allowed profile | A single common rotation or reflection of the arrows and velocities |
| The entire mathematical state | No future deterministic response, given identical surroundings |

For the fourth row we fix the spatial origin, units and clocks.
We can prepare the same smooth carrier again. The receiver starts
at rest with a positive, arbitrarily shaped real profile. We can
vary its amplitude and record its intensity over the whole ring.
No change of coupling is required. This tests what can be
distinguished **in principle**. A single unknown sample cannot
in general supply this collection of trials.

A complete label for a state in this test is the collection of
**dot products** between every pair of arrows and velocities, even
at different sites. This collection is called a Gram kernel. It
keeps all relative directions. Equal kernels imply that a single
rotation or reflection aligns the two states. Conversely, the
experiments below distinguish any two different kernels.

This label is minimal in one precise sense. Combining any two
different labels would lose a possible prediction. The table
itself is redundant. We can store two vector functions in a
common frame. For the two fixed pulse shapes in
[588](experiments/588-identity/) just the cosine of one angle
suffices. The general smooth state has no such fixed list of
ordinary finite-precision numbers.

## Why a quarter lap?

Start two tiny disturbances at opposite points. A signal from one
can reach the other after 48 time units. But the two signals can
**meet halfway** after 24. Before then, if the disturbances are
narrow enough, every point sees at most one. Flipping its sign
locally changes no intensity. This gives a lower bound for every
receiver in this local model.

There is a matching upper bound. Turn the initial receiver
amplitude down to ε and compare exact intensity movies across
trials. The first contributions scale as ε², ε⁴ and ε⁶.
These powers refer to the strength of the receiver. Time
derivatives answer a separate question.

| What we retain from the movie | Time sufficient in the worst case | What the interaction reveals |
| --- | ---: | --- |
| ε² alone | No finite time | Background intensity. Opposite rotations can agree forever. |
| ε² and ε⁴ | 48 | How a small disturbance projects onto the carrier where it arrives |
| ε², ε⁴ and ε⁶ | 24 | How two disturbances compare when they first meet |

The upper bounds took three steps.

1. [595](experiments/595-kernel/) shows how to synthesize the
   effect of a local test from a collection of initial profiles.
   A disturbance keeps its direction at its leading edge. The
   fourth-order response there gives a dot product. Two phase
   twists moving apart can keep their relative orientation hidden
   from these first two orders for almost half a lap.
2. [597](experiments/597-horizon/) uses two independent components
   of the receiver to create two disturbances in the carrier.
   The squared length of their sum contains their dot product.
   This contribution to receiver intensity appears at order six.
3. [599](experiments/599-fronts/) recovers the same information
   using **only a real receiver at rest**. In one set of trials
   we squeeze a profile near one end of an interval. The square
   has a finite effect as the overlap with a smooth profile tends
   to zero. This gives an integral along one leading edge. The
   wave equation and the family of such integrals determine the
   missing point values, even where the carrier vanishes.

All three statements concern exact data. The real-profile proof
first extracts amplitude coefficients for a fixed shape, then
narrows the shape. Narrowing at fixed amplitude can cost
unbounded gradient energy.

### Can we see it in one run?

Sometimes. [601](experiments/601-scatter/) revisits the twists
that escaped the weaker test. With a uniform blank receiver the
interaction scatters a little of each twist **back toward the
center**. Those tails add or cancel while the main twists are
still traveling away from each other. The short-time proof bounds
the receiver intensity difference above and below by positive
multiples of ε⁶ after the tails overlap at the center. That is
why the first two powers missed it.

For a particular wider pulse the numerical gap at the selected
time was about 0.000253. For the narrow pulse it was about
0.00000000211. A tiny shift in time spoiled a fixed threshold
for both. In [603](experiments/603-trigger/), over a specified
time window, the combination of intensity and its rate of change
separated the two curves even when each trial could be read at
a different time. This is numerical evidence for known inputs.
Reading a derivative and knowing the relevant time window both
have costs.

For real analytic data, functions fixed by their local power
series, [591](experiments/591-phases/) gives another route.
Three profiles recover local dot products from exact derivatives
through order seven at launch. A pair of rotating waves agrees
through six, even with any real receiver profile at rest.
[607](experiments/607-pattern/) fits the different tests into one
patterned profile. This saves preparations but may require
unstable continuation from one part of the ring to the rest.

If both initial functions contain only Fourier modes up to B,
we can avoid that continuation. In [612](experiments/612-edge/)
a pattern with frequency index 2B+1 in the **initial receiver
intensity** and 8B+3 equally spaced sites suffice. We still
need time derivatives through seven at each site. For B≥1
reducing the pattern frequency to 2B can hide a difference
through order eight. It first appeared at nine in our example.
This reconstruction can amplify tiny errors exponentially as B
grows. These sampling counts suffice for a particular design.

### Can one instrument be blind forever?

Yes. [619](experiments/619-movie/) constructs a carrier whose
arrows rotate in time while their directions also wind around
the ring. Reverse just the rotation in time. One specially
matched, nonuniform receiver then shows exactly the same
**stationary picture forever**. The carrier still has a
different direction of motion. Replace this receiver with one
that starts uniformly at one and the difference appears in
the seventh time derivative of its intensity.

How special was that blind receiver? [621](experiments/621-offset/)
fixes the two carriers and varies the receiver. Among smooth,
positive real profiles at rest, **only the matched one** stays
blind. If the change in initial squared amplitude varies across
space, the seventh derivative differs somewhere. Add the same
nonzero offset to that intensity everywhere and even the eighth
derivative ties. The ninth must differ somewhere.

The carrier and receiver balance each other in the stationary
solution. The force on each carrier arrow is a coefficient
times that arrow. A constant offset changes this coefficient
by the same amount everywhere at launch. As the receiver moves,
the change differs between the hills and valleys of the
original pattern. This takes two more time
derivatives. Such a late first difference can be tiny. Near
launch its leading contribution to the picture is the ninth
derivative difference times the ninth power of time divided by
362,880.

This leads to a complete answer for **this pair** of carriers
and smooth real receivers, even if we supply an initial velocity.
Only three preparations stay blind. They are the matched profile,
its negative and the zero profile, all at rest. For any other
preparation, some site differs by the ninth derivative at the
latest. A calculation at a single point first showed a difference
at order ten. The stationary equations prevent that cancellation
from happening everywhere on the ring. This result still assumes
the ability to see arbitrarily small differences.

There is also a surprisingly capable single receiver. Give it a
positive, smooth profile with structure at ever finer scales.
Specifically, on no open arc does a convergent power series
represent that profile. For example, add cosines to a constant
of two. At level n the frequency doubles and the amplitude is
2 raised to the power −n².

An **exact movie of any positive duration from launch** then
determines every local dot product among the carrier, its spatial
slope and its velocity. The proof works by contradiction. If
those products differ while the movies agree, the equations
force the initial receiver to have a power series on at least
one open arc. We chose a profile that rules that out.

If at every site some two of the three vectors are independent,
the local data fix one common frame up to rotation or reflection.
Separated packets still pose a problem. Local data cannot by
themselves tell how either packet is oriented relative to the other.
The 24-unit lower bound still applies in the general smooth case.

Add an arbitrarily small amount of this fine pattern to the
blind receiver. It now distinguishes the two rotating carriers
in principle. The pictures can still be as close as we want
over any fixed finite time. An exactly different movie can be
useless to a sensor with finite precision.

### How much can finite precision hide?

Two smooth pulses can be flat to every derivative where their
fronts meet. Their intensities can start to differ immediately
afterward. On a local lattice, each additional gap can instead
delay the first different derivative by a finite number of
orders. [588](experiments/588-identity/) gives both examples.
A finite grid can change the answer to a question about
derivatives at a single instant.

[604](experiments/604-resolution/) gives a harder challenge.
Pack n little bumps around the ring, each of height 1/n.
They can carry independent signs while the total energy stays
bounded. Their **relative** signs matter. The common sign stays
invisible. Group the cells in disjoint pairs (1,2), (3,4)
and so on. Even if the two members of each pair must have
opposite signs, exponentially many choices remain. Some stay
far apart in gradient norm even after allowing for a common flip.

For that paired family, on any fixed time horizon and at any
fixed receiver energy budget, the largest intensity gap is
bounded by a constant times 1/n⁴. A blank receiver actually
attains that scale at a suitable cell boundary for every
inequivalent pair. The constants depend on the setup. Doubling
the number of cells costs about four more bits of absolute
resolution at this scale. Even repeating trials need not help
if an adversary can choose bounded errors in each one.
The exact identity theorem and this limitation hold together.

## What moves down a chain?

In [587](experiments/587-cascade/) two pulses write a record
into a traveling carrier. It reaches C. Disturbances of C act
on D, and D acts on E. [593](experiments/593-stages/) adds F
and G. Fixed interaction regions along the route let the waves
trigger each other by arriving. No computer reads or resets
a stage during the trip.

* The launch supplies the energy. The stationary couplings are
  reciprocal. Removing an edge changes the behavior on both
  sides. The apparatus can absorb momentum because the masks
  select particular places. The simulations track its impulse.
* With two new preparations, the ten local decisions per
  preparation survived all the stated timing, gain and 10⁻⁶
  intensity errors. At 10⁻⁵ only 18 of the 20 had a guarantee.
  This is numerical evidence on a fixed set of tests. The
  thresholds require a known background, location and scale.
* The early reversal of E's accumulated activity changes with
  the length of the observation and the carrier strength. It
  even disappears in the weak limit at the original end time.
  Reading the wrong summary can make a surviving signal look lost.

### An echo of one's own launch

In a loop, how do we know the original wave has heard anything
from the other two? It can also travel to the reader directly.
[590](experiments/590-echo/) varied only the **middle** link.
After time 28 and before 44 a difference at the reader has to
go through the entire loop. The alternatives need more travel
time. We saw the difference there, and blocking either outer
link removed it to numerical accuracy. After 44 the same test
can admit shorter loops.

The first numerical checks missed the precision target for the
external impulse and a local velocity. Refining time integration
and the independent spatial grid brought both within the original
tolerances. The [feedback guide](experiments/590-echo/) keeps the
misses. In [603](experiments/603-trigger/) a coarse estimate
between nearby samples also missed its target. We refined the
event calculation and compared it to a separate implementation.

## When can an oscillation count?

A repeating clock cannot tell how often it has repeated by
looking at its current state. A second rhythm can mark the cycles.
Whether we can use that mark depends on how we read it.

* [598](experiments/598-trapped/) counts one localized linear
  oscillation below the propagation threshold for each active
  interaction region. A projection onto a localized pattern
  tracked phase much better than a reading at its center.
  Finite amplitude spoiled the simple sinusoidal prediction.
* [596](experiments/596-rhythm/) makes the three interactions
  spatially uniform. The linearized equations can show growth
  of a spatial disturbance even when the total energy is too
  low for any real field to switch sign. Keeping a sign and
  keeping time are different. Squared readings cannot tell if
  we reverse one entire field and its velocity at launch.
* [600](experiments/600-beats/) starts two modes together in
  that triangle. In the small-amplitude limit their frequency
  ratio is √(5/2). No two peaks of the first have exactly the
  same second phase. With more peaks the minimum angular spacing
  shrinks. At any fixed positive error the bounded marker can
  only support finitely many robust labels.

[605](experiments/605-counter/) checks the **full nonlinear**
motion at one particular amplitude of 0.0001 and coupling 0.25.
The proof bounds the equation error throughout 12,848 time
steps with integer arithmetic. There are 512 maxima through
time 3212, counting launch. The phase reader works on all of
them with timing error up to 10⁻⁵ and marker error up to 10⁻⁷.
A test of the current velocity and acceleration can replace
the external timing cue if those readings are accurate enough.

We still have to know the start, observe the right variables
and decode their direction. The reader uses a table of 512
directions and assumes we are within that range. In numerical
tests, changing the coupling by +0.000001 made it mislabel 197
peaks. Changing it by −0.000001 made it mislabel 247. The proof
is specific to the calibrated system.

## Can waves compute without reading a bit between stages?

These examples use three real waves with identical double-well
potentials. They start close to +1. A positive or negative
**displacement from +1** encodes a sign. This can be visible
in intensity even when the absolute sign of the field is hidden.
The main calculations restrict to spatially uniform motion.
The fields obey ordinary differential equations in this case.

**Taking a majority.** With a fixed coupling of 3/22, the
linearized motion has two frequencies. At a particular time
the average returns while the differences have moved into the
velocities. All three positions then show the majority.
[608](experiments/608-majority/) bounds the nonlinear errors for
amplitude 0.001, even with small spatial perturbations. A fourth
wave connected only to a dissenting site can first register
the dissent and later the majority. Without that fourth wave,
a split vote gives the opposite answer at twice the original
time. The discarded vote was still in the motion.

**Multiplying two signs.** Change each coupling to −1/2. Start
two inputs at displacements a times their signs and leave the
third at equilibrium. The linear motion returns to rest after
2π. In [609](experiments/609-product/) the leading surviving
velocity of the third wave is πa² times the product of the two
signs. It points one way for matching signs and the other for
opposite signs. This follows from the quadratic force around
the prepared equilibrium. The linear solution alone gives zero
there. At other times, a linear combination and one threshold
cannot separate both matching cases from both opposite cases.

[610](experiments/610-resonance/) shows why longer continuous
contact can help. Two modes have frequencies in the ratio 2 to 1.
One drives the other in step. Reading at successive whole laps,
the signal can reach order a after a number of cycles inversely
proportional to a. Waiting longer can make even its sign wrong.

[613](experiments/613-escape/) explains a surprising reversal.
For opposite signs, the simplest averaged equations predict that
the answer will last forever. Near the state they approach, a tiny
error in one direction grows exponentially. The original dynamics
themselves supply that component. The next approximation predicts
the time to reversal, which grows logarithmically with inverse
amplitude on the slow clock. One can cancel the leading component
by a small change to the launch. Energy conservation alone would
miss this instability.

[615](experiments/615-tuning/) follows the adjusted launch.
The reversal still comes. The leading wait triples as the launch
amplitude tends to zero. The adjustment removes the first
growing term, and symmetry rules out the second. For one
launch the predicted slow time for reversal of the mean was
36.87703. The numerical calculation gave 36.87702. At a
smaller amplitude just rounding the initial mean displacement
to a multiple of 2⁻⁴² reversed the direction of one component
when the signal returned.

[618](experiments/618-turn/) tests one more adjustment. The
returning signal now points in a different direction. Imagine
two ways that three sites can disagree. One makes the first
and second go opposite ways. The other moves them together
against the third. The launch starts with the first pattern.
After we cancel the two leading causes of reversal, the
second pattern dominates the return as the amplitude shrinks.
A symmetry that treats the two patterns alike in the first
approximation breaks at higher order. Here the leading wait
is four times the original one, and we need extremely precise
launches. One more adjustment in the numerical controls suggests
a factor of five. We have no proof of that next step.

**Was the answer hidden in the launch energy?** Yes, in the
triangle. The direct interaction between the two inputs already
contributed a product. So [611](experiments/611-star/) removes
that interaction and prepares each input with exactly the same
energy for either sign. With negative couplings through the
blank site, the direction of its velocity still answers the
question at the selected time. The answer fails later. This
version classifies the signs without giving equal-sized signals.

[614](experiments/614-relay/) separates the roles even further.
Two inputs can each affect a mediator. The observer D has only
one connection, to the mediator. All links work both ways.

```mermaid
flowchart LR
    A["First input"] <--> B["Mediator"]
    C["Second input"] <--> B
    B <--> D["Blank output D"]
```

The four nominal launches have identical energy, zero momentum and zero
charge. The mediator and D start at rest in the same blank state.
At a preselected time the intensity of D is **above one for
matching signs, below one for opposite signs** in the small
amplitude test. No velocity reading or subtraction of two trials
is needed. The extra link also suppresses the leading timing
error because an input needs two interactions to reach D.
This is a network of uniform fields. The drawing represents
couplings, without any claim of spatial separation.

**How much room for error?** [616](experiments/616-margin/)
bounds the continuous motion over a whole time window. Here
the coupling between the mediator and each leaf is fixed by
the design. Read D once. Compare its intensity with one.

| Input signs | Intensity minus one at the selected time, approximately | Decision |
| --- | ---: | --- |
| Both positive | +0.000271 | Match |
| Both negative | +0.000276 | Match |
| Either opposite pair | −0.000128 | Differ |

At amplitude 0.01 all four decisions survive a reading time
anywhere within 0.5 of 13π/√2 (about 28.87874) and additive
intensity error up to 0.0001. On the ring the proof also
allows small spatial errors of 10⁻⁸ in each initial value,
velocity and spatial derivative, and 10⁻⁷ in each static link.
That extension still starts close to a uniform launch. Taking
the reading a full unit early gives a definite mistake for
two positive inputs. A second design at amplitude 0.05 gives
a definite mistake for two negative inputs even within 0.2
of its intended time. These errors come from the motion itself.

**How many links?** [617](experiments/617-distance/) gives a
construction for every fixed finite distance of two or more
links. Each distance gets a new set of couplings. The inputs
feed a common neighbor and the remaining blank sites form a
line. We arrange for the linear motion of every site to reverse
at the same time. Then the output can show the smaller,
nonlinear effect. We tune near a resonance to put matching
and opposite signs on different sides of the vacuum level.

The guarantee is for sufficiently small launches at each
fixed design. The cost can be extreme. One eight-link example
has a clock multiplier of 383,837,666,785,585. For opposite
inputs the leading displacement is only about 0.0000000195
times the squared launch amplitude. We computed coefficients
for 42 designs at distances two through eight. We integrated
full trajectories for two shorter clocks, including a three-link
case that fails on matching inputs. This mechanism has no
intermediate decision or restoration of a weakened signal.

**Can a chain reverse the whole state?** A different result in
[602](experiments/602-mirror/) concerns an ideal linear chain of
identical wells. Any even number of sites permits a choice of
static links that reverses the order of every displacement and
velocity at one time, up to a common sign. An odd number above
one cannot. Paired squared frequencies have a fixed sum.
For odd length, the middle frequency would have to satisfy
incompatible parity conditions. With the full nonlinear forces,
no such exact fixed-time reversal works for an open set of
initial states.

These are elementary operations. They come with different
couplings, launch conventions, observation times and gains.
There is no demonstrated way to turn them into an arbitrarily
long circuit with stable signal levels.

### Can a blank output become a permanent answer?

There is a limit for the **finite, spatially uniform, conservative**
systems above. Start in a band around the blank reading. Require
a new reading that stays outside the band on the correct side
forever after some settling time. [620](experiments/620-latch/)
shows that the successful launches have zero volume in the space
of positions and velocities. Each launch may have its own settling
time. This rules out reliable permanent settling on an open ball
of preparations, even when the answer can take a long time to appear.

Why? Motion preserves volume and the available energy confines it.
If a set of launches could move into the answer region and stay
there, we could fit arbitrarily many disjoint copies of that set
in a region of finite volume. Following each copy backwards would
tell us when it left the blank. That is impossible for a set of
positive volume.

Exactly prepared states can be exceptional. One two-field launch
starts at rest with output intensity one and approaches zero forever.
Change just its initial intensity by 2⁻⁵² in either direction and
it comes back after about 54.89 time units. This example carries no
choice of input. It shows how fragile apparent settling can be.

This argument leaves open the exact launches at rest in 614 and
617. It also leaves room for a persistent label that was present
from the start, reversible cycles, long temporary records and
different behavior in a field with infinitely many degrees of freedom.

## What changes when we supply a reference?

A reflection reverses signed angular charge. The original
intensity receiver cannot see that sign. Even a complex receiver
with a carefully chosen phase cannot reveal it through a coupling
that ignores the carrier's direction.

[606](experiments/606-compass/) changes the Hamiltonian. Two
known reference arrows pull directly on the carrier and feel
its pull in return. Each supplies a projection of the initial
arrow and velocity from its intensity's second and third
derivatives. Nonparallel references recover the whole state
relative to those directions. They can start with zero charge.
The price is a different interaction, known directions and
precise observations. Nearly parallel references amplify error.

[592](experiments/592-references/) asks a related question using
ordinary quantum mechanics on a classical computer. A group
of qubits is prepared with a common unknown phase. Another
group shares that phase or differs by a specified shift. Both
possibilities are equally likely. The measurement can compare
the groups but has no external phase reference.

* Giving the groups independent uniform random phases removes the
  distinction. Even perfect equipment then guesses at chance.
* With one reference qubit and one signal qubit the best error
  for a half-turn shift is 1/4. With 32 of each it is about
  1.64 × 10⁻¹⁹. At fixed total size the most even split minimizes
  the error for the two tested shifts, π and π/2. We prove this
  under the specified preparations and measurement rules.
* A coherent pointer interaction can be undone. Losing coherence
  between pointer outcomes before applying the inverse reduced
  the return probability in 29 of 54 small tests. A disturbance
  depends on the state and the measurement. Reading a result
  with human eyes plays no role.

Both models can hide a relation from an observer lacking a
reference. The quantum error comes from the available states
and measurement probabilities. Classical uncertainty here comes
from symmetries, missing inputs, limited time or finite resolution.
We did not put quantum probabilities into the wave equations.

## What is established elsewhere?

These ideas have precedents. We have not established priority for
any of the results here.

* [Nonlinear observability](https://www.math.ucdavis.edu/~krener/1-25/11.AMES77.pdf)
  compares states using the responses permitted by a model.
  [Delay embedding](https://arxiv.org/abs/1510.05843) explains how
  a history of readings can recover a state under specific
  hypotheses. Its generic finite-dimensional result does not
  certify our chosen energy reading. [Estimating derivatives
  from noisy data](https://arxiv.org/abs/physics/0510176)
  is another problem in its own right.
* [Nonlinear wave inverse problems](https://arxiv.org/abs/1405.3386)
  use interacting waves to expose hidden information. See also
  [Lassas, Uhlmann and Wang](https://arxiv.org/abs/1606.06261).
  Our fixed one-dimensional model asks for initial fields from
  intensity data. The sharp times and the real-profile argument
  need the separate proofs in 595, 597 and 599.
  The stationary profiles in 619 use [bifurcation from a simple
  eigenvalue](https://www.sciencedirect.com/science/article/pii/0022123671900152),
  a way to find nonconstant solutions near a uniform one.
* A [delay feedback experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC3195233/)
  uses past signals for information processing. [Conservative
  logic](https://cqi.inf.usi.ch/qic/82_Fredkin.pdf) shows how
  computation and reversible dynamics can coexist. Computing
  a majority by interference is familiar from [spin-wave majority
  gates](https://arxiv.org/abs/1908.02546). [Two-to-one
  internal resonance](https://pmc.ncbi.nlm.nih.gov/articles/PMC6187432/)
  is a known route for energy exchange in mechanical systems.
  The [resonant swinging spring](https://arxiv.org/abs/nlin/0303038)
  offers a close analogy for the slow exchange between modes.
  These are comparisons with other systems. Our numerical
  values and guarantees concern only the equations here.
* The limit on permanent settling uses [Poincaré recurrence](https://courses.physics.ucsd.edu/2021/Fall/physics210b/LECTURES/CH02.pdf#page=19).
  The finite bounds in 620 are very loose. They are upper
  bounds for ensembles and cannot predict a storage lifetime.
* For timing and transport, compare [Lamé stability bands](https://dlmf.nist.gov/29.9)
  and [perfect transfer in mass-spring chains](https://arxiv.org/abs/2008.01685).
  The restrictions to identical wells and fixed local
  interactions matter for 596 and 602.
  The design in 617 uses the correspondence between symmetric
  spectral weights and [zero-diagonal Jacobi matrices](https://federico-ramponi.unibs.it/publications/journal_2013_scl_isospectral.pdf#page=2).
* The quantum experiment uses established ideas from
  [quantum reference frames](https://arxiv.org/abs/quant-ph/0610030)
  and [state discrimination](https://arxiv.org/abs/0810.1970).
  [Quantum observability](https://arxiv.org/abs/quant-ph/0307127)
  also asks which states a specified instrument can distinguish.
  The dephasing test isolates one consequence of
  [decoherence](https://arxiv.org/abs/quant-ph/0105127).
  It does not derive measurement probabilities from classical motion.

## What ties these results together?

A state can affect another wave long after the original interaction.
That gives a physical meaning to **memory**. A stable distinction
between possible responses can encode a **number**. A later
interaction can combine distinctions into another one, a form of
**computation**. **Observable identity** asks which distinctions
could ever affect a permitted reading.

The common question is which differences the equations preserve
and which an observer can actually use. We have examples of all
four ideas in related classical wave models. The rules for
preparation, comparison, timing and decoding are important parts
of each example. Nothing here establishes that physical particles,
integers or quantum measurements in nature arise from these models.

To reproduce a study, run `python run.py 599` with the study number
you want. The [project guide](README.md#run-on-macos-or-linux)
lists dependencies. The saved plan records expectations before
the main run. Each study includes a second check of the numbers.
Analytical arguments live in the study guides. Reviewing those
arguments is separate from replaying the tables.
