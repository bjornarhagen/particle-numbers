# Can a continuous local interaction do wave logic?

[Follow-up guide](../../FOLLOWUPS.md) · [Methods and credits](../../SOURCES.md#logic-and-timing) · [Equations](MATH.md)

*Particle Numbers · AI-assisted modeling, written arguments and computational checks. No Lean proof for these gates.*

**Two held input waves can drive a reusable NAND output through smooth local equations.** The model uses discrete sites in continuous time. NAND gives 0 only for two 1 inputs. The main design adds two arrows at each edge, restores their length and passes the combined rotation to the next site. It has no crossing counter, sign test, winner selection or synchronized update. The very next gate takes the actual output arrows.

**The choice of logic lives in the output geometry.** One arrow moves and two stay fixed. A 150° reference makes NAND. Changing the same reference to 120° makes NOR. We deliberately built a decision boundary into the triangle. No part of the device learned it.

![At 150 degrees the triangle encloses zero for inputs 00, 01 and 10, giving NAND. At 120 degrees it encloses zero only for 00, giving NOR.](triangles.png)

The picture shows the tips of three complex samples in order. A black cross marks zero. Only the orange tip depends on the input. The last edge counts. A separate observer can read the resulting winding, or another gate can use the three samples without first reporting a bit.

## A worked example

A wire is a ring of arrows. Join the tips in order by straight segments. A polygon that winds once around zero means 1. A polygon that makes no net turn means 0. Both inputs may have very different shapes, amplitudes and overall rotations. The promised turn between neighbors must be at most .49 of a turn in magnitude. This excludes an ambiguous half-turn.

1. At each edge, compare neighboring directions by complex multiplication with a conjugate. This gives the rotation from one to the next. Add a unit arrow pointing right and restore the length to one. The result points halfway through that rotation.
2. Add the two halfway arrows, one from each input, and restore the length again. This gives a quarter of the sum of the two original turns.
3. A line of neighboring cells multiplies these rotations around one lap. It accumulates **one quarter of the combined winding**. It has no separate final reading of either input and never chooses between the wires.
4. Start the moving output tip at 150° and rotate it backward by that accumulated angle. Put the other two tips at 0° and −150°. This writes the triangle in the picture.

| Inputs | Combined rotation | Moving tip | Output winding |
| --- | ---: | ---: | ---: |
| 00 | 0° | 150° | 1 |
| 01 or 10 | 90° | 60° | 1 |
| 11 | 180° | −30° | 0 |

For example, for 01 the path goes from 0° to 60° to 210° and back to 360°. For 11 the short steps are −30°, −120° and +150°. They add to zero. The device uses no angles in degrees. Those numbers explain the behavior to a reader.

The [derivation](MATH.md) proves this for the entire input family. The terminal rotation retains more than the answer. It distinguishes 00 from 01 even though both mean 1 at the output. This is why the next gate must tolerate different shapes with the same winding.

## Which parts actually compute?

| Part | Work and assumptions |
| --- | --- |
| Preparation | Supply the two complex wires and their order, including closing edges. No answer, phase unwrap, truth table, per-input mask or separate amplitude chosen by the device. Input generation uses labels only in the tests. |
| Local sense | Normalize each direction, use one conjugate product per input edge and add the fixed unit direction. Vector addition implements the short-bisector convention. At opposite arrows the direction becomes unresolved. |
| Mixing | Add the two local halfway arrows. There is one combined product path through all edges, with fixed start value 1. Every edge matters. No port needs the other port's starting phase. |
| Restoration | A real gain variable and a complex variable restore length. This is nonlinear, dissipative processing. It operates on every arrow and never classifies a bit. |
| Output | Fixed complex couplings and two stationary references turn the sum into a polygon. The reference determines which input sums enclose zero. The output shape is part of the logic. |
| Reuse | Connect every output sample to the next gate. A second consumer needs a copy. These equations assume directed coupling, no loading and available drive power. |
| Final read | Count signed winding once at the end. Counting needs phase resolution and addition, or a geometric crossing test. For this known triangle a scalar comparison could also decode it. Neither reader runs between the gates. |

There is a threshold **in what winding means**. If an edge slides through zero the integer changes. There is no programmable step function in the evolution. The distinction matters. A circuit can have smooth internal variables and still make a discrete decision when its output is interpreted. Here another continuous circuit can act on that output.

For reference angle α between 0° and 180°, NAND works for every α strictly between 135° and 180°. The .49-turn transfer limit narrows that to 136.8° through 176.4°. I chose 150° because it maximizes the worst angular margin. At 135° the mixed-input edge goes through zero. At 180° every output has an ambiguous edge. No fit of four interpolation coefficients is involved.

## What makes the law continuous?

Each normalizer has a complex input z, a nonnegative real state r and a complex state u. For positive response rates its equations are

    dr/dt = k₁ (|z|² + d² − r²)
    du/dt = k₂ (z − r u)

Each product cell tends toward the preceding product times the local arrow. All these equations are polynomial in real coordinates. At settled input the normalizer gives z divided by √(|z|²+d²). For d=0 it restores unit length exactly at nonzero input. A small positive d limits the gain near zero. The steady solver uses division for convenience. The actual differential equations use no division or square root.

The [local mixer](fused.py) has 17N real state values, including its product path. This is **51 real values on three sites**, or 4,352 for N=256, before input storage, wiring, fixed couplings and any output buffers. There are five gain-and-arrow pairs per edge plus one complex product cell. The output is an instantaneous connection in the model. Each product path has N stages. The older 256-site wave logic experiment used 294,912 real values including its square and stored output lap. That accounting used different sensing, storage and timing rules. This is a driven lattice with continuous time and discrete positions. Its sources, routing and loss are supplied. There is no claim of a passive or faster physical computer.

The inputs must remain stable long enough. The system converges from any finite complex states and nonnegative gain states on the stated valid input. It can take over from old states without manual clearing. Different positive rates work. It supplies no universal deadline or ready light. Tiny inputs can take arbitrarily long at d=0. An output changing bit must become momentarily ambiguous somewhere along its polygon. An early read can be wrong even when the arrow lengths look normal.

### What if space must also be continuous?

A [second model](MATH.md#9-separate-extension-to-continuous-space) sends a wave along an open path with a local phase rotation proportional to the sum of the two angular derivatives. The wave integrates this quantity during travel. Three driven points and ordinary diffusion between them give the same triangle on a continuous loop. This exchanges sampled edge sensors for access to a spatial derivative, continuous transport, fixed boundaries and a gain denominator. It is explicitly a distributed winding measurement.

The project tested the stationary transport integral on 384 two-stage inputs. With one midpoint per side only 185 final windings were right. With 32, all final windings were right but two intermediate wires violated the step promise. With 64, all 384 passed at both stages. These are numerical results for this set. The full continuous-space transient was not simulated. The proof also gives a failure for smooth wires with unbounded total variation at finite gain.

## What survived testing?

The shortest wire has three samples. The earlier [wave logic review](../logic/README.md) used 256. The project tested both lengths without downsampling the long inputs. For a long output the same three active positions are followed by 253 copies of the first fixed direction. All edges remain available at the next stage.

| Test of the local mixer | Result |
| --- | --- |
| Every pair of three-edge shapes on a grid with steps −11/24 through +11/24, winding 0 or 1 | 452 shapes, **204,304 pairs**. Two independent winding readers agreed. |
| Two cascaded gates with perturbed wires | **2,048/2,048** short and **256/256** long trials |
| Four NANDs connected as XOR, with branching | All of the same short and long trial counts passed |
| 32 more layers, tying both inputs to the last output | All trial counts passed at every checked layer |
| Two gates evolving together through changing inputs, unequal local rates and no clearing | 123/126 valid final results at time 64, **126/126** at 128, 256 and 512 |
| Eight-site signed addition, then subtraction of the same second wire | **1,776/1,776** in-range results and recoveries |
| Eight-site signed subtraction, then addition | **1,776/1,776** in-range results and recoveries |

These counts are deterministic coverage. Some tests reuse the same inputs. The finite shape sweep includes every ordered triple of integer steps from −11 through 11 summing to 0 or 24. The broader trials add different amplitudes, arbitrary input rotations, nearly reversing steps and shape changes. The independent checks sum phase increments and count crossings of a tilted ray.

For the changing-input study, 14 streams each presented nine successive triples, including a return to 000. Inputs changed over four units. Two full continuous gates evolved together. The first output went straight into the second at every integration step. The run began from varied internal states. Repeating at half the Euler step gave the same counts. At time 512 the largest output discrepancy from the stationary calculation was below 7×10⁻¹⁰. The times are measured after each change starts. The first all-correct recorded time gives no general deadline. The 32-layer tests used equilibria.

### A transferable error budget

In the exact limit there is no minimum nonzero input amplitude. For a **finite error guarantee** we additionally require sample magnitudes of at least .5. Use d=.001 for three sites or d=.0001 for 256. Allow an additive complex error up to .0001 at every product cell in equilibrium, plus .05 per final sample for transfer, read or residual settling error.

The [bound](MATH.md#5-a-quantitative-reuse-guarantee-with-errors) keeps every output magnitude above .88, the nearest chord more than .14 from zero and every step below .455 turn. This is strong enough to use the same promise again through any finite number of settled stages. The tests perturb both products and links. The guarantee is specific to this model of error.

Remove the last gain restoration and one valid zero-bit pair still makes a correct one-turn triangle, but the moving tip shrinks to .000987. Adding .002 to its real part loses the turn. With restoration, the same disturbance leaves the correct bit. An input step of .49 shifted by .011 across the half-turn boundary can already change the input bit itself. No later stage can reconstruct which route a missing arc originally took.

## Controls, simpler alternatives and limits

* **Software baseline.** Sum short angular changes on each supplied wire and compare their combined winding with 1.5. This passed every corresponding case. To write a reusable wave in software one can append an ordinary encoder. Both methods have linear work in the number of input sites. The gate also needs continuous settling. There is no speed claim.
* **First design.** The [planned approach](PLAN.md) multiplied halfway rotations separately. Each terminal already held a real parity sign. A biased analog sum and a triangle worked on all tested shapes. The price is two complete parity measurements. Removing the bias made both mixed outputs ambiguous. Reducing it to .01 gave a correct winding but an unusable .4968-turn step. The two-stage simulation passed all 108 cases at time 512. Freezing one link left 88 valid final outputs and only 60 valid intermediates.
* **Second design.** Three successive angle halvings at each port, complex multiplication and a fixed offset also worked without a real projection. It keeps two separate summaries. The [main mixer](fused.py) emerged afterward by adding the two first bisectors before any complete lap. These follow-ups were exploratory.
* **Pointwise limit.** A continuous-space rule that sees only position and the two arrows there, permits arbitrary constant input phases and keeps the output nonzero can give only a fixed offset plus integer multiples of the two windings. That cannot be NAND. [The proof](MATH.md#8-an-obstruction-for-purely-pointwise-continuous-gates) explains why neighboring samples and a global path matter.
* **What it does not solve.** The mixer retains the input sum modulo four. It loses input order and does not implement a general greatest-common-divisor receiver. It also cannot turn two arbitrary waves of the same winding into different bits unless the preparation or measurement is changed. The model takes prepared winding wires as inputs. This study does not remove the separate preparation and waiting needed for the earlier sign-wave conversion.

### What carries over to arithmetic?

One more halfway operation on each combined rotation yields an eighth of the two signed turns. Multiply around the path and use the result as the fixed step for eight output arrows. Within −3 through 3 this gives ordinary signed addition. Conjugating the second wire gives subtraction. A second gate recovered the original first wire's winding from the perturbed arithmetic output and the second wire.

For example, let two one-turn wires each put .4 turn on the same edge and spread the rest evenly. Direct pointwise multiplication puts .8 there, which the polygon reads as −.2. The apparent answer is 1. The separated halfway operations preserve the contribution and give 2. At ±4 the eight-site wave has antipodal edges. All 288 boundary trials per operation were ambiguous. All 288 overflow trials per operation wrapped to another number. No unrestricted integer result follows.

## Replay and evidence

The starting points were the [reduced receiver](../spatial/MATH.md), the [wave logic review](../logic/README.md), the project's [observer audit](../../OBSERVER_AUDIT.md) and [study 674 on winding closure](../../experiments/674-closure/README.md). The equations and deductions here are self-contained. No priority claim is made.

Run from this folder with Python 3.12, NumPy and assertions enabled. Replay is offline and writes no files.

```sh
python3 -B check.py --replay
```

The recorded environment used Python 3.12 and NumPy 2.3.5. Omit the flag for short checks. The optional [chart renderer](diagram.py) needs Pillow and two local font files, regular and bold. Use `python3 -B diagram.py REGULAR.ttf BOLD.ttf > output.png` with your own font paths. Layout may change with the fonts. The chart is already included.

| Material | Files |
| --- | --- |
| Proof, assumptions and replay checks | [Math](MATH.md) · [Plan](PLAN.md) · [Checks](check.py) |
| Local mixer | [Equations](fused.py) · [Trials](fused_trials.py) · [Results](fused_trials.json) |
| Initial designs and controls | [Equations](model.py) · [Trials](trials.py) · [Results](trials.json) |
| Continuous-space test | [Quadrature](continuum.py) · [Results](continuum.json) |
| Output polygons | [Chart code](diagram.py) · [Chart](triangles.png) |

In the timing data each row gives valid first outputs, correct final windings, valid final outputs and maximum final complex error from equilibrium. “Valid” includes the .49 step limit and a resolved polygon. In the continuum table the five columns give first hits, first valid, final hits, final valid and maximum single-port phase-factor error. For degenerate polygons ignore raw integer counts and use the undefined field.

**TLDR.** The waves can mix before either bit is read. A triangle with two fixed tips makes the result reusable as NAND, and changing its reference makes NOR. Continuous dynamics remove the selector. Geometry, gain, propagation and settling still do work.
