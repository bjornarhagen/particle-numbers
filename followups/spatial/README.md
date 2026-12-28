# A winding receiver without a running clock

[Follow-up guide](../../FOLLOWUPS.md) · [Sources](../../SOURCES.md#follow-up-methods)

*Particle Numbers · AI-assisted project follow-up. The mathematical arguments here have no formal verification.*

**The answer can stay on a stationary ring of 65 arrows.** That is the minimum for an ordinary sampled winding through 32 turns. The [previous receiver](../loops/README.md) used 16,384 sites and two memories that grew with time. The replacement has bounded state, no oscillator, no sampling of a particular moment and no globally synchronized update.

This required changing the mechanism. It reads a fixed row and column of the same prepared square and writes a spatial pattern through directed local couplings. The square is held still during settling. A common spatial origin, calibrated rotations and a local comparison replace the timing and coincidence test. **The final observer just measures winding.** The receiver itself still does arithmetic.

For a digital implementation, the [smaller array](#two-smaller-finite-designs) recovers from stale state. A moving packet can instead signal when the output is ready, provided it starts in a known state and survives the trip.

## The original nine-loop challenge

Measure angles in turns and put u=6x+9y. The two fields below have identical right-facing curves at fractions ¼, ½ and ¾ of u. Each fraction makes three wrapping loops.

| Input phase | Horizontal and vertical turns | Output | If crossing signs are discarded |
| --- | --- | ---: | ---: |
| (u−½) + sin(2πu)/4 | 6, 9 | **3** | 9 |
| 3(u−½) − sin(2πu)/4 | 18, 27 | **9** | 9 |

The device gets signed edge observations from neighboring directions. It has no inputs for the labels in that table. It does not trace the curves. In each example 21 of the 65 sites pass a rotating input to the output. Counting those sites would give the same answer for both. Their directions and order determine the winding.

## How it works

1. **Read two paths.** At each adjacent pair of input arrows, detect whether the short turn crosses a fixed direction forward, backward or neither. Each event rotates a passing arrow by +1/65, −1/65 or zero turns. Opposite events cancel. One chain handles the row and the other the column.
2. **Spread the rotations around a ring.** Each chain ends in a single bounded rotation. Apply that rotation once between every two sites of its own 65-site track. The result is two steady patterns, the carriers. One winds a times and the other b times. These rotations encode both signed labels internally.
3. **Test for a shared return.** At each site compare the carriers with their preceding arrows. The two current angles describe a position. The two local steps describe a direction. If the position lies along the line of travel through the origin, the carriers are near a genuine joint return. A small sideways miss means they are passing different returns. The device checks this with two products, a subtraction and a threshold.
4. **Write the answer.** At a passing site, copy the faster-turning arrow and reverse it if it is traveling backward. At all other sites hold the output at half a turn. Every genuine joint return contributes one complete positive lap. The observer reads the resulting closed wave by summing signed short turns along its 65 edges, including the seam. Feeding the wave to a second receiver skips this last sum.

For example, the patterns making six and nine turns meet at their shared start, one third and two thirds of the way around. They leave three turns on the output. The relationship is encoded by spatial alignment instead of elapsed time.

The [proof](MATH.md) covers the original signed range −32…32, including a single zero and the convention gcd(0,0)=0. It keeps the previous promise of a periodic square of side 3…256 with every true adjacent phase change strictly below half a turn. The test harness uses labels to generate inputs and score answers. The device never gets them as arguments. No table of answers, factor search, division loop or integer gcd routine appears in [the mechanism](receiver.py).

## What was removed, and what still has to work?

| Requirement | Earlier field receiver | New spatial receiver |
| --- | --- | --- |
| External read time | Any fully settled lap worked at ideal calibration | Any settled snapshot works |
| Internal synchronization | Common ticks, memory growth and 16,384-tick reference lap | Independent relaxation rates or fair local overwrites |
| Phase reference | Memories start together at zero | Two tracks share a spatial start. Their absolute starting angles can differ with reference copies. |
| Calibration | Accumulated rates and narrow return threshold | Rotation per input crossing, relative phase and local alignment threshold |
| State clearing | New input needed cleared memories | Old states decay or are overwritten while the next input is held |
| Dissipation | Diffusion and replacement of old samples | Relaxation or replacement still erases old state |
| Output | Traveling history stored at 16,384 sites | Stationary 65-site complex wave |

The continuous version directly holds complex amplitudes. In the finite version each stored phase drives a local arrow at that angle. Code k from 0 to 64 gives k/65 turns. The extra code 65 gives a half-turn. This fixed conversion needs a calibrated output at each site if the next stage reads physical directions. It never uses the answer. The test suite renders these directions numerically.

The two timing models have different guarantees.

* **Continuous field.** Each cell relaxes toward its locally specified target. If every response rate is at least one in the chosen units, all reads from time 424 onward are correct in the stated model. No clock is read by the cells. A lower rate bound of ρ instead gives 424/ρ. This bound tolerates arbitrary initial cell values inside the unit disk. Simulation step sizes are numerical choices.
* **Finite implementation.** Each cell has a seven-bit phase code. Sites can overwrite in arbitrary orders. Once every cell has had an update opportunity, call that one fair round. At most N+66 such rounds are sufficient. No node counts rounds. Fairness alone gives no deadline in seconds. A frozen link can prevent convergence.

The input must survive until the result settles, or its edge readings must be latched. Erasing the previous state matters. A closed volume-preserving system cannot guarantee this kind of recovery from almost every initial state if the wrong answers occupy positive volume. The [proof](MATH.md) gives the assumptions. Neither stationary array has an autonomous “ready” light. A reader must allow time for propagation. Without a lower response-rate bound or a scheduling guarantee, an unchanged early output might simply be stale.

### Reference and calibration tests

Changing the fixed direction used to count crossings on either input path left the result unchanged. Alternatively, measure relative angles between neighbors and carry a copy of each track's own starting reference alongside it. In this follow-up variant, independent starting angles worked on all 204 preparations and all 4,225 signed pairs. The two reference lines cost 128 extra phasors. This measurement needs fractional angular increments instead of the three signed crossing choices.

Arbitrarily offsetting just one carrier by a quarter turn **without** a reference copy left 2,993 of 4,225 answers correct. Moving the spatial origin of both profiles together preserved all 4,225. The distinction is between choosing another starting point and losing the relative alignment altogether.

The local test uses M times the absolute two-dimensional determinant of the position and the steps. With ideal carrier spacing the result is an integer. The fixed threshold is ½. Any strict threshold above zero and at most one works in the exact model. Raising it to 1.01 admitted near misses. Only 1,641 cases passed, and **31 with 32 gave three turns instead of one**. A simple distance threshold cannot handle both (31,32) and (32,32) at this resolution. The proof explains why.

## Memory, precision and delay

The following accounting uses a 192×192 input, excluding the supplied input field, implementation code, wires and combinational arithmetic.

| Resource | Earlier device | New serial device |
| --- | ---: | ---: |
| Local edge comparisons | 73,728 | 384, using 383 distinct arrows |
| Output sites | 16,384 | 65 |
| Dynamic real components, including output | 180,224 | 1,410 for the continuous model |
| Maximum accumulator size | Grows with time | Each complex state stays within the unit disk |
| Finite phase implementation | No fixed bit budget established | 705 cells × 7 bits = 4,935 bits |
| First guaranteed result | 540,672 synchronous ticks | 424 model time units at rate ≥1, or 258 fair overwrite rounds |

Running the old literal rule at this size would require 19,931,332,608 square-site updates. One complete forward evaluation of the new serial wiring uses 705 cell assignments. An illustrative schedule with one assignment per cell per fair round uses 181,890 through the conservative bound. Arbitrarily redundant schedules cost more. The new detector needs local products, angle differences, a comparison and orientation correction. Intermediate products require more than seven bits. Storing the input cuts separately would add 768 bits at two bits per comparison. These operations, clocks and state formats differ, so these figures establish no hardware speed, energy or bit-for-bit advantage.

A follow-up tree layout gives **21 dependency levels** with 1,595 cells and nonlocal wiring. It passed the signed sweep. This trades propagation distance for fanout and more stored state. The simulation excluded physical routing delays.

### Two smaller finite designs

I tested two further changes after the planned trials. Both use exact codes for the same wave. When the inputs have settled, the integer difference P V − Q U is a multiple of 65, where P,Q are the centered step codes and U,V are the current centered codes. The test can simply ask whether the products are equal. This removes the adjustable return threshold in these finite versions. The input still needs a reliable signed crossing decision. Equality would fail with generic floating-point errors.

**For a continuously connected digital receiver I would drop the two copy lines.** Keep the same signed input chains. Their final cells now serve directly as the first carrier sites. Given two neighboring carrier codes, the next one can recreate the previous step by subtraction and take another step of the same size.

    X₀ = 0
    X₁ = last input cell
    Xⱼ = (2 Xⱼ₋₁ − Xⱼ₋₂) modulo 65

By induction each site's step equals X₁. This recovers the exact same carriers for both tracks. It needs access to two previous neighbors. It keeps the arbitrary-start and fair-update guarantees because every dependency points forward. The last carrier now has depth N+63, then the detector needs one more update. This gives **2N+191 cells** including the output, or **4,025 bits and 256 fair rounds** for N=192. At N=256 the bounds are 4,921 bits and 320 rounds. One forward pass at N=192 takes 575 assignments. A schedule visiting every cell once per fair round up to the bound takes 147,200. I would keep the copy lines in the continuous model. Here, a small systematic error added on every extrapolation changes the step on each hop and can grow quadratically in the position.

**For an explicit completion signal, send one packet.** A marked entry launches a single moving signal with two zero phase codes. The fixed route takes one lap along the input row and one along the column. Each edge rotates its corresponding code by one signed increment. At the output entrance, give the packet two further zeros for the current carrier angles. At each site apply the same exact local test, write the output arrow, and advance each angle by its own step. The packet exits through a marked terminal after one output lap. Its arrival indicates completion. The route supplies the order. Neither a time nor a site number enters the test.

The packet carries at most four seven-bit codes. The 65 output sites retain 455 bits. **483 bits counts live phase data only.** It excludes the route, presence and location of the packet, arithmetic, control and any completion latch. A physical implementation with a separate mailbox for one signal at every stop could cost more than the array. For example, two 14-bit input paths and one 28-bit output path, with one occupied flag at every stop, would use 2N×15+65×29+455 = 8,100 installed bits at N=192 before endpoint control. A software cursor would also need an address. The simulator's fixed loops and event logs stand in for routing and observation.

There are 2N+65 serial visits plus launch and arrival, or 449 visits at N=192. A link that takes arbitrarily long delays completion by the same amount. The packet needs a known initial state and reliable, ordered, single delivery. It forfeits recovery from arbitrary internal state. Start a fresh packet after completion to replace the previous wave. The old output needs no reset. To read continuously during a rewrite would require additional buffering or a validity signal.

[Both variants](slim.py) matched every output site on all 4,225 pairs with a further distortion, all 204 preparations and two endpoint-size tests. Reverse and shuffled updates also passed 60 cases on the shorter array. Pausing the packet 17 arrows into a rewrite from three to nine left a readable **five**. Completion then gave nine. Swapping the field between paths gave three from inputs (6,5) and (7,9) that each separately give one. This is why both a completed pass and a consistent preparation matter. See [the separate results](slim.json).

### When to use more than 65 sites

| Sites | Worst ideal distance from zero along a chord | Independent output angle error allowed per site | Sufficient common rotation gain interval |
| ---: | ---: | ---: | ---: |
| 65 | .02416 | below .003846 turn | (.99975586, 1.015625) |
| 97 | .50932 | below .08505 turn | (.99462891, 1.0262044) |
| 129 | .71140 | below .125968 turn | (.99206543, 1.0235595) |

Intervals are rounded. See [exact inequalities](MATH.md) before setting a tolerance. The gain column concerns the same multiplicative error on every nonzero input rotation. It does not cover independent component errors. The angle column concerns reading the finished output alone.

**For an exact finite phase implementation I would use 65 sites. For an analog prototype I would start at 97.** The latter costs 32 more output arrows and considerably improves the margin. On 65 sites, a downward calibration error of exactly 1/4096 made the closing edge ambiguous for (32,32). Slightly more gave 31 turns. Two opposing final measurement errors of 1/260 turn each also produced an ambiguous edge. Seven-bit codes work because their 65 phases are chosen specifically. Rounding to 128 uniformly spaced directions instead passed only 4,097 cases. The tested 256-direction rounding of the carriers passed all.

A bias of +.0001 turn on every carrier link in one track and −.0001 in the other preserved all 4,225 results. Doubling both biases left 3,446 correct, 776 ambiguous and three wrong. The error builds up along the tracks. A 97-site design also has longer paths and needs 160 more cells than the 65-site serial design. The time-424 proof applies only to 65 sites.

## Evidence and failures

* All **4,225 ordered signed pairs** passed through distorted input scans, carrier generation and the 65-site output. The 64-site version had 256 ambiguous outputs. A polygon with M unambiguous edges has winding strictly below M/2 in magnitude. That makes 65 minimal for this interface.
* All 180 earlier preparations plus 24 fresh distortions passed at 192×192. An independent calculation using exact integer phase steps and a separate relative-angle launch agreed at every output site across the signed box. None of these finite checks substitutes for the proof.
* On 60 cases at 256×256, continuous trials passed at time 424 from random and blank states, with rates between one and two and three numerical step sizes. With rates .2… .3 only 5 passed at 424 and all 60 passed at 2,120. A blocked link left 17 correct. At 192×192, forward, reverse and shuffled overwrite schedules passed all 60. The shuffled sequence reused the previous state without clearing it.
* Passing the real output wave to a second device with a fixed six-turn partner passed all 4,225 cases. No intermediate readout or resampling was needed. This still requires a second device and stable input during settling.
* Sampling limits remain. For the same 36 challenge fields, the older and newer receivers both passed all at sides 192 and 256. At sides 24, 48 and 96 the old scores were 11, 14 and 23. The new ones were 12, 17 and 25. For the old fixed noise patterns at .002, .04, .12 and .25 turn the respective scores were 36/36/25/10 and 36/36/30/10. These deterministic comparisons do not establish a general robustness ranking. The new design discards all other rows and columns. It cannot average away local damage on its chosen paths.
* The input limit and the output limit are distinct. On a track with one step of .499, .500 or .501 turn and the other steps sharing the rest of a turn, paired with a two-turn track, the results were one, rejected and two. The floating implementation treats steps within 10⁻¹¹ turn of a half-turn as ties. The exact model rejects only ties. A whole extra turn between sampled columns can change the desired answer from one to two with identical observations. Even with well-resolved input, (33,33) gives 32 on this receiver. It exceeds the promised range.

## Replay and evidence

The baseline is the [internal loop reader](../loops/README.md) and its [saved evidence](../loops/evidence.json). Related project checks include [428's neighboring observations](../../experiments/428-neighbors/README.md), [451's reference clock](../../experiments/451-fibclock/README.md) and [637's broken-link controls](../../experiments/637-audit/README.md). The follow-up is a constructed model. It does not establish a passive physical implementation or priority.

```sh
python3 -B check.py --replay
python3 -B slim.py --check
```

The replay uses Python 3.12 with NumPy 2.3.5, works offline, and writes nothing. The shorter check without the flag verifies the saved scores, exact arithmetic, ray counts and reference tests. [The plan](PLAN.md) preceded the receiver trials. The tree layout, phase pilots, asymmetric gain boundary, direct transfer study and both smaller finite designs are follow-up analyses.

[Equations and proofs](MATH.md) · [Receiver](receiver.py) · [Inputs](cases.py) · [Trials](experiment.py) · [Checks](check.py) · [Independent audit](audit.py) · [Evidence](evidence.json) · [Audit results](audit.json)

**TLDR.** The answer can sit still on 65 arrows. No running clock or growing memory is required. The cost moves into aligned spatial tracks, a calibrated local detector and time to settle.
