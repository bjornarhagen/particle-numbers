# Can the field cancel loops and leave a readable wave?

[Follow-up guide](../../FOLLOWUPS.md) · [Sources](../../SOURCES.md#follow-up-methods)

*Particle Numbers · AI-assisted project follow-up. The mathematical arguments here have no formal verification.*

**Yes, in a designed local lattice model.** Two fields with identical right-facing curves drive the same device. One leaves a ring winding **3**, the other a ring winding **9**. Neither input supplies a pair of numbers to the device. No component is traced inside it.

There are two distinct results. Phase diffusion can make opposite wraps actually disappear. Signed signals can also cancel even when the original curves remain visible. A **separate, deliberately designed receiver** is what turns the result into an ordinary winding. Diffusion by itself does not write the greatest common divisor into a ring.

## Start with the two identical pictures

Let x and y each run from 0 to 1 with opposite edges joined. Put u=6x+9y. An arrow faces right when its phase in turns is an integer.

    Folded       u−1/2 + sin(2πu)/4
    Increasing   3(u−1/2) − sin(2πu)/4

Both pictures have lines at the same three fractions of u, namely ¼, ½ and ¾. Each fraction makes three loops after joining the edges. In the folded field the middle three run backward. The earlier Particle Numbers signed tracing rule traces every component, drops loops with zero net displacement and balances the orientations of the others. Here that rule serves only as an external check.

| Same fixed contact | Folded | Increasing |
| --- | ---: | ---: |
| Right-facing wraps at launch | 9 | 9 |
| Axis labels for checking | 6 and 9 | 18 and 27 |
| External signed balance | 3 | 9 |
| Full local update, output winding | **3** | **9** |
| Discard crossing signs before launch | 9 | 9 |
| Disconnect neighboring sites | 0 | 0 |
| Keep the horizontal input only | 6 | 18 |
| Read only 256 sites of the finished ring | 1 | 1 |

The 96×96 literal replay used only neighbor updates and one contact for 540,672 ticks per case. Its two output waves agreed with the accelerated solutions within 9×10⁻¹⁶ in complex magnitude. The controls in the table used 192×192 and the same clock. The contact is downstream of the square and never pushes back on it. A device given only the unsigned right-facing locations must return the same result for both pictures. The extra input here is the local direction of each crossing.

## Who does the addition and subtraction?

| Part | Work done |
| --- | --- |
| Preparation | Supply the directions on a periodic square. At each site compare with the right and upper neighbor. Record +1, −1 or 0 for crossing the right-facing direction. Multiply by the known grid size. No loop identity, slope, row sum or answer is supplied. |
| Square | Each site keeps half its two signed signals and takes one eighth from each of its four neighbors. Positive and negative contributions add with their signs. A second pair of fields mixes the same way and accumulates the first pair at a fixed rate. |
| One fixed contact | Convert the two accumulated phases to rotating arrows. Detect when both are near their starting direction. A second output component records the direction of passage. This is where the joint-return test is implemented. |
| Output ring | A directed shift transports one complex sample per tick. At the contact the new sample replaces the oldest. Initially the ring is blank. |
| Final observer | Walk around this one ring and measure ordinary signed winding. This still needs angular resolution and summing signed changes. No search for components, decoding of two axis labels or further gcd calculation is needed. |

**What is hidden inside?** Once the signals have mixed, the site itself holds estimates of both global axis windings. Signed averaging reconstructs them exactly in the limit. The mechanism changes the original geometry into a pair of internal rotation rates. It does not discover a comparison rule. We choose the coupling, orientation, threshold, common clock and the dimensions of both grids.

For 6 and 9 turns per reference lap the two arrows return together at the start, one third and two thirds. The endpoint belongs to the next lap. For 18 and 27 they return together nine times. Each return makes the complex contact signal go once around zero. The contact never asks which return it is. With one stationary arrow, the other makes the entire count. With both stationary the output is constant and reads zero.

## What was proved

For resolved input directions, grid sides up to 256, and both signed axis degrees in −32…32, the **ordinary output winding equals gcd(|a|,|b|)** in exact arithmetic. We use zero for the both-zero case. The update has no input-dependent stopping rule. Read any full ring beginning after the same 524,288 settling ticks. The result persists with ideal parameters. A contact with access to only its neighbors cannot do this immediately. A distant strip can hide an extra turn until information has crossed the grid.

The proof has two parts. Neighbor averaging damps every nonconstant mode while preserving the signed average. Near the contact's threshold, a simultaneous close approach must lie near a true joint return within this range of integers. A fixed sampling bound then keeps the measured polygon away from zero. [MATH.md](MATH.md) gives the equations, proof, clock, margins and a limit on early local detection.

The threshold is 1/1,024 in the chosen signal units. The output has 16,384 sites. In the promised regime each complex sample can be disturbed independently by up to 1/8,192 with winding preserved, assuming the stated settling and numerical accuracy. Input preparation needs a different guarantee. Every neighboring angular step, including measurement error, must stay within half a turn of its intended lift. No finite observation grid can rule out arbitrary extra turns hidden between sampled positions.

### Did loops actually disappear?

In the **full-phase version**, use the signed size of every edge step instead of only its right-facing crossing. The local rule then evolves the phase by diffusion. For the folded field the sine ripple decreases, the two outer roots approach the middle one, and the three groups become one. The increasing field keeps all nine wraps. At 192 sites per side the analytic phase profile first has three remaining wraps at tick 29. The polygonal contour detector reported that change at tick 27, missing the last narrow pair. The left side of the figure uses the analytic profiles. The right side uses the simulated contact outputs from the full-phase launch.

There is a useful failure. For .13 sin(2π(2x−3y)) the two opposing wrapping loops remain in the analytic profile at every finite tick. Its amplitude decays without changing those zeros. Both degrees are zero and the output winding is zero. **A correct output does not prove literal disappearance of every opposing pair.** The signed-crossing version only transports local currents and makes no claim about a visible phase movie.

## Challenges and failures

At 192×192 both launch rules passed 12 starting cases, 144 separable cases and 24 held-out cases. The held-out data included mixed signs, single and double zeros, shears, folds and new oscillations. These are deterministic checks, not 180 independent statistical samples. The ideal contact alone also passed all 4,225 ordered pairs in the signed box. That last test supplies known rates directly to the contact and does not count as a full-device trial.

| Square side | Correct ring outputs, 36 cases | External signed tracer correct | Tracer rejected |
| ---: | ---: | ---: | ---: |
| 24 | 11 | 6 | 23 |
| 48 | 14 | 10 | 23 |
| 96 | 23 | 14 | 19 |
| 192 | 36 | 33 | 3 |
| 256 | 36 | 35 | 1 |

The 36 cases are the 12 starting cases and 24 held-out cases. At 24 sites one ring input was unresolved. The external algorithm needs reliable diagonal edges for its triangulation. The local currents need only horizontal and vertical edges. Reversing the diagonals gave 34 and 36 correct at the two finest sizes. These figures compare implemented readers. They do not refute the regular-level theorem for resolved continuous curves. The singular control is included for diagnosis.

* **Orientation and coupling.** Dropping signs passed 14/36. Disabling spatial mixing passed 5/36. Removing the imaginary component left 30 outputs crossing zero and hence undefined. Reversing that component reversed every nonzero nominal answer.
* **Timing and gain.** Reading a lap starting at tick 4,096 passed 30/36. A later nominal lap shifted by 937 additional ticks passed 36/36. A constant opposite bias of 0.0001 in the two rates still passed at the nominal read but only 17/36 after another 128 laps. Long-running accuracy requires control of drift.
* **Near misses.** Increasing the contact threshold to .1 changed (31,32) from one turn to seven. Outside the design box the default ring happened to give one at (101,102), but an eightfold finer sampling of the same contact gave three. Coarse sampling had concealed false positive returns.
* **Noise.** At 192 sites, fixed angle errors up to .002, .04, .12 and .25 turns gave 36, 36, 25 and 10 correct outputs respectively. Each amplitude used the same deterministic noise pattern. At the output, complex perturbations of magnitude one eighth of the threshold preserved all 36 answers. Twice the threshold broke all 36 in the tested pattern.

## Passing a wave onward

Multiplying the ring pointwise by a fixed minus-two wave passed all 180 nominal cases. Neither the intermediate integer nor a freshly encoded carrier was used.

A harder test passes the ring to a second copy of the device with a six-turn partner. Directly taking every 64th sample preserved the intermediate winding in only 19/36 cases. The final answer matched in 29/36, sometimes by coincidence. **After a separate local phase-smoothing relay**, 4,096 extra updates preserved both results in 36/36. That shorter time is numerical. A conservative uniform guarantee in [MATH.md](MATH.md) costs 536,870,912 relay ticks. The relay copies the smoothed wave along one axis, combines it with the partner, and starts a fresh instance. No self-reset, passive fanout or continuous stream of independent inputs was established.

## Cost and scope

The literal device stores four real values per square site plus a complex delay ring. It uses synchronized ticks, periodic boundaries, a fixed contact with sine and cosine responses, and enough precision to preserve the narrow return window. At 192×192 it entails **19,931,332,608 site updates** to fill the first guaranteed ring. The memory variables grow over time. A fresh calculation needs fresh input and cleared memories. Two conventional axis scans and ordinary integer arithmetic are much cheaper.

This is an engineered field computation. It does not establish that the project's original collision equation computes a gcd, nor does it demonstrate a physical device. One-way coupling, an externally set clock and a driven output port are real assumptions. The [project's observer audit](../../OBSERVER_AUDIT.md) motivates the broken-coupling controls. [Study 428](../../experiments/428-neighbors/README.md) concerns neighboring measurements, [451](../../experiments/451-fibclock/README.md) illustrates what a clock can supply, and [609](../../experiments/609-product/README.md) studies a different reciprocal blank receiver. The averaging rule belongs to the established [distributed averaging](https://web.stanford.edu/~boyd/papers/avg_metropolis.html) family. No priority or speed claim is made.

## Replay

All launches are generated locally. The external contour comparator is included from the earlier Particle Numbers loop comparison. No project driver or previous evidence file is required.

```sh
python3 -B check.py --replay
python3 -B check.py --literal
```

The first command checks the saved results, independent ray counts, transient updates and a local phase relay, then regenerates the accelerated cases in memory. The second repeats the slow 96×96 physical-space runs. It can take several minutes. Python 3.12 and NumPy 2.3.5 were used.

[Plan](PLAN.md) · [Local model](lattice.py) · [Trials](experiment.py) · [Checks](check.py) · [Full evidence](evidence.json) · [Literal runs](literal.json)

The fast solver diagonalizes the actual nearest-neighbor update and omits modes attenuated below 10⁻²⁴ at the first simulated tick. This is global work performed by the simulator. The physical-space checks use no Fourier transform. In the JSON each output pair gives winding and minimum polygon distance from zero. Null means no reliable reading. The relay sweep and refined out-of-range tests were follow-ups to the initial plan.

**TLDR.** The field adds and subtracts signed local changes. A fixed receiver turns joint returns into a new wave. Measuring its ordinary winding gives the answer within a proved range. The price is a calibrated receiver, a clock, resolution and a long wait.
