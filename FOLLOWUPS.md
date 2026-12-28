# What can the next observer tell?

[Overview](README.md) · [Numbered studies](EXPERIMENTS.md) · [Sources and related work](SOURCES.md#follow-up-methods)

These follow-ups sit outside the numbered experiments. Particle Numbers used substantial AI assistance. Lean checks the shared-measurement existence theorem. The estimates, receiver designs and gate experiments rely on written arguments, integer checks and simulations. The scripts use Python 3.12 with NumPy 2.3.5 and assertions enabled. Run each command inside its linked folder. The project uses separate calculations as internal checks.

## One observation, many futures

[Study 677](experiments/677-reach/proof/) asks what a single winding of zero leaves open. Now keep two more things identical across launches. Measure brightness at **each marked position** and power at **each signed frequency**. Could the future still differ?

* [Examples and first argument](followups/waves/) give three distinct answers at K = 3 and four at K = 5 at selected waits. The coefficients differ. The two measured arrays agree. Compare `python3 -B verify.py` with [results.csv](followups/waves/results.csv), then run `python3 -B check.py` and `python3 -B third.py`.
* [The clock audit](followups/clock/) gives a second argument for a stronger claim. For any fixed wait outside π times the integers and any positive integer N, a sufficiently wide finite band admits one observation shared by launches that attain **at least** every integer from −N through N. The band, observation and launch family may depend on the requested interval and wait. The [second proof](followups/clock/PROOF.md) gives a sufficient band bound. Run `python3 -B -I exact.py` and the other [audit commands](followups/clock/AUDIT.md#independent-computations).
* [The Lean proof](followups/shared/) checks the qualitative interval using one sign per site and a different argument for counting turns. At π/2, identical measurements can belong to three launches giving −1, 0 and 1. A deterministic predictor given only the wait, band and both measurements cannot always succeed. Each full wave still evolves deterministically. The formal result allows a band that grows with the question. It gives no practical precision or bandwidth budget.

There is no contradiction with the fixed-band limit. For K > 0 one class cannot reach **both** −K and K. Those extremes require opposite inequalities between the magnitudes of the two edge coefficients. Free evolution preserves each magnitude. At a multiple of π the wave merely shifts, so only zero follows zero. A large sample count alone can mislead. In the audit a 6,144-edge polygon gave −1 on a zero-winding launch. Neither argument gives a universal margin against measurement error.

## What the detector supplies

The two loop readers take a periodic square of directions. Their guarantees require resolved changes of less than half a turn on every relevant edge, side length 3–256 and signed axis windings from −32 through 32. They are designed to write the greatest common divisor of those windings onto an output ring, with zero for the pair (0, 0). Counting visible components without signs is a different operation.

| Model | Supplied resources | Check that matters |
| --- | --- | --- |
| [Clocked loop reader](followups/loops/) | Signed local crossings, neighbor averaging, growing memory, one contact and a 16,384-sample ring. The contact tests for simultaneous returns. | Two inputs with nine visible loops give 3 and 9. Discard signs and both give 9. Disconnect neighbors and both give 0. |
| [Sampled logic](followups/logic/) | Two nonzero 256-sample wires, winding 0 or 1, steps at most 0.49 turn including the seam. Ramps, phase references, copying, a common clock and fresh receiver state are supplied. | Every 64th output sample feeds the next NAND. The special four-product XOR also has a much simpler explanation. One coherent sample of the launch already reveals its cross term. |
| [Stationary receiver](followups/spatial/) | Hold the square fixed. Accumulate signed steps on one row and one column, then compare two aligned spatial patterns. The output has 65 sites. | The signed-pair sweep covered all 4,225 pairs. Shifting just one carrier a quarter turn without a reference copy left 2,993 correct. A common shift preserved all 4,225. |

The clocked device has to wait for mixing and store a full lap. The stationary receiver needs time to settle and a calibrated common origin. Its 65-site minimum concerns winding measured by shortest turns between samples for outputs through 32. A different readout need not have that cost. The logic experiment uses the clocked device with a specific interface. Passing its signal forward does not demonstrate that an arbitrary wave of the right winding can replace it.

## When can one gate feed another?

The next two models both encode a bit as the winding of a polygon. A wire carrying 0 makes no net turns. A wire carrying 1 makes one positive turn. NAND returns 0 only when both inputs are 1.

| Model | What works | What can fail |
| --- | --- | --- |
| [Three-arrow adder](followups/triangles/) | Three arrows per **wire** suffice. A 36-gate model passed all 512 combinations of two four-bit inputs and a carry in each of three passes. | Each input must stay put until read, or the device must align the frames. Three arrows are only the interface. Each basic gate uses 17 writable cells. |
| [Continuous interaction](followups/continuous/) | Driven local equations combine two neighboring rotations per edge. A 150° reference gives NAND. Changing it to 120° gives NOR. | The inputs need time to settle through the circuit. In the two-stage test 123 of 126 final outputs were valid at model time 64 and all 126 at 128. This gives no universal deadline. |

**Which moment did we read?** In the [rotating example](followups/triangles/README.md#what-time-does-the-answer-describe), every snapshot has two ones. The unbalanced receiver reads three different frames and outputs one instead of zero. Keeping one frame intact fixes that mismatch. A camera moving with the pattern sees a constant direction on the rotating input. Under that convention the inputs read 0 and 1, so NAND gives 1. The receiver happens to agree in this case. It skips the changes between frames.

The [diagram](followups/continuous/triangles.png) shows how the output geometry implements a decision. The main model evolves continuously in time on discrete sites. The [continuous-space extension](followups/continuous/MATH.md#9-separate-extension-to-continuous-space) assumes access to derivatives and boundary data. Only its stationary integral was tested numerically.

## Replaying the receivers

* In [loops](followups/loops/), run `python3 -B check.py --replay`. Use `python3 -B check.py --literal` for the two longer local updates.
* In [logic](followups/logic/), run `python3 -B gates.py`, `python3 -B certify.py`, `python3 -B check.py` and `python3 -B chain.py`. Separate shape checks from the four prepared products and the circuit tests.
* In [spatial](followups/spatial/), run `python3 -B check.py --replay` and `python3 -B slim.py --check`.
* In [triangles](followups/triangles/), run `python3 -B tests.py`, `python3 -B audit.py`, `python3 -B relax.py` and `python3 -B handshake.py`.
* In [continuous](followups/continuous/), run `python3 -B check.py --replay` to regenerate all three comparisons in memory.

These are models of a chosen computation. Preparing, copying and measuring the inputs is part of the work. A direct program using the same information is an important comparison. No conclusion about hardware performance follows.
