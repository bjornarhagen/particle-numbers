# A three-arrow NAND that can feed another gate

[Follow-up guide](../../FOLLOWUPS.md) · [Methods and credits](../../SOURCES.md#logic-and-timing) · [Equations](MATH.md)

*Particle Numbers · AI-assisted modeling, written arguments and computational checks. No Lean proof for these gates.*

**Three arrows can carry one bit between gates.** For a held pair of inputs this receiver computes NAND. It gives 0 only when both bits are 1. When one triangle keeps rotating, the receiver can mix samples from different frames. Its answer can then disagree with the NAND of every simultaneous pair. We tested two ways to preserve a frame.

The fixed bias is a backward rotation of 1/3 turn at
the start of each receiver chain. Applying it to the three input arrows first
can change the bit. We reproduced the proposed counts,
then connected 36 gates into a four-bit adder. It passed
every input, including reuse without clearing the cells.
All intermediate links carried arrow triples.

## The experiment in programmer terms

A wire is an ordered triangle of three nonzero complex
numbers. Connect the tips with straight lines and count
turns around zero. A bit is zero turns or one positive turn.
An edge through zero is invalid. The standard outputs are

| Bit | Angles in turns | Picture |
| --- | --- | --- |
| 0 | 0, 0, 0 | → → → |
| 1 | 0, 1/3, 2/3 | → ↖ ↙ |

Input triangles may have very different shapes and sizes.
They need not match these pictures. A settled finite gate **restores**
one of these two output shapes. Three is the minimum number
of samples for this straight-line winding interface. Two
arrows would trace the same segment out and back.

Each channel reads the three edges **including the closing
edge**. A local test emits a signed cut when the shortest
step crosses the reference direction. Feed the cuts through
a line of cells that rotate the preceding arrow by one
third of a turn forward, backward or not at all. The last
rotation becomes a repeated step on a second line.

    input A → 3 edge cells → copies and carrier ─┐
                                               ├→ 3 local output cells
    input B → 3 edge cells → copies and carrier ─┘

The two carriers meet at each output site. The receiver
checks a determinant, chooses the faster local phase change
and reverses a negative direction. No table of correct
answers enters these updates. Three output cells supply
the next gate's three input samples directly.

### What was already built in

A zero-turn input starts with a bias of −1/3 turn and the
three cuts add no net rotation. It produces an active
backward carrier. A one-turn input cancels the bias. Its
carrier is flat. Either active carrier makes the output
a forward turn. Only two flat carriers give zero.

The faster-channel choice therefore implements OR on two
inverted activity flags. The orientation reversal writes
the standard positive turn. **The determinant always passes
on settled Boolean inputs.** Bypassing it preserved all
38,809 late-bias answers. It still rejects 8 of the 81
possible local carrier configurations at the last site
during arbitrary transients. Picking the slower channel
gave 29,345 exact answers. Omitting the reversal gave
only 784.

There is a cheaper Boolean baseline. Start a flag at true
and toggle it on each nonzero cut. OR the two terminal flags
and select a fixed output triple. Direction is irrelevant
to parity. One bit per independent terminal summary is
both sufficient and necessary when the partner is unknown.
This restricted lower bound says nothing about the minimum
size of a physical gate.

## What the exhaustive tests found

Use directions (0,i,j) in fifteenths of a turn, i,j=0…14.
There are 169 valid zeros and 28 ones. The other 28 triangles
turn backward. We score **all three output arrows**, including
orientation and phase at the marked starting point.

| Test | Correct canonical triples |
| --- | ---: |
| Early bias, subtract k/3 at sample k | 13,993 / 38,809 |
| Late bias, start each chain at −1/3 | 38,809 / 38,809 |
| NAND of that result with either standard third bit | 77,618 / 77,618 |
| XOR built from four late NANDs | 38,809 / 38,809 |

The early rule changes a step smaller than −1/6 turn
into a jump past the half-turn limit. The sensor follows
the short direction instead. On (0,3,0) with (0,5,10),
early bias returns zero instead of one. Exactly 132 zero
triangles become indistinguishable from ones to this
receiver. Nine others wrap twice but still give the right
Boolean response. The [counting proof](MATH.md) explains
all four totals.

An independent implementation used actual complex rotations
and shortest relative angles in place of cut codes. It
also checked 10,000 irregular, separately rotated and
scaled pairs. The largest error from the intended unit
arrows was below 1.3×10⁻¹⁵. These deterministic tests
supplement the proof for arbitrary fixed valid triangles.

## Reuse and arithmetic

The basic implementation lets a cell overwrite itself
whenever it can read its current parents. A fair round
means every cell has updated at least once. There is no
round counter inside a gate.

* From arbitrary legal stale data, seven fair rounds per
  gate layer suffice once inputs are held. A reverse update
  order needed all seven. A missing update blocked recovery.
  Restoring it recovered the correct output without reset.
* A live XOR circuit passed 15,360 held tests across
  dependency order, reverse order, shuffled updates and
  simultaneous updates. States carried over between frames.
* A 36-NAND ripple adder added two four-bit numbers and
  a carry input. All five output wires matched for every
  one of the 512 inputs in each of three passes. The first
  used simultaneous updates. Two more used shuffled
  schedules and new shapes without clearing the old state.
  The longest path has 12 gate layers, so 84 fair rounds
  suffice. The passes reuse the same arithmetic cases.
* A separate two-stage simulation used continuously relaxing
  complex cells with rates between 1 and 2. Each input port
  also got a fixed 1/6-turn rotation to keep nearly settled
  arrows off the cut. With disk-bounded initial states the
  proof gives error below .046 after 20 model time units
  per layer. Three integration step sizes agreed within
  1.3×10⁻¹¹ at frame endpoints. Early traces differed by
  as much as 1.079. We rely on the bound for late readings.

## What time does the answer describe?

Suppose a one-turn wire rotates by a third turn between
updates. It always encodes one. Its sole cut cycles along
the three edges. The chain samples the first cut two
updates before the last one. It can therefore collect
three cuts or none instead of one. Either total acts as
zero modulo three.

Here is one cycle from [the test](tests.py). Each row is a snapshot. The three bold entries are what one delayed read collects, one from each row. A 1 in this table means an edge crossed the reference direction.

| Frame | Edge 0 | Edge 1 | Edge 2 | Snapshot total |
| --- | ---: | ---: | ---: | ---: |
| 0 | **1** | 0 | 0 | 1 |
| 1 | 0 | **1** | 0 | 1 |
| 2 | 0 | 0 | **1** | 1 |

That diagonal totals three. Starting the read one or two ticks later gives zero. Both totals cancel modulo three in the receiver. Hold the other input at one. Every simultaneous pair asks for NAND(1, 1) = 0. All **74 of 74** tested outputs after the pipeline filled were 1. The [recurrence](MATH.md#5-a-constant-bit-can-still-defeat-a-moving-receiver) explains why the disagreement can persist.

**What would a moving camera see?** In the [arrow table](MATH.md#5-a-constant-bit-can-still-defeat-a-moving-receiver), read site 0 in frame 0, site 1 in frame 1 and site 2 in frame 2. Return to site 0 when the cycle repeats. Every sample points in the same direction, 20 thirtieths of a turn. This path reads 0, so NAND with the stationary 1 gives 1. The delayed receiver gives that answer too. It counts three spatial crossings on this diagonal and drops multiples of three. It never checks the changes between frames, so the agreement alone does not make it a moving camera.

Even arbitrarily small
changes of the reference direction across the cut can
defeat an individually scheduled reader. A bit that stays
constant need not provide a consistent reading.

There is a broader obstruction. If an observer sees just
one edge at a time, a changing zero can imitate any observed
edge of a fixed one. Duplicate one observed endpoint at the
third site and the triangle winds zero. The proof in
[MATH.md](MATH.md) specifies exactly which changes are
allowed. It does not apply to simultaneous snapshots.

### Two remedies with distinct costs

| Protocol | Measured result | Additional assumption |
| --- | --- | --- |
| Matched delays | 11,712 / 11,712 streamed NAND frames and 6,144 / 6,144 streamed XOR frames | A shared tick, fixed delays and aligned copies |
| One tagged request at a time | 2,048 / 2,048 XORs | Stable input through acknowledgment, reliable tags and atomic local updates |

The delays make every gate use cuts from the **same**
input frame. NAND then takes seven ticks, XOR takes 21,
and both accept a new frame every tick after startup.
The unbalanced NAND missed 7,612 of the same 11,712
frame comparisons at that latency.

The other protocol uses one control bit per cell. Toggle
the request, then let each cell change its tag and data
once all its parents have the new tag. The source holds
the frame through completion of all three final arrows.
This needs no common tick. A blocked cell stalled completion.
Releasing it worked. Corrupting one tag let the circuit
acknowledge a wrong XOR. Data can be stale at startup.
The control tags must start consistently.

## Costs and limits

| Resource | What the model supplies |
| --- | --- |
| Basic NAND | 14 internal cells with three possible angles each, plus three output cells with four possible arrows each including the transient reject arrow. A straightforward two-bit code per cell takes 34 bits. |
| Coupling | Two three-edge sensors, two fixed biased anchors, two fixed carrier origins, directed links, three local selectors with determinant and orientation tests. |
| Arithmetic | 36 gates use 612 writable cells. Outputs can be read by multiple consumers. No physical amplifiers, route delays or copy power are modeled. |
| Delayed XOR | Four 25-cell gates plus 42 stored input directions for the two seven-tick bypasses. |
| Tagged XOR | Four 17-cell gates, 68 control bits, one common request bit, 124 parent-tag connections and a final three-tag check. Each transaction needs 68 successful local writes. |
| Continuous NAND | 17 complex driven cells plus input reference rotations. Dissipative relaxation replaces overwriting. The numerical integration clock belongs to the simulator. |

The 34-bit figure excludes inputs, comparators, wiring,
arithmetic and control. The code uses wider integer arrays
for convenience. The canonical one survives angular errors
strictly below 1/12 turn per site. Equality can create a
tie. Arbitrary valid input shapes have no uniform positive
noise margin. Fairness provides no wall-time guarantee.
This is a calculation built from a chosen encoding, directed
updates and an explicit selector. We have no evidence for
a speed or energy advantage.

## Reproduce

See the [initial plan](PLAN.md) and [proofs](MATH.md).
Run these programs in this directory with Python 3.12,
NumPy and assertions enabled. They write only to standard
output. The seeds and schedules are in the programs.

| Command | What to check |
| --- | --- |
| `python3 -B tests.py` | [Cell tests](tests.py) with [local rules](cells.py). Look for 38,809 late-bias matches, 74 disagreements and three passes over all 512 adder inputs. |
| `python3 -B audit.py` | [Geometry check](audit.py). Compare 13,993 early and 38,809 late matches. |
| `python3 -B relax.py` | [Relaxation](relax.py). Compare early differences with endpoint errors across step sizes. |
| `python3 -B handshake.py` | [Tagged circuit](handshake.py). Look for 2,048 correct transactions and the corrupt-tag failure. |

The [sampled wave logic study](../logic/) supplied the NAND question
and the [spatial receiver](../spatial/) supplied the prefix,
copy, carrier, contact and relaxation rules. The proposed
three-arrow calculation supplied the replication targets
and bias comparison. The matched delays, adder and control
tests extend that question. The tagged protocol uses the
established idea of transition signaling described in
[Ivan Sutherland's Micropipelines](https://arc.cecs.pdx.edu/wp-content/uploads/2023/04/Sutherland_Micropipelines_TuringAward_ACM_1989.pdf#page=4).
Our test allows only one outstanding frame.

**TLDR.** Three arrows can carry a reusable NAND through
a simulated circuit. Put the bias in the receiver.
Hold a frame until it has been read, or pay to align
the samples. With mixed frames, the output can disagree indefinitely with the NAND of two simultaneously observed bits.
