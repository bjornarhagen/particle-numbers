# Can the next gate use the wave?

[Follow-up guide](../../FOLLOWUPS.md) · [Sources](../../SOURCES.md#follow-up-methods)

*Particle Numbers · AI-assisted project follow-up. The mathematical arguments here have no formal verification.*

**Yes, under a precise sampling and reset rule.** A fixed
NAND gate accepts two independently prepared wave arrays.
Every 64th complex output sample can go straight to another
gate. There is no intermediate integer, lookup or decision
about which wave to send. We proved this transfer for a
family of inputs and tested it in circuits.

The proposed XOR of the four original products also works.
It has a much simpler explanation. Multiplication already
puts the answer into a cross term and a single coherent
sample can read it before the wait. The more interesting
result is that the separate inputs can be converted to
reusable signals and the next gate can use them.

The receiver, clock, ramps and copying are designed parts of
the calculation. This is a classical driven lattice model.
We have no evidence for a speed advantage, a passive gate,
learning, or a universal physical computer.

## Three different claims

| Test | What went in | What came out |
| --- | --- | --- |
| Special XOR | The original eleven-mode product of two sign factors | 0,1,1,0 after the specified full path |
| Separate sign conversion | Each original factor individually, with one common added mask and wait | A wire carrying 0 for plus or 1 for minus |
| Composable NAND | Two independent wires of possibly very different shapes | A wire usable by another NAND |

The first row keeps the original four launches intact.
The second row needs access to the factors before combining
them. It uses an extra reference. The third row needs no
special factor shape, free evolution or sign labels.

## 1. Reproducing the proposed XOR

Plus encodes 0 and minus encodes 1. With cos φ=4/5 and
sin φ=3/5, each port independently prepares a wave

    Aₛ(x) = 1 + i s (3 cos x + 8 cos(2x+φ))
    Bₕ(x) = 1 + i h 6 cos(3x+φ).

Here x is the marked angle on the circle. The actual
launch is Aₛ Bₕ, formed by pointwise multiplication.
The four products have winding zero, the same pointwise
brightness and the same power in every signed mode.
The independent check recomputes all 21 brightness
coefficients and all 11 powers.

    product → free wait π/2 → directions on the x axis
                                   × two-turn y partner
                                   ↓
                         256 × 256 square
                                   ↓
                    signed edges and local mixing
                                   ↓
                     fixed contact → complex ring
                                   ↓
                        minus-one turn ramp
                                   ↓
                           final winding

The free multiplier is exp(−ij²t) for frequency j. The
receiver sees only the sampled directions. It writes
16,384 successive complex values at one site. The final
ramp multiplies entry j by exp(−2πij/16384).

| Signs | Bits | Winding after free wait | Before ramp | Final |
| --- | --- | ---: | ---: | ---: |
| ++ | 00 | −1 | 1 | 0 |
| +− | 01 | +2 | 2 | 1 |
| −+ | 10 | −2 | 2 | 1 |
| −− | 11 | +1 | 1 | 0 |

The two middle columns explain the result after the fact.
They are never passed to the receiver. In the settled
limit, if a and b are the two signed degrees, the contact
counts simultaneous returns and its winding is
gcd(|a|,|b|), with zero for two zeros. This follows from
the contact equation in [the proof](PROOF.md). For these
four products, a flat y partner gives the same XOR as the
two-turn partner. A one-turn partner makes every answer
zero. The two-turn partner is unnecessary here.

### How little does XOR require?

At the marked origin the launch real part is
1−45.12 s h. A positive reading means XOR is 1.
The two values are −44.12 and +46.12. This needs a
coherent phase reference. Rotating all launches by π
flipped every result of this detector while the ring
answers stayed correct.

A second detector compares the real part of
f(0) conjugate(f(π)) with −726.4384. It gives −784.0384
for agreement and −668.8384 for disagreement. The larger
value means XOR is 1. Overall phase cancels. This detector
still uses two aligned sites and a calibrated threshold.
Brightness and indexed powers alone give identical data
on all four, so any fixed classifier from just those data
gets at most two of four on this balanced test.

There is also an ordinary software shortcut after the
wait. Sum the signed phase cuts on one row and compare
the absolute result with 1.5. The gate does not need
to be simulated to compute this Boolean function.

### Why the same number alone cannot give NAND

The two equal-sign cases have odd degrees −1 and +1.
Any circuit that keeps only degrees and then uses constants,
addition, negation and the settled receiver preserves
agreement of parity. The parity of a greatest common
divisor is the OR of the two input parities. NAND must
separate 00 and 11 by parity. AND must too. Neither is
possible in that restricted circuit. The result leaves
open mechanisms that inspect more than degree.

## 2. Getting a wire from either original input

A wire here is a circular array of 256 nonzero complex
samples. Connect consecutive samples by straight lines.
The bit is the winding of that polygon, either zero or one.
Each shortest phase change must be at most .49 turn in
absolute value, including the closing edge. This condition
is a promise about the signal. No gate measures a global
winding to decide whether to accept it.

Both original factors start at winding zero. We found a
common converter by exploring simple masks after the
[initial plan](PLAN.md). Multiply **each separately**
by the same fixed wave

    E(x) = 1 + (7/8) sin x − i cos x

and let it evolve freely for π/2. For either factor, plus
becomes a zero-turn wire and minus becomes a one-turn wire.
Integer contour certificates cover every point of the
circle, with field magnitude above .25 at the read. They
also justify transfer to 256 samples. The mask is nonzero
at launch and fixes a spatial reference. Preparing it costs
a multiplication and three spectral coefficients per port.
One common mask can be distributed to both.

| Input port types | NAND with the chosen mask | With 7/8 replaced by 1/2 |
| --- | --- | --- |
| A,A | 1,1,1,0 | 1,1,1,1 |
| A,B | 1,1,1,0 | 1,1,1,1 |
| B,A | 1,1,1,0 | 1,1,1,1 |
| B,B | 1,1,1,0 | 1,1,1,0 |

The weaker mask makes **both signs of A wind zero**.
The B converter still works, as can also be shown by
hand. Skipping the wait makes every port pairing output
four ones. These controls help locate exactly where the
sign-to-winding conversion happens. We do not claim the
new converted inputs retain the shared spectral powers of
the original four products.

## 3. What the NAND gate does

A fixed minus-one ramp turns a bit x into degree x−1.
Use one input on each axis of the square. The possible
degrees are now −1 and 0. The contact makes one turn if
either is −1, zero turns if both are zero. That is NAND.

    def nand(left, right):
        a = directions(left)  * minus_one_ramp
        b = directions(right) * minus_one_ramp
        square = outer_product(a, b)
        ring = fresh_receiver(square, fixed_schedule)
        return ring[::64]

The next gate receives actual complex samples. This is
the only conversion between stages besides the next
gate's ordinary normalization. For NOT use a flat zero
second axis and put the minus-one ramp only on the first.
For OR remove both ramps. For AND add one turn to each
input and subtract one from the output.

| Inputs | NOT first | OR | AND | NAND | XOR via four NANDs |
| --- | ---: | ---: | ---: | ---: | ---: |
| 00 | 1 | 0 | 0 | 1 | 0 |
| 01 | 1 | 1 | 0 | 1 | 1 |
| 10 | 0 | 1 | 0 | 1 | 1 |
| 11 | 0 | 1 | 1 | 0 | 0 |

### Why this goes beyond four examples

The proof covers every pair of wires satisfying the
interface. Mixing removes shape differences from the
currents up to a bounded error. The resulting complex
curves stay away from zero. For all these gates, including
the special XOR output, even errors of up to 1/8192 in
complex magnitude at each output sample, **including**
settling error, preserve the transferred bit and the
.49-turn promise. This covers all 64 transfer alignments.
See [sections 1–4](PROOF.md#1-what-enters-the-receiver).

The analog output shapes do retain some extra information.
For example, NAND(0,0) and NAND(0,1) both encode 1, but at
the ideal half-lap sample their real values are D−4 and
D−2 respectively, with D=1/1024. The next gate tolerates
that difference. A contour number alone does not describe
everything available to a different detector.

## 4. Feeding actual outputs into another operation

Both two-stage chains passed all eight input triples.
The two columns below also came from an independent
tick-by-tick calculation. It reads the winding only at
the very end.

| x y z | NAND(NAND(x,y),z) | NAND(special XOR(x,y),z) |
| --- | ---: | ---: |
| 000 | 1 | 1 |
| 001 | 0 | 1 |
| 010 | 1 | 1 |
| 011 | 0 | 0 |
| 100 | 1 | 1 |
| 101 | 0 | 0 |
| 110 | 1 | 1 |
| 111 | 1 | 1 |

Separately converted A,B inputs followed by NAND and
a second NAND with converted A also passed all eight.
For a circuit with branching, use the familiar four-gate
XOR connection

    shared = nand(x, y)
    left   = nand(x, shared)
    right  = nand(y, shared)
    answer = nand(left, right)

The harness crossed all four bit pairs with four independent
shape choices on each port. These were a smooth ramp, a
rippled phase with variable amplitude, a nearly alternating
phase and one concentrated .4-turn step. All 64 circuits
passed. The largest measured step on any generated link
in that test was .212 turn rounded up. A further 48
deterministic tests varied transfer offset, scale and
a structured complex error. All passed. These counts
describe a test grid, with no statistical independence claim.

### A failed prediction

The plan suggested multiplying ordinary wires on **one**
axis, adding a two-turn partner, and subtracting one turn
from the output. It gave XNOR on smooth inputs. The
arithmetic is gcd(x+y,2)−1. A fixed extra turn on the
first axis repairs the smooth case. But two .4-turn steps
can add to .8, which the local sensor sees as −.2. The
corrected shortcut then failed on all four bit pairs of
that shape. The four-NAND circuit keeps the large steps on
separate axes. This failure is why well-behaved intermediate
signals matter.

## 5. Other ways to break it

| Change from the nominal test | Observed result in 00,01,10,11 order |
| --- | --- |
| Special XOR with no free wait | 1,1,1,1 |
| Wait shorter by .01 | 0,1,0,0 |
| Wait longer by .01 | 0,0,1,0 |
| Shift only factor B by .5 radian | 1,0,0,1 |
| 32-site source grid at marked origin | 0,0,0,0 |
| Same grid moved by a quarter cell | 0,1,1,0 |
| First receiver tick 32768 instead of 524288 | −1,−1,−1,−1 |
| Replace signed cuts by unsigned counts | −1,−1,−1,−1 |
| NAND with .01 turn of uniform old x memory | 0,1,0,0 |
| NAND with .001 uniform x current bias | 0,1,0,0 |

The −1 results are invalid Boolean outputs. Errors need
not get worse monotonically. Both free-wait offsets of
.05 happened to restore the special XOR table. The input
proof guarantees offsets up to .0001. All tested 128- and
256-site source grid alignments passed. An exact antipodal
edge was rejected as ambiguous.

For a **transfer** failure, the first NAND of 0 and 1
produced a one-turn ring. Taking 32 equally spaced samples
at a half-cell offset lost the turn. A second NAND with
1 then gave 1 instead of 0. Checking only that the new
sample steps look small cannot detect a turn already lost.
For ideal NAND alone, at least 101 equispaced samples are
needed to guarantee the degree for **every** angular offset.
This is a geometric bound on the output ellipse. It is
neither a general digital lower bound nor a promise for AND.
Indeed 128-site transfer lost the degree in 9 of 16 AND
tests. All 256-site transfer tests passed for each of NAND,
AND and the special XOR, including all register offsets.

## 6. What we supplied and what it costs

| Component | Supplied resources or rule |
| --- | --- |
| Encoding | Two independently chosen signs on fixed shapes, or two prepared wires. The original pointwise product itself introduces the sign product. |
| Reference and alignment | Marked sites, a common direction around each axis, fixed phase ramps and, for separate sign conversion, the extra mask. Free propagation uses a common π/2 wait. |
| Sensor and coupling | Normalize, distribute two length-256 vectors to a 256² grid, multiply at each site, compare adjacent directions with a signed half-turn rule. |
| Local state | Two real currents and two real memories per site. Each tick averages neighbors and adds a current to memory with gain 1/16384. |
| Contact and clock | One site uses sine, cosine, products, gain 1/32 and offset 1/1024. Store 16,384 consecutive complex values after waiting 524,288 ticks. |
| Transfer and copying | Take every 64th complex sample. Four NANDs use three serial layers, two gates in parallel in the middle, and copies of the original inputs and first output. The inputs must be held until needed. |
| Readout and reset | Count winding for the final reported answer. In the tests each stage starts with fresh currents and zero memory. The output buffer can be overwritten. The model supplies no autonomous reset or copying power source. |

For a literal square, 4×256² real state entries and
2×16,384 real ring components total 294,912 real values.
At eight bytes each this is 2.25 MiB before inputs, buffers,
fanout and simulation overhead. The final sample occurs
after 540,671 transitions, about 35.4 billion site updates
per gate. The faster simulation uses spectral propagation.
For the step sensor on these separable inputs two one-dimensional
local stencils also suffice. Neither the square nor its
clock is a lower bound on computation.

A program can sum the signed steps of the two ramped input
wires and compare their total with −.5 to get NAND in linear
time. A still simpler detector with access to the original
two sign ports can read their imaginary signs at the origin.
These comparisons return bits directly. They do not write
a reusable complex ring unless an encoder is added.

There is no energy budget in the receiver equations. The
contact is one-way, the register is actively overwritten,
and copies are assumed. An overall size or energy advantage
cannot be inferred. The precise result is closure of this
wire interface under the specified mathematical gates.

## 7. Verification and provenance

The starting point was the proposed XOR for the four
eleven-mode launches in the earlier indistinguishable-waves
review. The preceding internal loop reader supplied the
sensor, diffusion, memory and contact. Studies 675 and 677
supply the free law and motivate checking shape information.
The separate mask and the extra-ramp shortcut were explored
after the [plan](PLAN.md). The unshifted shortcut's failed
prediction triggered the first test assertion. The
results retain that calculation as “unshifted” and
test the extra ramp separately as “xor”.

Ordinary neighbor averaging is closely related to
[Xiao, Boyd and Lall on distributed average consensus](https://web.stanford.edu/~boyd/papers/avg_metropolis.html).
The [four-NAND XOR connection](https://www.engr.newpaltz.edu/~bai/CSE45230/ch02.pdf#page=43)
is standard digital logic. The question tested here is
whether this receiver and a specific wave interface actually
carry the required signals through those connections.

Run in this directory with Python 3.12, NumPy and assertions
enabled. All four scripts write only to standard output.
For the numerical runs the recorded environment used one
OpenBLAS and one OpenMP thread.

    python3 -B gates.py
    python3 -B certify.py
    python3 -B check.py
    python3 -B chain.py

* [gates.py](gates.py) and [results.json](results.json) cover
  the full sampled launch and square, accelerated recurrence,
  gates, controls and raw transfer. Shape indices 0 through 3
  follow the order in section 4. Converter port IDs 0 and 1
  mean A and B. Grid offsets are 0, .25, .5 and .75 cells.
* [certify.py](certify.py)
  uses integer arithmetic for continuous source winding and
  clearance. [PROOF.md](PROOF.md) gives the arguments.
* [check.py](check.py) independently expands the launch, checks all powers and lags and compares
  angular formulas. A full 40² cut-sensor stencil and a
  256-site per axis full-step reduction each run every tick.
  All four contact traces matched the settled prediction to
  within 10⁻⁷. Transient checks at ticks 3, 127, 1024 and
  8192 also passed. The 40² check uses the marked origin.
  It does not guarantee every alignment there.
* [chain.py](chain.py) independently propagates both layers using the full-step reduction at
  256 sites. This uses actual neighboring updates for both
  currents and memories. The first layer has no decoder.
  Only the final polygon is scored by ray crossings.

**TLDR.** The special XOR replicates, and a much simpler
detector also solves it. Separate sign waves can enter the
same NAND gate through a common mask. That gate can drive
another gate without reading an intermediate bit. The
proof depends on adequate sampling, fixed preparation,
synchronization, copying and fresh receiver state.
