# When can you throw away the wave?

**It depends on what you do next.** On a free ring, two
waves that each read zero can give +1 and −1 after the
same operation with the same partner. They even start with
identical brightness at every position and identical power
at every frequency. At multiples of π the starting winding of the combined wave
predicts its later winding under free motion.

This tests the idea that an integer could be a projection of
something richer. We chose a representation and can say
exactly what it forgets. The results give no evidence that
ordinary integers have internal motion.

[Study 677 in Lean](experiments/677-reach/proof/) checks what can follow zero in a fixed band. The [shared-measurement proof](followups/shared/) also fixes brightness at each point and power at each signed frequency. It allows the band to grow with the requested interval and the wait. The [quantitative estimates](followups/clock/PROOF.md) are separate written arguments.

## Think of a cached value

Imagine replacing a whole object with one integer before
you know the next input. Call that integer P. A safe
replacement must pass this test for **every** allowed pair
of objects and every partner.

    if P(A) == P(A2):
        assert P(operation(A, B)) == P(operation(A2, B))

If the partner is also stored as an integer, apply the same
test to it. When both tests hold, any representatives of
the two numbers give the same answer. When a single test
fails, no program given just those two integers can always
be right. To reuse the result, we also need the next state
to stay in the family covered by the test.

For a familiar example, the last digit is enough to calculate
the last digit of a sum. It fails for integer division by two.
12 and 22 both end in 2, yet their halves end in 6 and 1.

## One view of many waves

Our object is a complex wave on a ring. Walk around the ring
and trace the tip of its arrow in the plane. P counts how
many times the tip goes around zero. Counterclockwise is
positive. A curve through zero gives no reading. A reading
of zero means the curve has zero net turns.

Keep this view fixed. Use the [free equation](experiments/201-movies/)
already in the project. Each frequency j rotates in time
by the angle −j²t. A full revival takes 2π model time units.
The same equations can be run as ordinary complex arithmetic.
These are mathematical experiments with ideal observations.

### When addition works

Multiply the two arrows at each position. Their angles add,
so their windings add. This part is built into our choice of
operation. Then let the product evolve.

* With at most two frequencies in the product, the pattern
  simply moves around the ring and rotates as a whole.
  The sum stays correct at **every wait**.
* With any number of frequencies, a wait of π moves every
  value to the opposite side of the ring. At 2π every value
  returns. Addition still works at all multiples of π.
* At **every other wait** a product with three frequencies
  can defeat any number-only rule. The effect already occurs
  with partner 1, which leaves the incoming wave untouched.

[674](experiments/674-closure/) gives the short derivation.
It also shows two initial ones becoming one and zero with a
common clock. Some internal differences never matter. Shifting
the spatial origin or rotating the whole input by a common
angle cannot affect any subsequent winding under this free
evolution and a sequence of pure winding partners.

### A fixed partner that reveals a hidden sign

Now change the operation to adding the two waves before a
quarter-period wait. Keep the same ring, dynamics and P.
Choose a constant partner 1/2 and two possible first waves

    A = 1/2 + i (2 sin x + sin 2x)
    B = 1/2 − i (2 sin x + sin 2x).

Both lie on a vertical line to the right of zero. The
partner shifts the line to the right by another 1/2.
The brightness of each point is its squared distance from
zero, equal in the two cases. The only change is a sign.

After a quarter period the frequency-one part has turned
through a right angle. The frequency-two part has turned a
full circle. The first result is

    1 + 2 sin x + i sin 2x.

Where does its path cross the negative real axis? Only at
x=3π/2. There it crosses downward, for **one positive turn**.
The second curve traverses the same path in reverse, for
**one negative turn**. Nobody measures the sign to choose
the operation.

One extra bit suffices for this pair. A brightness measurement
at the marked position x=π/2 one twelfth of a period after
launch gives 7 or 3. The midpoint 5 separates the two.
It predicts every later quarter-period reading if the clock
is known. At launch the same sensor gives 5 for both.

The motion is surprising between readings. The wave ending
at +1 first goes to −1 and returns to zero turns. The
[three intermediate changes](experiments/675-masks/#a-wrong-way-turn-between-readings)
follow from a polynomial sign test. A weak cubic force and
small timing and preparation errors still preserve the
[opposite final answers](experiments/677-reach/#separate-check-with-a-weak-nonlinear-force).

### What can the hidden detail compute?

In a [second preparation](experiments/675-masks/) the first
wave carries a row of signs. The partner selects positions.
Both inputs always have winding zero. The same coherent sum
and quarter-period wait give the sum of the selected signs
as a winding. For example

    signs       +1  −1  +1  +1
    partner      1   0   1   0
    result      +2

The partner can select just one position. Thus a summary of
N signs that must answer **every** possible partner needs all
N bits. If the only partner selects everything, the number
of positive signs is enough. We verified every pairing
through five positions. The calculation applies to any N.

We designed the profiles so selected parts trace full circles.
The phase separation follows from the equation. The partner
is an additional input, and the readout must resolve the
circles. An array of signs and a mask do the same job directly.
A short evolution time alone establishes no speed or energy
advantage.

## How much should a predictor keep?

| Question | Exact result under the stated conditions |
| --- | --- |
| At most two frequencies in each successive product, as with a two-mode wave and pure winding partners | Keep only the current winding. |
| The opposite signs above | One extra bit resolves the ambiguity. |
| The [tuned three-frequency family](experiments/676-sectors/) at steps of π/4 | With known carrier, one extra bit or one previous winding suffices. With unknown carrier, two extra bits or two previous windings suffice. |
| Same family with an irrational step relative to π | With known carrier, L distinct futures per current label for L readings including now. No fixed number of bits covers every horizon. |
| [All waves from −K to K](experiments/677-reach/) at any fixed wait outside π times the integers | A starting zero permits all 2K+1 integer answers from −K to K. |

The last row is a sharp mathematical bound. For example,
at K=8, **one and the same starting label permits 17 later
answers**. The construction specifies a different initial
wave for each answer. It does not let one wave give 17
answers at a single time. In this construction, higher targets can require finer
preparation, spatial observation and timing.
The extra bit in the three-frequency case also has limits.
Changing the shape breaks the one-previous-reading shortcut.
A clock offset in 676 broke the four-state prediction on
the seventeenth step.

## What was already known?

* [58](experiments/58-multiplication/) separated multiplying,
  composing and adding waves. [93](experiments/93-shadows/)
  changed the view of the same state. [96](experiments/96-triples/)
  and [156](experiments/156-persist/) already showed how a
  hidden difference can matter to later winding in damped
  equations. [97](experiments/97-bispectrum/) through
  [99](experiments/99-memory-ring/) investigated richer
  measurements of the inputs.
* [585](experiments/585-reversal/) and
  [599](experiments/599-fronts/) asked what another field
  can distinguish. [Identity](IDENTITY.md) covers those
  interactions. Here the observer stays fixed and the rich
  state itself continues to evolve. [Storage costs](REPRESENTATIONS.md)
  still apply.
* The general question of closing a dynamical law on a
  reduced description is established. [Horstmeyer and
  Atay](https://arxiv.org/abs/1607.01237) study exact
  lumpability for smooth vector fields. Here we directly test
  discrete observations with a winding that fails at zeros.
* [Robinett](https://arxiv.org/abs/quant-ph/0401031) reviews
  wave packet revivals. [Bera, Ghosh, Salasnich and Roy](https://arxiv.org/abs/2101.05991)
  study fractional revivals in a ring waveguide. Our even
  and odd split is a simple fractional revival.
* [Shkarin](https://arxiv.org/abs/1209.1225) discusses
  distinct states with identical position and momentum
  distributions. Our two-sine pair uses the analogous
  phase ambiguity on a circle. The repeated binary readings
  also connect to [Rote's rotation codes](https://page.mi.fu-berlin.de/rote/Papers/abstract/Sequences%2Bwith%2Bsubword%2Bcomplexity%2B2n.html).

The project-specific results concern this readout, explicit
preparations and their prediction costs. We make no claim
of priority for the general ideas.

## Reproduce the tests

Each [study](EXPERIMENTS.md#when-is-the-number-enough) includes
a plan, a driver, independent checks and saved tables. Start
with the example of two visible zeros.

    python run.py 675
    python -B experiments/675-masks/check.py --details

The first command creates fresh results under the build
directory. The second verifies the saved results. The proofs
concern the model. The trials check computations and specific
examples. They are not measurements of physical particles.
