# What fits in a wave?

**A winding with 65,536 possible values
carries at most 16 bits.** A field with
that winding can contain much more, but
someone must also specify its amplitudes,
phases, shape and motion. An exact real
number has no finite general storage cost.

[Study 546](experiments/546-density/)
compares concrete formats. Suppose we
already know a complex vector representing
16 qubits. There are N=65,536 amplitudes.
We give each real component 16 bits. The
table counts payloads, assuming the format,
system size and scale are shared.

| Representation | Bits | What must be supplied |
| --- | ---: | --- |
| Unsigned label | 16 | One integer from 0 to 65,535 |
| Complex scalar | 32 | Two real components |
| List of K occupied winding modes | 17 + 48K | Length, indices and complex amplitudes |
| Dense state vector | 2,097,152 | All N complex amplitudes |
| Ring at launch with prescribed velocity | 2,097,152 | N complex samples and a known velocity rule |
| One complete sampled second-order field | 4,194,304 | Both position and velocity at N sites |
| Two such fields | 8,388,608 | Two independent position and velocity arrays |

An ideal continuum field needs a bandwidth
or accuracy assumption before any such
finite comparison. The quantum row stores
a classical description. It is neither a
claim about the number of bits recoverable
from one quantum system nor a method for
learning an unknown state.

## When the list works

Assign amplitude number n to a wave making
n turns around the ring. Add all the waves.
Given the band, a phase reference and the
complex field on the whole grid, the inverse
Fourier transform recovers the amplitudes.
There is a cost to preparing those waves
and to reading them all. A single winding
of the sum cannot do that job. The sum may
even vanish at some point, making its
winding undefined.

With 16 qubits split into two groups of eight,
one state puts equal weight on matching pairs
of labels. All 256 labels on the left have
distinct partners on the right. The list
takes **12,305 bits**. Change the basis on
the left alone. The entanglement across
the split stays maximal, yet every pair
of labels now appears. The same format
takes **3,145,745 bits**, more than dense
storage.

This saving comes from sparsity. An
ordinary sparse array gets exactly the
same saving. If both sides already know
the four examples and how to generate
them, just two bits can name an example.
That comparison charges neither the
generator nor the time to run it.

## What measurements discard

* One and two turns with the same amplitude
  have identical brightness everywhere.
* One and N+1 turns agree even in their
  complex samples at N equally spaced sites.
* The same initial shape can be moving in
  opposite directions. A snapshot cannot
  recover an independent velocity.
* With four bits per real component a
  unit coefficient can disappear when
  spread over all 65,536 sites. A different
  vector disappears in the coefficient list
  but survives on the grid.

The precision depends on the requested
error in the **whole** vector. Rounding
each complex entry on a square grid of
step Δ gives Euclidean error at most
Δ√(N/2). Keeping that bound fixed while
doubling the number of qubits from 8 to
16 takes four extra bits per component.
A unitary transform preserves errors
already present. It cannot recover numbers
that were rounded away before the transform.

## What if we have to learn the list?

[559](experiments/559-inverse/) starts
with a wave whose occupied turns are
unknown. Suppose it can have turns 0
through 65,535. Group these labels by
remainder after division by 64. Each
group may have **at most one** occupied
label. Impose a lower bound of 1/64 on
each nonzero amplitude and limit their
total magnitude to one.

Take 64 equally spaced complex readings.
Their Fourier transform separates the
groups. Now rotate the entire grid by
1/65,536 of a turn and measure again.
A component with n turns changes phase
by n/65,536 of a turn. The first grid
gave its remainder. The second can
tell us the quotient. With more grids
we can learn a few digits at a time.
This is a [sparse Fourier method](https://arxiv.org/abs/1304.4517).

| Digits per step | Complex samples | Fractional bits per component | Sample payload |
| --- | ---: | ---: | ---: |
| One binary digit | 704 | 7 | 12,672 bits |
| Five binary digits | 192 | 10 | 4,608 bits |
| Ten binary digits | 128 | 15 | 4,352 bits |

These budgets allow rounding alone with
exact positions and a common phase
reference. They include two extra bits
per component for sign and range. More
digits at once put possible phases
closer together. At the smallest sample
count, a position error of just 10⁻¹⁰
radians consumes over a quarter of the
error budget in the worst-case bound.

The study proves the sharp error limit
for these grids and assumptions. All
144 reconstructions recovered the strong
labels. Drop the condition on remainders
and two different two-mode waves can
give **identical noiseless readings**.
Even an observer who knows there are
only two modes cannot always tell them
apart.

## A lower bound that includes every representation

After the tests in [546](experiments/546-density/)
we obtained a stronger version of its
worst-case bound. Suppose a fixed decoder
takes B bits and must return **any** pure
state in N complex dimensions with Euclidean
error at most ε, allowing an arbitrary
overall phase. Take 0<ε<1. Then

    B ≥ 2(N−1) log₂(1/ε).

Here is a proof. Choose a test vector by
drawing N independent complex numbers with
density exp(−|z|²)/π each and dividing the
result by its length. The resulting vector
has the same distribution after every
unitary rotation because the joint density
depends only on length.

Pick one possible decoded answer. The zero
answer always fails. Rotate any other answer
onto the first complex axis. To succeed,
the target's remaining coordinates must
have total squared length at most ε².
Rotating the overall phase cannot help
with this requirement.

Before normalization the squared magnitudes
are independent exponentials of mean one,
by polar integration. Call the first one X
and the sum of the others S. We need

    S/(S+X) ≤ ε².

For a given S the probability of that event
is exp[−(ε⁻²−1)S]. Averaging each of the
N−1 independent factors gives ε² per factor,
or ε^(2N−2) altogether. This is an upper
bound on the fraction covered by one answer,
even allowing outputs of arbitrary length.
The 2^B possible answers must cover the
whole distribution. This proves the bound.

For 16 qubits and error at most 1/256,
we need **at least 1,048,560 bits**.
A fixed decoder can have any shared
dictionary. If the dictionary itself
changes with the target, count the bits
needed to convey that change too. This
statement concerns reconstruction of
arbitrary states. It allows small special
families and cheap predictions of a few
observables.

## Can the wave compute something on its own?

Take the two lists (1,−1) and (1,1).
Multiply each entry by each entry of
the other list. Add products with the
same total index. The result (1,0,−1)
is the **convolution**. The middle entry
vanishes because the two contributions
cancel.

[549](experiments/549-mixing/) loads two
lists into separate bands of turns and
adds a constant wave as a reference. The
cubic force in the original equation
mixes two frequencies and subtracts a
third. The chosen bands put the desired
products in a previously empty range.
After a short wait a linear projection
and rounding read each output. Removing
the reference or the nonlinear force
destroyed the answer in the controls.

The study gives an error bound for
lists of any length L≥2 with entries
−1, 0 or 1. Two numerical methods also
agreed on all 1,428 output integers in
60 trials. At length 32 the sufficient
readout precision is 47 fractional bits
per real component. Halving the sampling
density made the first answer in a test
case two instead of one.

Why so many bits? We keep the sum of
input amplitudes bounded by shrinking
each input like 1/L. We watch early
enough to separate the intended products
from later interactions. The waiting
time shrinks like 1/L². The displacement
depends on the square of that time.
Together those choices shrink the signal
per integer by a factor of **64** every
time L doubles.

The loading, clock, sensor positions and
phase references cost extra. Even the one
fast Fourier transform needed to read all
the outputs takes 5,120 complex products
at L=32, compared with 640 for an ordinary
FFT convolution under the same counting
rule. The equation performs a useful
operation. This implementation gives us
no speed or storage advantage.

### Can we make the answer larger?

[555](experiments/555-transport/) changes
the input velocities so that both lists
travel together. Two products contributing
to the same answer now rotate in step to
leading order. We can wait longer before
reading the field. Each output frequency
then needs its own known correction for
the motion.

For length 128 the sufficient readout
precision fell from 59 to **35 fractional
bits**. Keeping the old velocity and
waiting longer failed. Using the new
velocity without the correction failed
too. Even with the complete rule, making
the correction 1% too large gave 155
wrong answers out of 255 on one input.

The price includes higher launch speeds,
accurate placement of the sensors and
a clock. The permitted speed range grows
in proportion to the list length. A
different delay gives an even better
large-size precision bound in the proof.
We did not simulate those enormous lists.

## What changes as more particles interact?

[552](experiments/552-bonds/) starts two
registers of eight qubits at zero. Each
new interaction links one fresh pair,
one qubit in each register. A final
rotation mixes the labels on the left.
This study simulates prescribed quantum
gates. We then price the different ways
to store their amplitudes.

After eight interactions all 65,536
amplitudes are nonzero. The number of
independent product terms needed across
the two registers has grown from one
to 256. Yet each pair is independent of
the other pairs. Eight local tables with
four entries apiece describe the whole
state exactly. These 32 complex entries
are enough to *generate* any requested
amplitude. Writing every amplitude still
takes 65,536 outputs.

Weakening the interactions leaves the
exact sizes unchanged. Allowing a small
loss changes the comparison.

| Representation at 99% squared overlap | Strong pairs | Weak pairs |
| --- | ---: | ---: |
| Product terms across the register split | 254 | 42 |
| Occupied winding modes | 64,881 | 10,590 |

Ordering matters. In a chain of tensors,
putting the two partners next to each
other drops the exact dense tensor storage
from 174,760 to 64 complex entries in this
example. The two partners can be highly
entangled even when this description is
small. See [Vidal on simulating limited
entanglement](https://arxiv.org/abs/quant-ph/0301063).

The fastest implementation also changed.
With 16 qubits and four weak interactions
the list took a median .086 ms to produce
the full answer against .391 ms for the
pair method. At eight weak interactions
the pair method took .395 ms against
.482 ms for the list. Each median is
from nine calls in the same container.
This is a small implementation comparison
on a shared machine. The list exploits a
known absence of collisions in this circuit.
No physical waves were timed.

A compact description can also answer
a narrower question without reconstructing
the vector. For example, [Gosset and
Smolin](https://arxiv.org/abs/1801.05721)
study estimates of observable expectations.
That task has a different error criterion
and preparation cost from our worst-case
reconstruction bound.

## Can we get the answer without reconstructing the state?

[561](experiments/561-records/) simulates
a path and m detectors. A known recipe
prepares a product on each path with
overlap r per detector. To predict the
visibility it is enough to compute rᵐ.
We need the recipe and two parameters.
A full classical state vector still takes
2^(m+1) complex entries. For m=8 that
is 512 entries or 8,192 bytes in complex
double precision before scratch space.

A laboratory reader may have to **learn**
the visibility. At r=.6 and m=8 the
fringe is just .01679616. For a direct
estimate from independent ±1 outputs at
phase zero, the standard error after K
trials is √((1−V²)/K). Reaching a standard
error of one tenth of that visibility
takes over 350,000 trials. This cost
belongs to that estimator. A prediction
from a known preparation and a measurement
on an unknown source answer different
questions.

Conversely, compression can lose exactly
the information we care about. In the
[released classical detector](experiments/565-release/)
a measurement using three neighboring
sites read a sign product in 32/32
scheduled trials. A different rule for
three sites gave 16/32. Reversing the
detector used its complete field and
velocity. Even two perfectly conserved
totals may be ambiguous if we do not
know when the detector stopped interacting.
[Study 566](experiments/566-invariants/)
gives a numerical example and a conditional
argument for an exact collision.

Now allow release only on [clock ticks](experiments/566-invariants/README.md#what-if-release-is-possible-only-on-clock-ticks).
We assumed the reader knew the two
possible time windows and could build
a lookup table. With 512 ticks per unit
of model time, the two simulated sets
of answers separated at 14 fractional
bits per reading. At 1,024 ticks, even
16 bits admitted a collision. The sets
first separated at 17 bits. The finer
clock lets the source choose more times.
It does not tell the reader which time
was chosen. These numbers are specific
to the tested grids and waveform.
