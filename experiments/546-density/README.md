# 546 · What a list of turns can store

**A short list works when few modes are
occupied. A change of basis can erase the
saving while leaving the entanglement
unchanged.** With 16 qubits, one maximally
entangled example fits in 12,305 bits.
A rotation on just the first half takes
the same format to 3,145,745 bits. Both
lists decode exactly at 16 bits per real
component. An ordinary sparse array can
store exactly the same information at
exactly the same cost.

## What counts as one particle number?

The turn count n alone picks one of N
labels in 0,…,N−1. That choice conveys
at most log₂N bits. A wave also has a
size, direction and initial velocity.
Those take additional storage. Even
one complex direction costs unbounded
precision if arbitrary exact values are
allowed.

Take a **given** vector c of N=2^q complex
amplitudes with Σ|cₙ|²=1. As in the
[plan](PLAN.md), put d=√N. Launch
[the damped ring](../540-tail/PLAN.md)
with

    u(θ)=Σ cₙ exp(inθ)/d,    v=uₜ=−5u/4.

Each nonzero term winds n times. The
coefficients supply the rest of the
information. These are general initial
data for the equation. The sum may even
have zeros, outside the launch class of
the single-count camera. Nothing requires
the damped nonlinear evolution to realize
the quantum dynamics of c.

### The cost of the representation

At q=p=16, N=65,536. Here p is the
number of bits per real coordinate.
The [table](tests.csv) uses payload bits,
before byte padding.

| Stored item | Bits |
| --- | ---: |
| One index n | 16 |
| One complex value | 32 |
| One occupied mode, with list header | 65 |
| 256 occupied modes, with list header | 12,305 |
| All modes, with explicit indices and header | 3,145,745 |
| Dense quantum amplitudes on a classical computer | 2,097,152 |
| Complex ring samples, velocity known | 2,097,152 |
| Complex samples and independent velocities | 4,194,304 |

The mode list has q+1 bits for its length
K and K(q+2p) bits for its entries. It
uses the unrounded support even if a value
rounds to zero. The band, p, q and choice
of format are shared. We could drop the
indices if all modes were known occupied.
For general K, identifying an arbitrary
support already needs at least log₂ of
the binomial coefficient N choose K bits
in a fixed-length record.

The last row is a **sampled** state for a
single second-order field. A continuum
field with unrestricted frequencies has
no such finite description. For m complex
fields on M sites the same independent
position and velocity format costs 4pmM
bits. A joint quantum vector instead
costs 2p times the product of the local
dimensions. This compares two storage
layouts. It does not grant m local fields
the ability to represent arbitrary joint
amplitudes at fixed resolution.

## Exact reconstruction and its price

Take complex readings uⱼ at θ=2πj/N.
The inverse is

    cₙ=Σ uⱼ exp(−2πijn/N)/d.

Summing the geometric progression over
j gives N for equal labels, zero for
distinct labels in the allowed band.
Hence this transform is unitary. Here
we measure the sample norm by a sum of
squares with **no** division by N.

* A dense input must be scanned to find
  its occupied entries. Decoding a packed
  list to a dense array includes N writes.
  An algorithm using just the occupied
  entries can skip that expansion.
* Direct synthesis needs KN complex term
  products and N(K−1) additions with
  supplied phases. One radix-two FFT uses
  Nq/2 complex products and Nq additions
  before scaling, counting trivial factors.
  In the 256-mode example these are
  16,777,216 versus 524,288 products.
  Recovering the full vector from samples
  takes a second transform.
* The driver also builds N complex roots
  once per size and uses several arrays of
  length N. At the payload precision just
  one such table would cost 2pN bits.
  Computing phases on demand trades that
  storage for work. The implementation
  uses Python objects and double precision
  for computation. The bit budgets describe
  stored data. Process memory is larger.
* A physical implementation must prepare
  the amplitudes, resolve modes up to N−1
  turns per lap and collect the complex
  samples with known positions and phase.
  This experiment starts from the list
  of amplitudes. Even [preparing a sparse
  state on quantum hardware](https://doi.org/10.4230/LIPIcs.ICALP.2025.113)
  has a separate circuit cost.

Three [controls](controls.csv) break the
inverse if we remove its assumptions.
Modes 1 and 2 give identical brightness
and complex sample distance √2. Modes 1
and 1+N coincide on the entire sample
grid. Opposite velocities ±5u/4 cost
5/2 in sample distance at the same u.
Omitting v works only with a known rule
for v. See also the different inverse
problem in [201](../201-movies/).

## Entanglement and support

Write n=ad+b, so c is a d by d matrix.
Its rank is the Schmidt rank between the
two registers. Ignoring a final phase i^b
on the second register, the four cases are

| Kind | Matrix | Occupied modes | Rank |
| ---: | --- | ---: | ---: |
| 0 | Only the top left entry is one | 1 | 1 |
| 1 | Every entry is 1/d | N | 1 |
| 2 | Identity divided by √d | d | d |
| 3 | Walsh sign matrix H divided by d | N | d |

In H each common one-bit of a,b flips the
sign. Two different rows disagree in
exactly half their columns, by toggling
one bit where their row labels differ.
Thus H/√d is unitary. Apply it on both
registers to change 0 into 1, or on the
first alone to change 2 into 3. In the
first case put the common phase on after
the rotation. Equivalently conjugate the
second rotation by that phase.

The nonzero singular values are equal,
so the largest squared overlap with a
unit product is 1/rank. Indeed maximizing
over the first factor gives the squared
norm after applying the matrix to the
conjugate second factor. For at most d
modes instead, project onto any d entries
with largest magnitudes and normalize.
By Cauchy–Schwarz the best squared overlap
is min(d,K)/K here. A product state can
therefore lose all but 1/d of its squared
overlap, while a maximally entangled state
fits exactly.

Other short descriptions matter. All four
examples cost just **two selector bits**
given q and this four-item generator.
Preparing the diagonal pairs uses Hadamard
and controlled-NOT gates. The rotations and
final phase also use stabilizer operations.
[Aaronson and Gottesman](https://arxiv.org/abs/quant-ph/0406196)
give efficient classical simulation methods
for such circuits. [Vidal's tensor
representation](https://arxiv.org/abs/quant-ph/0301063)
instead exploits restricted ranks as a
state evolves. A rank at one division does
not control ranks at every division. None
of the four examples establishes that a
large list is necessary for that state.

## When precision erases the state

Use step Δ=2^(2−p) and nearest rounding.
Each real error is at most Δ/2. With M
complex entries the norm error is bounded
by Δ√(M/2). Take M=K for the coefficients
or N for either field. Unitarity preserves
this error upon decoding u. At p=16 the
bound is below .0111 throughout the menu.
For target error ε this uniform grid is
sufficient when

    p ≥ 2 + log₂(√(M/2)/ε).

This is a sufficient precision for this
layout. Known scales can do much better.
All test coefficients are dyadic and
survived exactly from p=12 up. At q=16,
p=16 the measured inverse errors for 2,3
from the sampled ring were .006284 and
.006350 respectively.

At q=16,p=4 the step is 1/4. A single
mode has samples of magnitude 1/256 and
vanishes on rounding. The equal sum in
kind 1 gives just one unit sample at
j=3N/4, and all its **coefficients**
vanish on rounding. In 2,3 each sample
has magnitude at most 1/√d by the matrix
operator norm, since each phase vector
has norm √d and the launch divides by d.
Even multiplying by 5/4 leaves this below
1/8. Both records disappear, with no way
to recover the state by renormalizing.
The loss occurs in the chosen coordinates.

## A limit on any fixed-length code

Suppose every normalized complex vector
of length N can be reconstructed to norm
error ε=2^(−s), allowing an arbitrary
global phase. We can give a lower bound
even when decoding takes unlimited time.

Use vectors x=(a,v) with v in the real
2(N−1)-dimensional ball of radius 1/√2,
and a=√(1−‖v‖²) positive. If x and
y=(b,w) share a code, some unit phase z
gives ‖x−zy‖≤2ε. Since

    |a−zb|²=(a−b)²+ab|1−z|²,    ab≥1/2,

we have |1−z|≤2√2 ε. Therefore

    ‖v−w‖ ≤ ‖v−zw‖ + |1−z| ‖w‖ ≤ 4ε.

Around one representative tail per code,
balls of radius 4ε must cover the original
ball. Compare volumes. A B-bit record
provides at most 2^B such balls, giving

    B ≥ 2(N−1) log₂(1/(4√2 ε)) = (N−1)(2s−5).

At 16 qubits and error 1/256 this already
requires **720,885 bits**. The test setting
s is a target for the whole vector and p
is a component budget. They cannot simply
be equated.

This lower bound also applies to collections
of finite records and their shared decoder.
An input-dependent lookup table or physical
setting has to be counted. The proof allows
arbitrary fixed decoding machinery. It says
nothing about simulating only one observable
or storing a restricted family.

## Verification

The [driver](density.py) rotates the two
registers, packs and reads an actual byte
stream and runs a forward and inverse FFT.
Without quantization the largest round trip
error was below 5.1·10⁻¹⁶. The [checker](check.py)
uses explicit signs, independently constructs
samples by factoring the sum over binary
digits and checks the errors using norm
preservation. For example each digit of
kind 3 contributes 1+x+y−xy for its two
phase factors x,y. Four direct inverse
coefficients per case agreed within 5·10⁻¹⁶.
All 64 trials and 16 controls matched.
The lower-bound columns evaluate the proved
formula. They do not search over codes.

    python run.py 546
    python -B experiments/546-density/check.py --details
