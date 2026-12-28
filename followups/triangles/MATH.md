# Three-arrow NAND, proofs and counterexamples

These are statements about directed, driven signal networks.
See [the report](README.md) for the experiments and the
cost of implementing the control rules. The definition of
a wire is essential to each claim.

## 1. What a triangle measures

Represent the direction of a nonzero complex sample by a
fraction of a turn u in [0,1). For each of the three oriented
edges including the closing edge, use

    raw = u_next − u
    c = −nearest_integer(raw)
    f = raw+c.

Exclude |raw|=1/2. Then |f|<1/2, and f is the phase change
along the straight chord in turns. The raw differences
telescope. The winding w therefore equals both Σ f and Σ c.
The detector receives individual edges, never these sums.
Independent positive changes of amplitude do not affect
this measurement. A constant rotation of a whole input
can move its cuts, but preserves every f and hence w.

The three steps sum to an integer of magnitude below 3/2.
Degree +1 requires every f positive, because any two sum
to less than one. Conversely, three positive steps must
sum to +1. Three negative steps characterize −1. Remaining
valid triangles have degree zero, including a flat triangle.
The Boolean interface admits only w=0 and w=1.

With m arrows, magnitude is strictly below m/2. Two arrows
cannot carry degree one. Three suffice. This is a sharp
minimum for a nonvanishing straight-chord winding wire.
It does not lower-bound other ways to represent a bit.
Even infinitely precise samples cannot certify an unknown
continuous curve without information between them. Adding
a whole turn along any unseen arc leaves all samples intact.

## 2. Why the bias has to be placed carefully

Early bias subtracts k/3 at site k before measuring edges.
Modulo one the change on every edge is −1/3, including
the closing edge. Its new shortest step is

    f − 1/3 + 1{f < −1/6}.

Equality at −1/6 is now an invalid half-turn tie even if
the original triangle was admissible. Otherwise, writing r
for the number of steps below −1/6 gives w_early=w−1+r.
If w=1, r=0. For w=0, r ranges from 0 to 2. Exactly r=1
loses the distinction from a one. For r=2 the extra turn
reverses the intended carrier direction, but the final
orientation reversal repairs it. It would be incorrect to
count every alias as a Boolean error.

Late bias applies one fixed −1/3 turn to the start of each
chain and uses the original cuts. It has transfer phase
(w−1)/3 turns modulo one. It never changes the input edge
test. This difference between applying a ramp to samples
and shifting a measured phase code is the source of the
large difference in the two success rates.

### Exact count on fifteenths

With the first sample fixed at zero, choosing the first
two signed steps in [−7,7] determines the third. A positive
triangle has three steps summing to 15. Subtract each from
7 to get three nonnegative deficits summing to 6. There are
28 such ordered triples. By reversal there are also 28
negative triangles, leaving 169 zero triangles among 225.

For w=0, r=0 requires steps ≥−2. Add 2 to each to get
another 28 triples summing to 6. For r=2 the only possible
triples up to order are (−3,−3,6) and (−3,−4,7), giving
nine. The other 132 have r=1. Of the 197 admissible
triangles, the early implementation thus sees 160 as
inactive and 37 as active, while only 28 should be inactive.
The erroneous pairs are exactly the 160² inactive pairs
except for the 28² true pairs of ones. Hence

    early successes = 197² − 160² + 28² = 13,993
    late successes  = 197² = 38,809.

For the example (0,3,0) the original steps are (3,−3,0)
in fifteenths. After the early ramp they are (−2,7,−5),
summing to zero. The partner (0,5,10) becomes flat.
Both then look inactive, so early NAND emits zero. Late
bias retains one active channel and emits one.

## 3. The local update and its Boolean content

For each channel use P₀ of phase −1/3 for late bias or
zero for early. The two tracks can be independent rings.
The actual cell targets, in complex notation, are

    Pᵢ ← Pᵢ₋₁ exp(2πi cᵢ/3)       i=1,2,3 in edge order
    J₁ ← P₃          J₂ ← J₁
    X₁ ← J₁ X₀       X₂ ← J₂ X₁       X₀=1.

The origin is fixed and only the detector closes the seam.
For each output site j, use centered angles in turns
u,v of the current carriers and p,q of each current
carrier relative to its predecessor. Site 0 uses site 2
as predecessor. Compare 3|pv−qu| with 1/2. On failure
emit −1 as a complex arrow. On passing, select the
larger absolute step, preferring the first on a tie.
Copy its carrier, conjugated if its step is negative.
The detector is a driven cell too.

[The exact implementation](cells.py) uses cube-root indices
for P,J,X. It stores the actual output phases in units of
1/30 turn. For centered trits P,Q,U,V the determinant test
is 2|PV−QU|<3. External samples on the test grid use even
codes. Canonical outputs are (0,0,0) and (0,10,20).
The reject arrow has code 15 and can occur during settling.
A transient antipodal edge holds its prefix cell. This
policy is internal. A permanently tied input has no valid
meaning under this interface.

At equilibrium the carrier on each track is

    (1, z, z²),         z=exp(2πi d/3)

where d is 0 or ±1. For late bias d=w−1. For early bias
d=w_early. Every step including the seam is d/3. At site
0 both phases vanish, at site 1 they equal the steps and
at site 2 they are the negatives of the steps. The
determinant is zero in every case. The faster-channel
choice is an OR on the two conditions d≠0, with a
priority rule for selecting a representative. Orientation
reversal turns either active direction into the same
ordered roots. Two inactive channels emit three units.
In late mode the activity flag equals 1−w. This proves
the exact NAND waveform for all admitted inputs.

The equilibrium simplification does not justify deleting
the test from a transient model. At site 2, choose the
two previous and two current trits freely. Among these
81 local states a failure requires |PV−QU|=2. Both
current trits are nonzero and each step has modulus one,
with the two products of opposite sign. There are
4×2=8 choices. At site 1 the previous phases are fixed
at zero and at site 0 the current phases are zero, so
neither can fail.

### A smaller Boolean implementation and a lower bound

If just this Boolean service is wanted, initialize one
binary flag per track to true. Toggle it for every nonzero
cut in order. The sign of the cut does not matter modulo
two. The terminal flag is true exactly for zero winding
on the admitted domain. OR the flags and select one of
the two fixed triples. A spatial version needs three
binary prefix cells per track, a combining rule and
the output wiring. A serial version can reuse one flag
on each track if it also arranges traversal and storage
of a coherent input. The original local detector already
has access to a recoverable input bit per settled track.

A separate summary for use with an unknown partner needs
at least two states. A fixed partner of bit one makes
NAND distinguish the two cases. Thus one bit per terminal
summary is sharp for a deterministic exact split interface.
It says nothing about total circuit size, analog precision
or the number of comparisons. The parity implementation
and the trit receiver are different devices.

## 4. Finite convergence, reuse and propagation

In the overwrite model an event reads current predecessors
and writes one cell atomically. A fair round is any interval
containing an update of every cell. With fixed valid inputs
and fixed anchors, cells at depth 1 are permanent after the
first round. A cell at depth r sees permanent parents by
the start of round r, so its first update then makes it
permanent. Transient ties at inputs from other gates are
gone once the parents have settled. This also covers
simultaneous updates using the old array for each tick.

    P₁ P₂ P₃ J₁ J₂ X₁ X₂      W₀ W₁ W₂
     1  2  3  4  5  5  6       7  6  7

W₀ is structurally at depth seven but its value is a
constant. Seven rounds suffice for the whole gate from
arbitrary legal stale state. The reverse-order witness in
[the test program](tests.py) has an incorrect W₂ after six.
Its first three outputs even look like the eventual value
before changing again. Thus seven is sharp for the stated
update schedule class with stale state. This is not a
lower bound on other implementations.

An acyclic network of gate depth h settles within 7h fair
rounds. Every stage may update throughout. No data reset
is necessary after any finite perturbation if subsequent
inputs remain valid and fixed. A topologically ordered sweep
can finish in one round by performing many causally ordered
events. Fairness alone bounds no elapsed time and permits
a wrong-looking output to persist for arbitrarily long.
A missing link can stop convergence. A final value that
looks valid is no completion signal.

The four-bit ripple adder uses the following connections.
All variables inside this pseudocode are triple-valued wires.

    t = NAND(a,b)
    p = NAND(NAND(a,t), NAND(b,t))
    q = NAND(p,carry)
    sum = NAND(NAND(p,q), NAND(carry,q))
    next_carry = NAND(t,q)

The sum is one exactly when an odd number of input bits
are one. The next carry is (a AND b) OR (p AND carry). Induct over the four low-to-high positions.
This proves the five-wire arithmetic result whenever the
stages are settled. The two fanout branches read the same
stored predecessor in the model. Real copies, isolation,
routing and delay are additional obligations.

## 5. A constant bit can still defeat a moving receiver

Number edges 0,1,2, and let inputs presented at step t
be read in the simultaneous update from time t to t+1.
After the fill, the late chain contains at its last site
the rotation code

    P₃(t+1) = −1 + c₀(t−2) + c₁(t−1) + c₂(t)    modulo 3.

Cycle the following three copies of a one in thirtieths

    t mod 3     arrows         sole positive cut
       0        20, 0,10                0
       1        10,20, 0                1
       2         0,10,20                2

The three cuts sampled in that expression are either all
one or all zero. In either case the net code is −1 modulo
3, **forever**. With a fixed one on the other port the
receiver then emits a canonical one, whereas NAND(1,1)
is zero. Every individual input frame was correct. A cut
total for one frame is rotation-invariant. A sum across
frames need not be. This is the error criterion for the simultaneous-input NAND task.

For a different measurement, follow one site per tick in the table above. The diagonal directions are 20, 20, 20 and 20 again at the start of the next cycle. Their sampled winding is zero. To see what the receiver misses, walk one edge forward in the current row and then advance one frame at the new site. Each spatial step goes forward 10 thirtieths of a turn. Each time step takes those 10 thirtieths back. The complete path winds zero times. The three spatial cut crossings alone give 3, which happens to equal 0 modulo 3.

A second construction needs only tiny reference changes.
At each forward sweep rotate a canonical one by +ε when
the first edge is read and −ε when the closing edge is
read, with 0<ε<1/6. The middle cut is zero at either
rotation. All three observed cuts are zero. This is a
fair schedule and gives a permanent wrong answer. The
test uses ε=1/30. The same construction allows ε to
decrease geometrically toward zero, so even convergence
of the external directions to the canonical one need
not be enough for this cut sensor. Fixing the reference
away from the cut protects a sufficiently small region.

### A limit on arbitrary moving shapes

Suppose an observer can see at most **one chosen edge**
of a port at each instant, even both endpoint arrows,
and has no simultaneous snapshot or other side channel.
Allow arbitrary valid input shapes to change between
observations while the bit is held constant. No deterministic
reader under this interface can always identify the bit.

Run it on a fixed canonical one. At each read of an edge,
a zero wire can present the same two arrows and duplicate
one of them at the third position. Its triangle has no
tie and winds zero. This defines an indistinguishable zero
history even for adaptive edge choices, since the answers
and hence the subsequent choices agree. A fixed partner
one turns this into an impossibility for NAND as well.
This argument uses unrestricted changes between reads.
A simultaneous observation, restricted shapes, or a held
frame changes the premise.

## 6. Two distinct ways to preserve a frame

### Matched delays with a shared tick

Take c₀ immediately, delay c₁ by one tick and c₂ by two
ticks. The three terms reaching P₃ at t+3 then come from
the input at t. For that frame the two J sites are ready
at t+4 and t+5. X₁ and X₂ are ready at t+5 and t+6.
Delay X₁ once more where it feeds the detector, without
changing its route to X₂. The detector sees both carriers
of the same frame and emits all three arrows at t+7.
This uses four extra trits per track. The algebra holds
for arbitrary changes of **valid complete frames** at
each tick. There is no dependence on earlier frames after
the pipeline fills.

For the four-NAND XOR, the original two inputs also wait
seven ticks on their direct paths to layer two. The shared
first NAND fans out to both middle gates. The two middle
results reach the last NAND together. The answer for
frame t is available at t+21. The code indexes a returned
post-update array by the step that produced it, so its
zero-based comparison is against index 20 earlier. The
test starts the pipeline with zero-coded cells and empty
frames. A physical system would have to handle invalid
startup data, skew and copying.

### One outstanding request with no global tick

This is a separate protocol in [handshake.py](handshake.py).
Give every cell one extra tag bit. Initialize all tags and
the common input tag consistently, with arbitrary legal
data. Present stable inputs and toggle the input tag.
Offer cells for update in any fair order. Each cell writes
its arrow and flips its tag atomically only when every
nonconstant dependency has the opposite tag to its own.
Fixed anchors need no tag. A gate's incoming prefix edge
depends on both source arrows as well as the preceding
prefix, when present.

With one request pending, a first-level cell changes once
to the new tag. By induction, every other cell changes
once after its parents have changed and reads only this
frame. No parent reverts while the frame is held. Every
cell in this XOR graph is an ancestor of at least one
final arrow, checked from the actual wiring. When all
three outputs have the new tag, the whole graph is
therefore ready for the next request. This last property
would require separate checks for unused branches or
additional consumers. With multiple sinks wait for all
of them to consume the frame.

The source holds inputs through acknowledgment. Valid
data precede the tag at the next consumer. The simulation
models atomic updates and readable links, with neither
metastability nor transport skew. An inconsistent tag can
certify stale data. A blocked required dependency prevents
completion. Data recovery under ordinary fair overwrites
and reliable transaction completion are different guarantees.

## 7. Noise and continuous relaxation

For any fixed input let μ be the smallest distance of a
shortest step from a half-turn. Per-site angular errors
strictly below μ/2 turns preserve the step branches in
a consistent lift and hence the degree. Over all valid
input shapes μ can approach zero, so there is no uniform
positive angular tolerance. For example, (0,1/2−δ,2/3)
winds one for small positive δ and (0,1/2+δ,2/3) winds zero.

A canonical one has μ=1/6, so the worst-case per-arrow
angular threshold is 1/12 turn. Move the first two
directions apart by this amount each to make a tie.
For additive complex errors, the canonical one's
chords have distance 1/2 from the origin. Perturbations
strictly below 1/2 preserve the count. Moving both ends
of an edge by the negative of its midpoint gives a tie
at equality. A zero has larger margins. No absolute
noise bound survives unrestricted positive rescaling
of input amplitudes.

### A controlled continuous version

Use the same complex targets and a fixed rate κ in [1,2]
per cell. Each cell follows dz/dt=κ(target−z). Normalize
the selected detector arrow with bounded magnitude even
near zero. Any transient zero or exact tie receives a
bounded deterministic convention. The paths are acyclic,
so each trajectory is obtained by a scalar linear filter
of an already specified bounded measurable target. Starting
in the unit disk keeps every cell there.

Use an extra fixed rotation of 1/6 turn before taking cuts
at each receiving port. It has no effect on the winding of
any held input. The two ideal output triples, after that
rotation, have directions at least 1/6 turn from the cut.
Thus errors below 1/12 turn per sample preserve **each cut**
as well as the degree. This stricter property is why the
rotation was included. It ensures that an approximately
settled upstream gate presents constant drives to the next
one. The finite overwrite model reaches exact canonical
arrows and needs no such rotation.

Here is a sufficient bound adapted from the spatial
receiver's relaxation argument. Put

    Qᵣ(t) = exp(−t) Σ_{k=0}^{r−1} tᵏ/k!.

For one constant target the maximum distance from the
limiting value is 2Q₁. At a copy stage the bound 2Qᵣ
becomes 2Qᵣ₊₁ by integrating or using Qᵣ₊₁′=Qᵣ−Qᵣ₊₁.
The envelopes decrease and the input envelope is no
larger than the output envelope, so the same comparison
holds for rates at least one. A product in the disk adds
the errors of its two factors. At X₂ the J₂ and X₁
paths have depth five. Even allowing three error paths
up to depth six, by t=16 both carrier errors are below

    6 Q₆(16) < .008303.

Thereafter the carrier angular errors are less than
ε=.0014 turn since arcsin(.008303)/(2π)<.0014. Steps
change by at most 2ε. All intended centered branches
are safe. Each determinant changes by at most 3ε before
multiplying by three, by expanding both products and
using the half-turn bounds. The test still passes.
Unequal speeds cannot exchange order. Equal active
channels have the same nominal oriented value, and for
two inactive channels either orientation stays near +1.
Thus the detector target has complex error at most
2 sin(πε)<.0088. Four more time units give final error

    .0088 + 2 exp(−4) < .046.

This is below the margin for establishing all next cuts.
Inductively 20h time units suffice at depth h from disk
states when external inputs are held, with the stated rate
floor, ideal links and the extra port rotation. This gives
valid directions, not exact analog equality in finite time.
The Euler traces in [the relaxation test](relax.py) are checks
only. The detector can switch during settling and their
early values need not agree across step sizes.
