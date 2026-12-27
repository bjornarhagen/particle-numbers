# 381 · Can two short movies miss a permanent turn on 72 blocks?

We will test **case 3 of [378](../378-screenwaves/)**
in the continuous damped wave equation. It was
the first candidate under the rule fixed there.
We know its grid results. We have made no trial
of the continuum bounds below for this pair.
Keep the case, time and degrees fixed even if
the proof fails.

## Predictions

| Launch | Turn at 7π | Energy bound | Tighter energy bound |
| --- | ---: | ---: | ---: |
| C | 0 | below .939 | below .06 |
| D | +1 | below .939 | below .79 |

For each also predict a certified error Y at
7π below 1/40000 and separately below 10⁻⁸.
Score all ten tests separately. The tighter
bounds are challenges. Certifying both counts
and both barriers would give **different
permanent turns** despite identical laws for
any two short movies. All later times include
time 24. We do not count earlier crossings.

We also predict that the largest incoming
width giving only chance accuracy is half
a block for two movies, and one and a half
blocks for one movie. For three movies of
width up to half a block we predict a sharp
linear dependence of the best score on width.
These claims distinguish the launches. They
can predict their permanent counts if the
continuum tests also pass.

## Fix the physical inputs

On a ring of length 8π take

    u_tt + u_t/2 = u_xx + (1−|u|²)u,      u(0)=1,    u_t(0)=i v.

There are 72 blocks of width H=π/9. Number
them from zero. Here are the masks, in order
of increasing block index.

    C 000110111111001110001001111110001110110001001110001001000000001110110110
    D 001101111110001110010001101110001101100000001110010010000010011111101110

Independently reconstruct them from

    b=011101001101100100000111,       A={0,1,17}.

For every 1 at index j of b mark 3j+A for
C and 3j−A for D, modulo 72. Compare with
the literals and with pair 1 of [the saved
masks](../378-screenwaves/masks.csv), including
the bits, l=0 and d=17. Require 36 ones in
each, with no shift or reflected shift between
them. No previous wave measurements enter
the proof.

Take v=−4 except in the central half of a
marked block. In that half use

    v=32 z³(10−15z+6z²)−4,

with z rising linearly from 0 to 1 on the
second quarter of the block and falling to
zero on the third. Thus −4≤v≤28 and v is
C² at the joins. The mean velocity is +4
on marks, −4 off them and zero on the ring.
Both launches have energy

    64π [16(181/462)−1],

as in [378](../378-screenwaves/PLAN.md#the-48-paired-launches).
The existence, regularity and dissipation
arguments for the same equation in
[351](../351-pulses/PLAN.md#exact-launches-and-the-barrier)
apply. Any continuous state going through
zero costs more than .939. Once the total
energy is below .939 the turn count persists.

## What an observer may know

Pick C or D by a fair coin. Hide the starting
position uniformly on the ring. Use the
[movie rules of 378](../378-screenwaves/PLAN.md#exactly-what-three-short-movies-can-show)
with a common upper limit w on incoming width.
Each observation can use a launch interval
of length up to w, including all velocities
there. Point readings at launch are allowed
at width zero. A movie determined by the
data on such an interval is allowed by finite
propagation. For instance a region of width
w/2 watched for time w/4 fits. Choose offsets
from the hidden origin, possibly after seeing
earlier answers, with independent randomness.
The laws here concern exact data. Set s=w/H.

### Three short intervals

For s≤1/2 an interval meets at most one
possible pulse interior. An observer told
the first position within its block can
therefore generate each movie from the bit
at the center and the offsets. The starting
block remains uniform. The two-bit counts
agree at every spacing, so even two adaptive
movies give only chance accuracy.

For integer offsets 0,i,j let Δ(i,j) count
111 starts under C minus those under D. Check
the [378](../378-screenwaves/masks.csv) value
J=max |Δ|=3, first attained at i=2, j=25
with Δ=−3. Equal pair counts make every
three-bit count difference equal to Δ up
to sign. Conditional on the within-block
position and the seed, the adaptive tree
has at most eight leaves, each differing in
probability by at most J/72 as in
[378](../378-screenwaves/PLAN.md#a-sharp-adaptive-bound).
Thus its score is at most 1/2+J/36.

Only a fraction 1/2+s of first centers
allow the first observation to meet a
possible pulse interior. On the remainder
only two informative looks remain even
given that position. The optimal score is
therefore at most

    1/2 + (1/2+s)/12.

For equality take full width and the fixed
offsets 0,2H,25H. Report a mark if v exceeds
−4 anywhere in an interval. On the informative
fraction this reads all three bits and the odd
number of marks favors D. On the other
fraction all answers are blank under both
laws. This proves the formula without any
extra position information.

### When two intervals can help

Predict that some Δ(1,j) is nonzero. For
s>1/2 use two intervals of width (1/2+e)H
with 0<e≤min(1/2,s−1/2), the second shifted
by jH. Check whether **both endpoints of
the first** and the left endpoint of the
second have v>−4. For the first two tests
to succeed the endpoints must meet pulses
in neighboring blocks. The left endpoint
must lie in the last eH of the earlier
pulse's support, up to endpoints of zero
probability. In this position the three
tests read offsets 0,1,j. The event therefore
has probability difference eΔ(1,j)/72.
Guessing by this event alone achieves
1/2+e|Δ(1,j)|/144. This proves the predicted
boundary if the integer test succeeds.

### When one interval can help

Let K be the least length of a consecutive
circular word whose histogram over all 72
starts differs between C and D. It exists
by the lack of shift symmetry and is at least
three by the pair counts. Predict K=3.
Whatever its actual value, the sharp boundary
for one interval is

    s=K−3/2.

Indeed the distance from the end of the first
possible pulse to the start of the Kth is
(K−3/2)H. At or below this width only a
shorter consecutive word can affect the
movie. Conditional on position within the
block the laws are identical.

Above this width take a subinterval of length
(K−3/2+e)H for 0<e≤1 small enough to fit.
It meets K possible supports in their interiors
with probability e and K−1 otherwise. This
follows by placing its left end uniformly
relative to the end of a possible pulse.
There is a length-K word of unequal counts
with at least one mark, since totals agree.
The event that K possible supports enter and
the observed word equals this word has
probability difference e times its count
difference divided by 72.

This event is recognizable without being
told the within-block position. A nonblank
observation contains an open piece of the
pulse above the baseline. From a point on
either strictly monotone slope, its value
and derivative sign determine its position
in that block, by strict increase of
z³(10−15z+6z²) for 0<z<1. One may select the
first such point in a fixed enumeration of
rational offsets inside the interval. Thus
the possible supports can be placed and every
bit read, even when only a short piece enters.
A blank observation cannot realize the event.
In particular at s=K−1/2 the full K-bit word
is known almost surely, with a blank giving
the all-zero word. The optimal score W there
is the sum of the larger of the two counts
for each word, divided by 144.

With 0<e<1 the optimal score is exactly
(1−e)/2+eW. Giving away the within-block
position gives this upper bound since the
shorter words have identical laws. Use the
optimal K-bit decision on every recognized
word of length K. On a blank always use
the decision for K zeros. All choices on
the shorter words are equally good, so this
also attains the bound.

Use a fresh comparison of pair and triple
counts and circular words in both programs.
The driver uses indexed strings and the
checker integer bit masks and rotations.
For the adjacent test choose the least j
maximizing |Δ(1,j)|. For the K test give
the first nonzero word as a binary integer
with leftmost bit most significant, in
increasing order among those with unequal
counts. Keep both signed differences.

## Continuum verification

Use the [full procedure of 351](../351-pulses/PLAN.md)
with only the launch changes specified here.
In its notation m=1 means C and m=2 means D
throughout this study. Both have one pulse
in the central half of each mark. The number
m is only a label.

Take h=H/4=π/36, 288 cells per layer and
layers n=0,…,504. The horizontal diagonals
of the [characteristic squares](../351-pulses/PLAN.md#a-polynomial-supplied-as-samples)
have time nh/2 and the last is at 7π.
With local coordinates u₁,u₂ on a square
indexed by n,j, use

    x+t=h(j+u₁),       t−x=h(n−j−1+u₂).

Choose degrees p,q for intervals j,j−n,
reducing each modulo 288 before dividing
by four. Every quarter of a mark has degree
48, including its two flat quarters. Other
intervals have degree 24. Apply this rule
using the current mask on both axes, even
when j−n<−288.

For each quarter express v in its increasing
local coordinate t from 0 to 1. The only
three polynomials needed are

    −4,        −4+32 f(t),        −4+32 f(1−t),
    f(t)=10t³−15t⁴+6t⁵.

Use the second on quarter 1 of a mark and
the third on quarter 2, numbering from zero.
All others take the first. In the trial data
the primitive is h/2 times its integral from
0 to t. For f this integral is
G(t)=5t⁴/2−3t⁵+t⁶, and for f(1−t) use
1/2−G(1−t). In both verification setups
check the extrema, endpoints, joining
derivatives up through order two, integrals
and squares. Use f′=30t²(1−t)².

### What is shared with 351

The polynomial in each cell is the exact
interpolant of complex dyadic samples with
denominator S=2¹¹⁶ on the stated cosine
nodes of 351. Reuse the following arguments
and every numerical allowance there.

1. [Matching traces](../351-pulses/PLAN.md#why-normal-jumps-are-allowed)
   cancel the jumps in the error energy.
   The constant launch field is still one.
2. Bound [the residual, omitted cubic modes,
   radius and launch errors](../351-pulses/PLAN.md#what-the-verifier-must-bound)
   over the full squares. Keep the constants
   and all [integer guards and pads](../351-pulses/PLAN.md#rounding-allowances-for-the-verifier).
   The only prescribed coefficients these
   bounds change are those of h v. Their
   count is at most 49. Even 2h·28 is less
   than 8, so their exact magnitudes fit
   the same setup bound, with room for rounding.
   The degrees, matrices, scale and nonlinear
   equation are unchanged.
3. Use the two independent [constant
   enclosures](../351-pulses/PLAN.md#enclose-all-constants-used-for-the-bounds).
   For h v evaluate at the nodes and apply
   the coefficient map in the driver. In
   the checker use exact polynomial products
   of the linear Chebyshev expansions of
   t and 1−t. Require identical nearest
   dyadics for every component.
4. [Propagate the defect](../351-pulses/PLAN.md#propagate-the-certified-defect)
   with the same quarter-step mass rule,
   radius bound six, outward rounding and
   time factors. Require every Y<1/4096.
   Failure of this test leaves all physical
   conclusions for that launch open.
5. Use the [terminal calculation](../351-pulses/PLAN.md#the-common-cut-at-time-7π)
   for energy and winding without discarding
   any mode. Test both vertices of each
   cell and the whole disk with the enlarged
   radius. Integrate Chebyshev products in
   the driver and ordinary powers in the
   checker. Count turns on two perpendicular
   rays. A turn forecast requires all disk
   tests in addition to the error test. For
   permanence require the strict energy
   barrier as well.

### Separate processes and independent setup

Use C++17 with guarded signed and unsigned
128-bit arithmetic and standard Python.
Reuse the unmodified [trial solver](../349-diamonds/solver.hpp)
and basis setup of [349](../349-diamonds/diamonds.py).
In `trial.cpp` include [351's trial](../351-pulses/trial.cpp)
with its main renamed. Call its single-launch
proposal function twice with the prescribed
masks and the new trial data. No trial bound
or trial matrix enters the verifier. Stream
the samples and cell indices through a pipe.

In `certify.cpp` include [351's verifier](../351-pulses/certify.cpp)
with its main renamed. Do not call either
old main or its two-launch verification loop.
The old constants constructor reads the old
mask as a fixed format marker. Clear that
field immediately. Read the two real masks
from the separate verifier setup and require
exact agreement with the two new literals,
in order. Reject the old marker, a swapped
mask and a changed bit as launch data. Bind
the real mask for m before checking any
cell. Verify every marked index, degree
and launch quarter against the intended
mask, using a second index calculation.
Use the original guards, load, edge checks,
cell proof, layer maxima and end-of-stream
test for that launch, starting with fresh
edge storage. Require exact stream order
and successful exits of both programs.

In `twomovies.py` and `check.py` reuse the
respective [351 driver](../351-pulses/pulses.py)
and [audit](../351-pulses/check.py) routines
for maps, propagation and endpoint tests,
setting the real mask separately at each
use. No old launch file or old measurement
is needed. Use the local aliases `pulses351.py`,
`audit351.py`, `trial351.cpp`, `certify351.cpp`
and `masks378.csv` for the corresponding
sources in a build, with `solver.hpp` and
`diamonds.py` as named above. Allow the
original sibling sources in the project.

The default check is conditional on the
streaming verifier's raw maxima, joins and
terminal traces. Recompute every derived
field. The full check with `--replay` also
repeats the whole cell stream with the
checker's setup, signed high parts above
58 low bits and reverse-order matrix sums
as in 351.
Compare every retained field exactly. The
reference generator and verifier source
are shared between runs. The verifier's
validity is independent of the reference
generator being a good solver.

Repeat all [rejection tests of 351](../351-pulses/PLAN.md#rejection-tests-before-accepting-a-certificate)
including arithmetic limits, invisible cubic,
damaged joins, malformed input, an excessive
residual, a displaced vertex and bad winding
and energy examples. Check both launch masks
for degree wrap and reject interchanged
rising and falling quarters in the Python
setup checks. Failed controls, guards,
unresolved rounding or disagreement leave
the affected result open. Keep failed
forecasts including equalities on strict
tests.

### Evidence and cost

Keep these tables with all fields and
units of [351](../351-pulses/PLAN.md#evidence-and-adversarial-checks).

* `layers.csv` has 1,010 rows, m then n.
  Check the number of samples on each
  layer by summing the products of node
  counts over j. Require 352,800 through
  435,744. Each axis has 144 short and
  144 long intervals, so the extrema use
  opposite and matching degree choices.
* `endpoint.csv` has 42,048 rows, m then
  j then mode. Indeed the sum of p+q+1
  over a layer is 288·73. Include all
  terminal coefficients and vertices.
* `decisions.csv` has two rows in order.
  After the five 351 columns add j, Δ(1,j),
  K, the integer word and its signed count
  difference, then the reduced score at
  s=K−1/2, identical across rows. Require the
  four counts in the input pair histograms,
  the eight triple counts and every word
  histogram through K to sum to 72 for
  each mask and setting. Check 13/24 and
  7/12 at the two ends of the short-window
  score and require the score at K−1/2 above
  1/2 and at most one.

Each complete pass streams about 11 to
15 GB over a local pipe. Retain no raw
stream. The quadratic sample counts and
cubic matrix costs are larger than in 351.
Allow about twice its time per full pass,
with the two processes on separate CPUs
where available. Reserve the binary names
`particle-numbers-381-twomovies-trial` and
`particle-numbers-381-twomovies-certify`
exclusively in the working scratch build.
Remove them on success, failure and handled
interruption. Use no extra executable paths.
