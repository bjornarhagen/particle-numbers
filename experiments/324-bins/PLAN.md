# 324 · How fine must the camera be to count the turns?

Take one steady winding, one viewing position and one reported
angle. Tell the builder the count is in 1,…,N. Can we read the
**whole count** from that one report?

Without error N equal bins suffice. Look at x=1/N of a lap.
The N counts fall in distinct bins including the one at zero.
Fewer bins cannot give a different answer for each count.

Add the [coin-toss error of 321](../321-noise/PLAN.md#an-explicit-position-and-an-error-with-no-atoms).
It leaves gaps at every scale. An exact real report at a special
position can identify even an unbounded count. Here we pay for
the number of distinct angles the camera reports.

**Predictions.** For any fixed success target strictly between
zero and one the necessary and sufficient number of bins grows
like N² up to constant factors, even for a target at every count.
For perfect accuracy the tempting guess that N² bins suffice at
powers of two fails from N=4 on. We compare positions on the bin
grid with arbitrary positions and ask what changes if the possible
counts are all odd or we let one even count into that list.

## What the camera sees

Use B=4^b equal bins with b≥1. Put M=2^b. Choose the camera
position x in turns, fixed for the advertised list. Allow it to
change when building a camera for a different list. Use a known
starting direction. At count n report the integer part of
B(nx+T), reduced modulo B. Here

    T = Σ_{j≥1} ξⱼ 4^(−j)

uses independent digits, each zero or one with equal chances.
Thus B T = R+T′, where R is uniform on the M integers

    A_b = {Σ_{j=0}^{b−1} eⱼ 4^j,   eⱼ in {0,1}},

and T′ is independent with the same distribution as T in [0,1/3].
The final decision sees only the bin and knows the setup. No
extra measurement or encoding of n before the noise is allowed.

At any real position, even after conditioning on T′, each bin
has probability at most 1/M for a given count. The M possible
integer offsets are distinct. For L equally likely candidates
the best mean success therefore satisfies

    success ≤ min(1, B/(L M)) = min(1, M/L).

Indeed for each bin take the largest of its probabilities over
the candidates and sum, dividing by L. Randomizing the decision
cannot improve this. The same upper bound applies to the worst
success over the list. In particular a target 1−δ on 1,…,N
requires B≥(1−δ)² N².

## One position that works at every count in the range

Choose a grid position x=a/B, a an integer from 0 to B−1.
All possible bins are now exactly n a + A_b modulo B, each with
probability 1/M. For a multiple choice take the smallest
compatible count. This maximizes mean success for uniform
inputs. We will also bound its **worst** error probability.

Write C_b(t) for the size of the overlap of A_b and A_b+t
modulo B. A smaller candidate differing by d>0 fits a report
with probability C_b(ad)/M. For the set D of distinct positive
gaps anywhere in the list put

    F(a) = Σ_{d in D} C_b(ad)/M.

The union bound gives risk ≤F(a) at every input. Taking only
positive gaps uses the specified tie rule. This sum can exceed
one. F(a)=0 gives perfect separation.

### Why odd grid positions help

For the proof choose a uniformly among the odd integers below B.
We will then fix one good a. Assume d<B. Write d=4^j h where
h is indivisible by four.

* If h is even, no overlap is possible. The first differing
  base-four digit of two offsets in A_b, read from the units
  end, differs by one. After removing all powers of four their
  difference is odd. The same holds after reducing modulo B.
* If h is odd, ad modulo B is uniform among the B/(2·4^j)
  residues that are 4^j times an odd integer. Multiplication
  by odd h permutes the odd residues modulo B/4^j. For a
  given true offset, exactly 2^(b−j−1) other offsets agree
  on the first j low digits, differ at the next one, and have
  arbitrary remaining digits. Thus the mean of C_b(ad)/M
  is 2^j/M.

Let S(H) sum these numerators 2^j over the eligible gaps from
1 through H. The odd gaps contribute one each, the multiples
of four contribute twice the sum for the shorter list, and
the other gaps contribute zero. Hence

    S(0)=0,    S(H)=⌈H/2⌉ + 2 S(⌊H/4⌋) ≤ H.

The inequality follows by induction writing H=4q+r with
0≤r<4. For 1,…,N with N−1<B some single odd step therefore has

    worst error ≤ F(a) ≤ (N−1)/M.

For N≥2 and 0<δ<1 choose the smallest power of two M at least
(N−1)/δ. Then B<4(N−1)²/δ², so the claimed quadratic cost
follows together with the upper bound on success. This proves
existence of one fixed position for all these counts, with
probability taken over the measurement error alone.

For the N odd counts 1,3,…,2N−1 the even gaps contribute
2 S(⌊(N−1)/2⌋)/M to the mean of F. This too is at most
(N−1)/M when 2N−2<B. Add the possible count 2 for N≥2.
The new positive gaps are all odd numbers up to 2N−3.
The mean increases by exactly (N−1)/M. This compares averages
over odd grid positions. A particular position may escape any
cost from the extra count.

### What the construction costs

To find a position minimizing F among the odd steps, precompute
the table C_b from C₀=1 on the single residue modulo one.
For t=4u+r its values for r=0,1,2,3 are respectively

    2 C_{b−1}(u), C_{b−1}(u), 0, C_{b−1}(u+1).

This follows by matching the low digits and carrying in the
last case. Reduce the arguments in the smaller table. Filling
the successive tables takes O(B) integer operations. Checking
all odd positions then takes O(B N) table lookups for these
lists. Store O(B) integers, or compute individual overlaps by
the digit recurrence in O(b) steps. Reading out by trying each
count against the allowed offset digits costs O(N b) digit
checks. This is one construction. We make no optimality claim
for the computation or the position search.

These readings use exact placement. For a separate placement
allowance one can add a known phase of 1/(3B) turn to the
starting direction. Every allowed report then lies between
1/3 and 2/3 of the way through its original bin. For counts
through N this tolerates a position error strictly below
1/(3BN) of a lap. At quadratic bin cost that sufficient
placement allowance scales like N^(−3). The numerical tests
use zero starting phase and exact positions throughout.

## Can perfect accuracy fill every bin?

Take N=M and the consecutive counts. With a completely free
choice of M shifts of A_b the answer is yes. Choose the shifts
from 2 A_b. Adding a digit in {0,1} and one in {0,2} makes
every base-four digit exactly once, with no carries. The
camera has to realize the shifts by looking at **one** x.

We predict that for b≥2 no real x gives even probability-one
success on all N counts. The same holds for N counts in any
arithmetic progression with nonzero step, including odd counts.
The following proof also permits a common starting phase.

For a candidate let J be the integer part of its ideal angle
in bin units and u the fractional part. The report can always
give every bin of J+A_b with positive probability. Indeed
u<1 and T′ has positive probability arbitrarily near zero.
If u>2/3 there is also positive probability of a carry giving
J+1+A_b. This adds at least one new bin. Thus to separate M
candidates the M translates J+A_b must partition all B bins.

### Why the shifts would have to share a parity

Suppose the shifts form a set Y giving such a partition.
For any odd l let z=exp(2πil/B). Summing z to the power of
each bin index gives

    0 = (Σ_{y in Y} z^y) ∏_{j=0}^{b−1} (1+z^(4^j)).

No factor on the right in the product is zero, since the order
of z^(4^j) is at least four. The shift indicator has all odd
Fourier coefficients zero, so by discrete Fourier inversion
it repeats after B/2. At b=1 this already proves equal parity.

For larger b keep one representative from each pair of shifts
separated by B/2. Modulo B/2 these representatives and A_b
tile once. Indeed each bin in the smaller circle corresponds
to exactly the two original bins related by that shift.
Now A_b consists of A_{b−1} and its translate by B/4.
Reducing once more modulo B/4 gives an exact tiling by the
representatives and A_{b−1}. Each lower bin had two lifts,
both accounted for by the last digit. No two representatives
can become the same shift. By induction their parity agrees.
The reductions preserve parity for b≥2.

### One viewing point cannot supply those shifts

Take unwrapped ideal angles in bin units. Along the progression
their successive differences are constant. After taking integer
parts the step has at most two consecutive integer values.
The required common parity forces every step to be the same
even integer t. Thus Y would itself be an arithmetic progression
modulo B. The vanishing sum above with l=1 and the geometric
sum formula require B to divide M t. Consequently t is a
multiple of M, hence of four for b≥2. The shifts all agree
modulo four. Adding A_b reaches just two of the four low
digits, contradicting the partition. For b=1 the two consecutive
counts do fit at x=1/2.

This rules out exact filling. It leaves open the cost of the
best perfect camera on growing ranges. A weaker sufficient
bound comes from counting the gaps with any possible overlap.
For odd a and d=4^j h with h odd and 0<d<B, the mean of the
indicator C_b(ad)>0 is

    2·3^(b−j−1) / (B/(2·4^j)) = (3/4)^(b−j−1).

Indeed the signed differences have low digits zero up to
place j, then ±1 and then arbitrary digits 0,±1. These
representations are distinct modulo B by successive reduction
modulo four. For h even the indicator vanishes. Over gaps
through H<B, the expected number of overlaps is at most

    Σ_{j=0}^{b−1} (H/4^j)(3/4)^(b−j−1) ≤ 2H(3/4)^b.

When this is below one some grid position works perfectly.
For H=N−1 this gives sufficient cost O(N^(log(4)/log(4/3)))
bins. The gap between this estimate and quadratic growth is
important. The numerical checks below cannot settle the exponent.

## Exact tests before scoring

No numerical pilot. Use standard Python, integers and fractions.
There are no input tables. Use the following three lists.

| Name | Candidates | Size |
| --- | --- | ---: |
| consecutive | 1 through N | N |
| odd | the first N positive odd counts | N |
| extra | those same N odd counts together with 2 | N+1 |

For packing, record the largest N working for each list.
Use zero if even the first list member together with the extra
count cannot be separated. Cap the search at M, or M−1 for
extra, by the bound on mean success. For finite precision on
the grid all possible prefixes have positive probability.
Off the grid distinguish success with probability one from
success for **every** possible digit sequence.

### Grid positions

For b=1,…,6 and every integer 0≤a<B save b,a and the three
packing sizes at x=a/B in `positions.csv`. In `bins.py` use
the overlap table to find the first conflict as counts are
added. In `check.py` independently shift the sets of allowed
bins as integer bit masks and check for collisions. Require
the coverage bound for all lists and the strict bound below
M for consecutive and odd at b≥2.

For b≥2 test the odd-count packing size against the preceding
depth's consecutive packing size at every position. For odd a
the size should be twice the preceding size at a reduced modulo
B/4. Indeed differences 2d with d odd cannot collide, and at
each even d=2j the overlap vanishes precisely when C_{b−1}(ja)
does. For even a the size should equal the preceding size at
a/2 reduced modulo B/4 by the same recurrence. Require extra
capacity at most the odd capacity. At a equal to 2 modulo four
expect equality whenever the odd size is below M. The extra
gaps are odd, so multiplication by a gives a difference equal
to 2 modulo four, impossible for two prefixes.

### Positions chosen for high confidence

For b=2,…,6, N=M/4,M/2,M and each list choose the odd a
minimizing F, breaking ties by smallest a. Use the actual
distinct positive gaps, including the single gap 1 for extra
at N=1. Save b, N, list name, chosen a, mean F across odd a,
mean number of gaps with positive overlap across odd a, chosen
F, worst success and mean success under the smallest-count rule
in `tradeoffs.csv`. Include the unconditional upper bound
min(1,M/L) on mean success. Reproduce both means by the gap
formulas above. Test the two risk bounds from F and its mean.

The driver enumerates all prefixes at the chosen position and
awards each report to its smallest compatible count. The checker
counts newly covered bins in increasing order of candidate count.
It obtains overlaps independently from all pairs of prefixes.
Require agreement even on ties. **Guesses.** At b=6 for each
of consecutive and odd, N=M/4 gives worst success at least .95.
At N=M predict mean success at least .70 and worst success
at least .50 on each of those lists at b=6. These guesses challenge
whether optimizing the sum suffices for strong performance.
We do not assume the winning position is optimal for either
actual score.

### Arbitrary real positions

For b=1,…,4 and each of the three lists save in `packing.csv`
the maximum N and smallest attaining position on the grid,
then the same two quantities for unrestricted x in [0,1)
under each of the two error conventions. Use exact rational
positions. To make the sweep finite, set Bx=a+v, 0≤v<1.
For fixed n the starting shift changes when nv crosses an
integer. A second translate of the prefix set one bin higher
is possible when the fractional part of nv exceeds 2/3, also
at equality if every error sequence is allowed. At equality
the extra report requires tails consisting entirely of ones,
an event of probability zero.

In the driver visit every such breakpoint for all the tested
counts and one midpoint per intervening interval, including
the final interval to 1. Use the overlap recurrence on the
one or two shifts for each count. Only collisions between
different counts matter. The support at each left endpoint
is contained in the support immediately to its right, under
either convention. Thus the smallest attaining position exists
and the checker can visit just the breakpoints. Use a common
integer scale for the fractions there and the bin masks above.
Require the two unrestricted maxima to be at least the grid
maximum, with the all-sequences maximum at most the
probability-one maximum. Verify every saved witness and the
strict upper bound for the two progression lists at b≥2.

**Competing guesses.** For at least one depth and list, an
off-grid position fits strictly more counts with probability
one. For a separate test predict that requiring every possible
error sequence costs no capacity at any tested depth or list.
Also predict that at some depth b≥2 among these four the best
grid position fits strictly fewer odd counts when the extra
even count has to fit as well. Retain all counterexamples to
universal claims.

Verify all reported fields and row counts independently.
Implementation disagreements leave the affected tests unresolved.
Reject each failed prediction separately and retain every miss.
The finite sweeps test the costs on small lists. The proof for
growing ranges depends on the overlap and tiling arguments.
