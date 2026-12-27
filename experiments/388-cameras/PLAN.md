# 388 · How many short movies identify the launch?

Two cannot beat chance on the first
[selected pair of 378](../378-screenwaves/).
Three can achieve 7/12. How many make a
wrong identification impossible? Use the
same pair as [381](../381-twomovies/). The
identification problem stands on its own,
regardless of which permanent turns can
be certified.

## Two questions about a hidden position

Divide a ring of length 8π into 72 blocks
of width H=π/9. Pick one of two masks with
equal probability and hide the starting
position uniformly on that ring. Number the
blocks from zero in the following order.

    C 000110111111001110001001111110001110110001001110001001000000001110110110
    D 001101111110001110010001101110001101100000001110010010000010011111101110

At launch use velocity −4 with a C²
pulse added on the central half of each
marked block as in [381](../381-twomovies/PLAN.md#fix-the-physical-inputs).
The velocity exceeds −4 throughout the
interior of a pulse. Both launches use
identical pulses and start with the same
constant field.

Allow exact observations whose incoming
signals lie in one launch interval of
width at most H/2. This includes the
velocity on that interval. The observer
knows the masks and the orientation. For
each look choose the center offset from
the hidden origin. Compare fixed offsets
with offsets that can depend measurably
on earlier answers. Independent randomness
is allowed.

For each rule ask for either

1. the correct mask C or D, or
2. the correct mask and the index of the
   block containing the hidden origin.

The score is the probability of getting
the whole requested answer right. By
certainty we mean score one with a fixed
worst-case limit on the number of looks.
Events of probability zero under the
uniform origin, such as starting exactly
on a block boundary, do not count.

### Why a finite binary decision problem suffices

Give away the position within the starting
block and fix the random seed. There are
still 144 equally likely states, one for
each mask and starting block. At any new
offset the position within its block is
known. The requested interval can meet
possible pulse interiors only in the block
containing its center. By finite propagation
as in [358](../358-pairs/PLAN.md#why-any-two-movies-agree-in-law),
the whole observation can therefore be
generated given that block's bit. Even a
center exactly on a boundary only sees the
baseline. Each question can be replaced by
a binary question with an integer offset.

Conversely use offsets pH, p=0,…,71.
Ask whether the velocity anywhere on the
centered interval exceeds −4. Except for
starting at a boundary this gives precisely
the bit at block j+p modulo 72, with j the
hidden starting block. For every finite
budget the best binary rule therefore
gives the best physical score. Conditioning
on the extra position and seed cannot raise
the average above that optimum. This also
proves the reduction for certainty.

Question 2 asks for the discrete position.
After solving it one extra look at a known
mark suffices to recover the continuous
position almost surely. An open piece of
pulse determines the within-block position
by [381's slope argument](../381-twomovies/PLAN.md#when-one-interval-can-help).

## Predictions before searching

* At four looks predict the best adaptive
  mask score strictly exceeds the best fixed
  score. Predict both exceed 7/12 but stay
  below 3/4. For mask and block together,
  predict four fixed looks attain 16/144,
  the binary leaf bound.
* Predict five adaptive looks suffice to
  identify the mask and four do not. Predict
  eight adaptive looks are necessary and
  sufficient to identify both mask and block.
* Predict both fixed tasks have the same
  minimum, twelve looks. More generally,
  predict both attain the lower bound 3t
  derived below and each needs strictly
  more looks than its adaptive counterpart.

These use previous two- and three-look
results and the explicit structure of the
masks. No pilots or input tables. We will
keep every miss. If a search reaches a work
limit we will keep the proved bounds and
record any undecided prediction separately.

## The lower bound for fixed positions

Construct both masks independently from
the 24 bits

    b=011101001101100100000111.

From every marked j put ones at 3j plus
0,1,17 in C and at 3j minus 0,1,17 in D
modulo 72. Each has 36 ones. For block
3k+r this means

| r | C | D |
| ---: | --- | --- |
| 0 | b_k | b_k |
| 1 | b_k | b_(k+6) |
| 2 | b_(k−5) | b_(k+1) |

Subscripts in b wrap at 24. Require all
144 shifted strings to be distinct.
Compare C at block i with D at i−h.
Each listed h leaves only one residue
where a difference is possible.

| h | Residue of i | Entries compared | Gap in b |
| ---: | ---: | --- | ---: |
| 1 | 2 | b_(k−5), b_(k+6) | 11 |
| 17 | 1 | b_k, b_(k−5) | 5 |
| 18 | 0 | b_k, b_(k−6) | 6 |

For any fixed set of requested positions
write T_r for the set of k with 3k+r
requested. Fix r and one row h. Choose
the starting block j for C so that the
indices j+3k+r are in the exceptional
residue. Take j−h as the starting block
for D. All other requested residues agree.
Vary j in steps of three and the comparisons
on this residue go through all translates
of the indicated gap. Therefore **every**
T_r must have the following property.

    For each g in {5,6,11} and each i modulo 24,
    some k in T_r satisfies b_(k+i) ≠ b_(k+i+g).

Let t be the smallest size of a set with
this property. Any fixed rule achieving
certainty uses at least 3t looks. The
argument applies even to identifying the
mask alone. We need an actual separating
set to show when the bound is attainable.

### Find a fixed witness

Test t=1,…,7 in order by subsets containing
zero, since a shift preserves the property.
For the first successful size retain all
passing sets, adding all their translates
and removing duplicates. If the search finds
none, retain t≥8 and use the fallback below.
The driver combines bit sets for translates
covered. The checker uses the differences of
the cyclic strings independently and tests
disjointness from every translate of a
candidate. Check the three exceptional rows
directly at every block as well.

At the first successful size search for
a witness of length 3t by testing triples
(T₀,T₁,T₂) from that pool, with 0 in T₀.
This normalization loses no solution. A
common translation by a multiple of three
simply renames the starting blocks. Order
each set by increasing entries and use
lexicographic order on tuples and triples.
Stop separately for each task at the first
witness. A set succeeds if no two states
with different required answers have equal
bits at all its positions. Equivalently keep
one bit per pair requiring separation and
intersect masks of still equal pairs. There
are at most 144·143/2=10,296 such pairs.

Use at most two million triples. If all
triples fit and all fail, raise the lower
bound by one. An interrupted enumeration
proves no such increase. As an additional
upper bound whenever needed, repeatedly
choose the position separating the largest
number of remaining conflicting pairs,
choosing the least position on ties. Stop
at zero conflicts. This must finish by
72 looks because the shifted strings are
distinct. For fixed policies save positions
in numerical order.

## Scores from zero to four looks

For a set of states S, with no looks left,
the best number correct for question 1
is the larger label count. For question 2
it is one if S is nonempty, zero otherwise.
For fixed offsets sum these quantities over
all groups with the same answer string.
Enumerate all subsets of size d through four,
including the empty set. When d>0 fix zero
as one position by cyclic symmetry. Repeated
positions can only discard information, and
unused observations can be ignored.

For adaptive looks let V(S,d) be the best
number correct. Start with the no-look
values just given. For a position p let
S₀(p),S₁(p) be the two resulting subsets.
For d>0 use

    V(S,d)=max_p [V(S₀(p),d−1)+V(S₁(p),d−1)].

Indeed each child policy can be chosen
independently once the first position is
fixed. At the root again take p=0. Stop
early if every required answer is the same,
or if the upper bound from the number of
states or possible leaves is already attained.
For mask recovery use the number of states
as the upper bound since a leaf can be right
on multiple states. For joint recovery take
the smaller of the state count and 2^d.

The driver represents S by one 144-bit
integer and splits by bit operations. The
checker uses separate position sets for
the two masks. For fixed sets the checker
can count the answer strings directly over
all starting indices. For adaptive sets
minimize the number wrong. At every budget
require the joint score no higher than the
mask score, adaptive no worse than fixed
and neither score decreasing with budget.
For mask identification the first four
numerators must be 72,72,72,84 by 378.
For joint identification require at most
2^d correct at depth d.

## Adaptive certainty

Use the same recursion with a yes or no
answer. Stop at a state with one common
required answer. Otherwise a position
works exactly when it splits the set and
both children can be solved one step
sooner. Skip constant questions. For joint
recovery reject sizes above 2^d immediately.
With one look left one can instead intersect
the positions separating opposite answers.
For the mask question these must give one
bit for all C states and its opposite for
all D states.

Start at the smallest budget consistent
with the scores. If four looks fail this
is five for the mask and eight for joint
recovery. For the latter use 2⁷<144. Try
successive depths through eight. Use p=0
at the root. Else order splits by increasing
larger child size, then by increasing sum
of conflicting unordered pairs in both
children, then by increasing p. Test the
larger child first, zero child first on
ties. At one remaining look take the least
working position. Retain the first working
split at every node. Use no question after
the target is determined.

Cache by S and remaining depth for all
nonterminal calls with at least two looks
left. Cap these distinct expanded calls at
100,000 per depth search. This covers depth
five outright. With the root normalized,
through three answered questions there are
at most

    1+2+4·71+8·binomial(71,2)

such states, since the order of questions
along a path does not affect the surviving
set for those bits. If a deeper search
reaches the cap, leave it undecided. Take
one above the last proved impossible depth
as lower bound, including the leaf bound
for joint recovery. For an upper bound
use the best successful depth through
eight. If none is available, split greedily
by the stated ordering at each node. Also
allow asking the fixed witness in sequence,
stopping as soon as solved. Keep the shorter
maximum depth, preferring the greedy tree
on ties. In all cases certify an upper bound
by checking the stored tree on every state.

## Evidence and controls

Use standard Python only. Compare all
scores and bounds with the independently
computed results. Use no floating point.
Reconstruct policies by the prescribed
order and check every field, row count
and action. Reject an invalid or missing
question, a repeated question along one
path, an unresolved leaf, an unreachable
stored action or a policy omitting one
of the states. A fixed sequence may keep
asking even after a subset becomes pure.
In its adaptive version omit constant
questions. Test rejection of an empty
policy, a position 72 and a deleted
essential question. A discrepancy leaves
the affected claim open.

* In `scores.csv` give four rows. Use
  question 1 then 2, fixed before adaptive
  with flags 0 and 1. Save question, flag,
  the five optimal numerators at budgets
  zero through four out of 144, t or its
  lower bound if exhausted, lower and upper
  bounds on depth and a 0 or 1 for hitting
  any search cap on that row. For comparing
  depths use proved bounds only.
* In `policies.csv` give the same question
  and flag, then node and position. Within
  each group give the nodes in increasing
  order. For fixed offsets use indices
  1 through the witness length. For an
  adaptive tree use node one for the root,
  2i for a blank and 2i+1 for a mark at
  node i. Save only questions. The surviving
  states determine the answer at a leaf.

At four looks there are under 60,000 fixed
sets after normalization. The largest
fixed lower bound search uses under 150,000
subsets through size seven with zero included.
Each adaptive expansion tests at most 72
positions. The caps limit the deeper search
and the product of the three fixed pools.
Aim for seconds to a few minutes per pass.
The hidden-origin reduction and necessity
of the three separate residue tests need
proof review.
