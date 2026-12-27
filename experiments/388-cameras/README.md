# 388 · Six views identify the permanent turn

**Six short views give the right count with
probability one if we use earlier answers to decide where
to look next. Fix all positions in advance
and we need twelve.** To find the starting
block as well as the count, the minimum rises
from six to eight with feedback. Twelve fixed
positions still suffice.

These are the two launches of [381](../381-twomovies/).
The 72-block ring ends with zero turns for C
and one counterclockwise turn for D. Pick a
launch by a fair coin and hide the starting
position uniformly on the ring. A view reads
the launch velocity over half a block. It
reports a mark if any part of the upward pulse
is visible.

## Follow a six-view rule

Measure each offset in blocks from the original
hidden position. Ask first at 0 and then at 3.
The third and fourth offsets depend on the
answers so far. Use 0 for blank and 1 for a mark.

| First two answers | Third offset | Fourth if third is blank | Fourth if third is marked |
| --- | ---: | ---: | ---: |
| 00 | 7 | 56 | 10 |
| 01 | 16 | 8 | 2 |
| 10 | 8 | 22 | 22 |
| 11 | 28 | 58 | 53 |

For example, C starting in block 0 gives
**011011** at offsets 0, 3, 16, 2, 23 and 28.
After the last answer no D start fits.
C still fits at blocks 0, 47 and 59.

The [full rules](policies.csv) list one
question per row. Use question 1 with
`adaptive=1` for the rule above. Start at
node 1. At node i read its position, then
go to 2i for a blank or 2i+1 for a mark.
Eliminate starts that disagree with each
answer. At a node without a row the remaining
starts agree on the requested result.

The 63 questions in that rule cover every
branch down to the sixth view. **Every path
uses six views** under this rule. The separate
rule for both count and block uses seven views
for 112 starts and eight for 32, averaging
7²⁄₉ over the 144 possibilities. We optimized
the worst case. A different rule might save
views on average.

## Why five views cannot guarantee the count

For each launch there are 72 possible starting
blocks. For almost every starting position
within the block, a view shifted by a whole
number of blocks reads exactly one bit. Even
if we give away that position within the block,
a half-block view at any offset can depend on
at most one bit. No extra detail in an early
movie determined by this interval can raise
the best score. See the [reduction](PLAN.md#why-a-finite-binary-decision-problem-suffices).

Starting exactly on a block boundary would
give all blanks at integer offsets. The uniform
position law gives this event probability zero.

Start with all 144 possibilities. A set is
solved when only one launch remains. With
one look left and both launches still possible,
we need a position where every remaining C
gives one bit and every D the other. With
more looks we test each position in turn.
It works if **both** possible answers leave
sets solvable with one fewer look. The first
offset can always be zero by shifting the
hidden origin.

At depth five every way of continuing fails
on at least one branch. This is an exhaustive
finite calculation. Reusing identical sets
with the same budget leaves at most 20,167
sets to expand before the last-question test.
For both count and block, seven binary views
could distinguish at most 128 of 144 starts.
The eight-view rule reaches the required 144.

## Why twelve fixed positions are necessary

Compare C with D shifted back by one block.
The patterns agree everywhere except possibly
at blocks numbered 2 modulo 3. Shift D back
by 17 blocks and only blocks numbered 1 modulo
3 can disagree. At 18 only multiples of three
can disagree. For any of these tests the hidden
start can move the exceptional blocks under
any one of the three groups of fixed positions.

Inside a group the 24 possible positions follow
the seed string of 381. The three comparisons
test gaps of 11, 5 and 6 in that string. The
chosen positions in **each** group must detect
a difference for each gap at every cyclic shift.
Checking all subsets through size four gives
a minimum of four positions per group. Thus
we need at least 3·4=12 fixed views even to
identify just the launch.

Here are two sets attaining the bound. All
offsets refer to the same hidden origin.

| Required answer | Fixed offsets in blocks |
| --- | --- |
| Launch | 0, 1, 2, 3, 4, 11, 14, 24, 25, 38, 51, 52 |
| Launch and block | 0, 1, 3, 4, 11, 23, 24, 25, 47, 51, 52, 59 |

## With fewer views

The [best scores](scores.csv) below count
correct answers out of 144 equally likely
possibilities.

| Views | Launch, fixed | Launch, feedback | Both, fixed | Both, feedback |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 72 | 72 | 1 | 1 |
| 1 | 72 | 72 | 2 | 2 |
| 2 | 72 | 72 | 4 | 4 |
| 3 | 84 | 84 | 8 | 8 |
| 4 | 100 | 110 | 16 | 16 |

Two [predictions](PLAN.md#predictions-before-searching)
missed. With feedback four views got 110 right,
above the predicted limit of 108. Five views
still failed to guarantee the count. Neither
search reached a work limit.

## Check the results

Run `python run.py 388` for a fresh search or
`python -B experiments/388-cameras/check.py --details`
to check the saved results. Both use standard
Python. The [driver](cameras.py) maximizes the
number correct using one set of 144 possibilities.
The [checker](check.py) keeps the two lists
separate, minimizes errors and follows each
rule from all 144 starts. Both reconstruct the
launches and reject damaged rules. They use
no wave measurements. Interpreting C and D as
permanent turns relies on the separate
[continuum proof](../381-twomovies/).
