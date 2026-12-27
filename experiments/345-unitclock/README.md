# 345 · Can an ordinary radius store any list of answers?

**Yes. At radius one, tick 197 singles out 2, 3, 5 and 7
among the counts from 2 through 7.** Tick 7,461 reverses
all six answers. We found every one of the 64 possible
patterns within the first 16,422 ticks.

Launch the wave with the arrow pointing right at the
origin. Read it there after a whole number of scaled
cycles. Use 0 for right and 1 for left. Count a hit
only when each direction is within 1/8 turn of its target.

| Hidden count | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Tick 197, six-count test | 0 | 0 | 1 | 0 | 1 | 0 | — | — |
| Tick 10,536, eight-count test | 1 | 1 | 0 | 1 | 0 | 1 | 0 | 0 |
| Tick 74,203, eight-count test | 0 | 0 | 1 | 0 | 1 | 0 | 1 | 1 |

If 1 means yes, choose tick **10,536** to mark the
primes from 2 through 9. Tick 74,203 reverses all
eight answers, marking primes with zero like tick 197
in the shorter test. These are the [first hits](ticks.csv)
for the respective words.
We supplied the answers when selecting the tick. The
same method works for any prescribed binary labels on
any finite list of distinct counts at least two. The
clock setting stores the list.

## How close can we get?

At integer tick t the angle is −2t√(n²+1) turns modulo
one. On a block [N,2N), N≥2, the angles can approach
**any** chosen directions together, even with this simple
radius. That part of [327](../327-retune/) extends to
radius one because the square roots in the block are
independent over the rationals together with 1.

Across a longer range some arrows move together. At
count 38 the angle is exactly 17 times the one at 2,
modulo one. To put the first arrow near zero and the
other near half a turn, their allowed deviations must
cover that half turn together. The first gets multiplied
by 17, so a common open tolerance δ must satisfy 18δ>1/2.

| Last count M on the list 2 through M | Half-width needed for every binary word |
| --- | --- |
| 2 through 37 | Any positive width |
| 38 through 238 | Greater than 1/36 turn |
| 239 through 1,392 | Greater than 13/198 turn |
| One width for every finite M | At least 1/(8√2) turn |

The last threshold is **sharp**. Equality works for every
finite list. Any smaller fixed width fails for some list.
This puts each arrow more than 1/4−1/(8√2) turns from
the decision boundary, about 58.2°. The [proof](PLAN.md#how-to-fit-all-binary-words)
uses the spacing of counts sharing a square root.
The tightest constraint comes from the chain
7, 41, 239, 1,393, … . Their angles are 5, 29, 169,
985, … times a common angle. Each multiplier after
the first two is six times the previous one minus its
predecessor. The same relation constrains errors.

## How much waiting?

We checked [131,072 ticks](ticks.csv) starting at zero.
With eight consecutive counts, **226 of 256** words
appeared. Both alternating words appeared once. The
word marking primes with one appeared twice, and the
reverse appeared three times. For each list
from 2 through M the limiting fraction of ticks hitting
a given word at 1/8 is 4^(−M+1+o(M)) as M grows.
This gives no deadline for the first hit. Covering every
word requires at least 2^(M−1) different ticks.

For a hit at tick t, one sufficient budget allows
1/16 turn of reading error, 1/(256M) tick of time
error and 1/[512 M (1+t)] of radius error together.
At nominal radius one a tick lasts 4π original time
units. The [clock calculation](PLAN.md#time-to-select-and-time-to-propagate)
covers both tracking the actual cycle length and
holding elapsed time fixed as the radius changes.
The effect of a radius error reverses sign between
those two choices.

## Why the easiest word can be the rarest

The all-zero word hits exactly at tick zero. We guessed
it would also hit most often in the long run on the chain
starting at 7. It **tied for last at all six lengths**
we tested from three through eight. The [exact table](patterns.csv)
gives these examples at a tolerance of 1/8 turn.
Flipping all the bits ties each result.

| Counts on the chain | Most frequent word starting with 0 | Fraction of ticks | All-zero fraction |
| ---: | --- | ---: | ---: |
| 3 | 001 | 18/845 | 7/676 |
| 4 | 0011 | 3/394 | 7/3,940 |
| 5 | 00110 | 15/5,741 | 7/22,964 |
| 8 | 00110011 | 120/1,136,689 | 7/4,546,756 |

**Explanation found after scoring.** Repeat 0011 and
stop at any length of at least three. This word and
its complement are always the two most frequent.
The constant words are the two least frequent. The
key is how many interior bits have different neighbors.
Each such disagreement gives two possible ways to
arrange the angular errors. The same count of
disagreements matters in [347](../347-wiring/PLAN.md), where
the camera has a different way to set the directions.

### Counting all the allowed angles

Number the chain from index 0 at count 7. For length
L≥4 write r for the last multiplier, D_i=1 when the
bits at i−1 and i+1 differ and zero otherwise, and
D for the sum over the interior indices. The limiting
fraction is 2^D/(4r) times

* 7+D₁D₂/2 if the first two bits agree,
* 7+(1−D₁)(1−D₂) if they differ.

Here is the proof. For errors |e_i|<1/8 put

    F=29e₀−5e₁,      f_i=6e_i−e_{i−1}−e_{i+1}.

As in the [three-count calculation](PLAN.md#the-first-two-obstructions-exactly),
F is an integer if the first bits agree, and an
integer plus 1/2 otherwise. For D_i=0 we need f_i=0.
For D_i=1 choose either sign of 1/2.

Fix all those signs and the final error w in (−1/8,1/8).
Allow the initial error e₀ to vary over [−1/8,1/8].
The interior equations have a unique solution for each
e₀. A nonzero solution of the homogeneous system with
zero endpoints would have an interior maximum absolute
value E>0 with 6E≤2E. This proves invertibility.
In the actual system any interior maximum at least
1/8 would give 6E≤2E+1/2, forcing E=1/8 and equality
at both neighbors. Repeating this would contradict
|w|<1/8. Thus every interior error is strictly in range.

Eliminating e₁ and e₂ gives

    7F+6f₁+f₂ = 197e₀−e₃.

The right side varies affinely. Its endpoint values
have opposite signs and absolute values strictly between
24½ and 24¾. Since the left side is a multiple of 1/2,
exactly the values of magnitude at most 24½ occur with
e₀ strictly inside. Integral F always allows −3 through 3
and one extra choice precisely when f₁=f₂=±1/2 with
the same sign. The extra occurs for half the sign choices
if D₁=D₂=1. For F half an odd integer there are seven
choices, increasing to eight just when f₁=f₂=0.

Each choice works for the entire range of w. The
corresponding interval on the common angle has length
1/(4r) since the last angle moves r times as fast.
The first two multipliers are coprime, so no choice
has several copies. The intervals are disjoint by
uniqueness of the errors. This proves the formula.

Each additional disagreement doubles the power of two
while the other factor stays between seven and eight.
All neighbors differ two places apart precisely for
the four words obtained by choosing the first two bits
then reversing each bit two steps later. The formula
favors matching first bits among these four. With D=0
it favors different first bits, leaving the constants
last. For L=3 the eight exact rows give the same ordering
of the extremes directly.

Run `python run.py 345` or
`python -B experiments/345-unitclock/check.py --details`.
The [driver](unitclock.py) and [checker](check.py)
agreed on 512 circle calculations and 384 timing rows.
The [plan](PLAN.md) scored **922 hits, six misses and
no unresolved comparisons**. The new formula above
explains the misses and was outside that score.
