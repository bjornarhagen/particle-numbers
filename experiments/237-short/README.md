# 237 · How long must an ambiguity example be?

**26,717 slots suffice for all five exclusions** in [233](../233-minimum/).
For the nine-reading case the previous proof needed over 15 billion
slots. That large number came from the integer solutions used in the
proof. We found smaller solutions that preserve the required ties.

The main forecast of 10,000 slots **failed** at budgets seven, eight
and nine. These are upper bounds on the lengths needed to prove
ambiguity. The smallest lengths remain open.

## The tradeoff, now with shorter examples

Use the signed groups and grid wave of [148](../148-mixed/), at
tick 2,100 only. Each measured mean is Y(s,t)/(n s²t), where
Y(s,t) sums hᵢ(s)² hᵢ(t) and hᵢ(s) counts marks in s slots ending
at i. The observer knows n and chooses any fixed set of r or
fewer pairs 1≤t≤s≤10.

| r | Error per mean allowing ambiguity | Pairs checked | All n from |
| ---: | ---: | ---: | ---: |
| 6 | 0 | 72 | 6,076 |
| 7 | 1/(700n) | 151 | 13,259 |
| 8 | 1/(600n) | 375 | 23,022 |
| 9 | 1/(384n) | 368 | 26,717 |
| 10 to 55 | 1/(300n) | 3 | 69 |

The [working menus](../233-minimum/README.md#simple-decoders-found-after-scoring)
still give the correct winding for **every** n≥69 at each
positive budget threshold with **strictly smaller** errors.
At the listed length and beyond, for **every** choice of readings
some pair of rings with different windings has overlapping error
intervals on all of them. A different choice may require a different
pair. The midpoint is admissible for both.

## A pair you can draw

Read each signed number as a three-mark group followed by the
indicated spacing to the next start. Positive groups mark 0,2,6
from the start. Negative groups mark 0,4,6.

    A   +18  +13  +11  −16  −11
    B   −13  −11  +18  +16  +11

Each ring has 69 slots. The opposite-sign neighbors match by
spacing and order. The two like-sign gaps at 13 and 16 exchange
signs. The 13-slot gap contributes zero to W, but the 16-slot
gap contributes −1 in A and +1 in B. The +18 contributes +1 to
both, so **W is 0 versus 2**.

Of the thirteen short pattern counts in 233 only U₉ changes.
The only raw differences occur at (10,t) with t=3,…,7. Each
has magnitude two, so the largest difference of means is
2/(300n), at (10,3). Even reading **all 55** permits ambiguity
with half that error. Replace 16 by 17 to cover 70 slots.

Remove the +18 entries and replace 16 by 14 to make a pair of
length 49. Insert any positive group before a positive group
in each ring, with the same new spacing. This adds one matching
(+,+) gap. The change in each raw count and winding is the same
on both sides. Two or more insertions with spacings from 11
through 18 supply any extra length of at least 22, giving every
n≥71. The 49-slot example itself is used only for counting.

## How the shorter proofs work

The [driver](short.py) starts from the old 1,995 witnesses. For
each one it finds integer changes to the group counts that leave
all missed readings fixed. It tries these changes themselves if
they affect W. It also subtracts multiples to shrink the old
differences. Unused choices of signs and gaps help compress the
two rings further. We retained examples of at most 100,000 slots.

The [969 surviving pairs](pairs.csv) suffice to check the result
without reproducing this search. Each row gives the two lists of
signed gaps, their windings and their 55 raw counts in order of
increasing s, then increasing t. The [checker](check.py) expands
both rings into binary words, counts the windows and computes
W from the triple counts of [193](../193-forecast/). To test
coverage it asks whether r readings can detect every pair. It
branches over ways to detect a pair still missed. All branches
fail. At 99% of each positive threshold, the winning menu from
233 detects every pair of its budget.

After scoring we counted just 18 retained pairs longer than
10,000 slots. The longest, pair 241 at budget nine, has 26,695
slots and ties **17** readings exactly. The search aimed to
preserve whole sets of ties. Replacing that pair with several
others that each preserve fewer ties may lower the bound again.
The extra 22 slots in the guaranteed length allow all pairs
to reach a common n by insertion.

The driver's first attempt counted the short window from the
same start as the long one. Its comparison against the rows of
233 caught the mismatch before any table was imported. We
corrected it to use the last t slots, so the windows end
together. The independent checker also used common endpoints.

Run `python run.py 237` with 233 available to regenerate.
Run `python -B experiments/237-short/check.py` for the standalone
verification. See [coverage](coverage.csv), [controls](controls.csv)
and the [plan](PLAN.md). No new wave integration was used.
