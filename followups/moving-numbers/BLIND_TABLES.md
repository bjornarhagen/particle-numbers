# Search the collision rules before choosing a number

Experimental · [Previous identification test](HIDDEN_PLANE.md) · [Counting program](blind_tables.py) · [Independent census](tables_matrix.py) · [Why a reading exists](POSITIVE_VIEW.md)

**Thirteen of 4,096 labeled rules survive two structural requirements. All thirteen support ordinary arithmetic as a positive reading. Only one counts every particle equally.** The search never asks which coordinate, total or weighted sum should be the number.

## What was put in

Give a packet three kinds of particle, I, A and B, with nonnegative counts. Addition pools packets. For multiplication let every cross-packet pair contribute its table entry to a fresh packet. I is supplied as an identity, so its encounter with any species returns that species. For each of AA, AB, BA and BB independently allow any subset of {I,A,B}, including empty. A pair can therefore return zero, one, two or three particles. A repeated symbol such as AA here names an ordered pair.

These choices build in a unit, distributivity and one interaction per pair. They already pay for the ordinary counting product in the number of interactions. There is no direct model of time, energy or a speed advantage. What remains to explain is whether a **fixed reading of the output packet alone** can obey both operations, even with unequal particle yields.

## Two filters, before fitting any reader

1. Require exact associativity of the packet product. Bilinearity means checking basis triples suffices.
2. Require mixing in each argument. Holding any one species fixed, with a suitable partner each of the three outputs must be possible. Check this separately from the left and right. This is the transitivity condition for nonnegative multiplication tables.

We did not impose commutativity or a scalar target. The table generator ranges over all 8⁴ possibilities. A second implementation encodes them as 12 bits and checks the two full arrays of triple products by independent contractions.

| Associative | Mixing | Number of labeled tables |
| --- | --- | ---: |
| No | No | 3,363 |
| No | Yes | 687 |
| Yes | No | 33 |
| Yes | Yes | 13 |

All 13 survivors are commutative in this grid. Exchanging A and B gives seven classes, including one table fixed by that exchange. The counts refer to a finite design space with binary coefficients. They say nothing about a random law in nature. The [positive reading theorem](POSITIVE_VIEW.md) explains the 13 successes without fitting. A [second census](TABLE_CHANGES.md) asks how often different survivors admit the **same** reading.
