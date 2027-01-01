# Change one collision without protecting the reader

Experimental · [Initial population](DROP_ASSOCIATIVITY.md) · [Exact sweep](single_change.py) · [Independent readout](change_counts.py)

**Of 45,656 directed changes in the larger experiment, 3,084 preserve the frozen arithmetic reading exactly. All 7,380 edits of a single coefficient by one fail.** The choice of change matters.

Start from each mixing table in the [census](DROP_ASSOCIATIVITY.md) admitting a positive reader. Keep its weights fixed. Replace one ordered output among AA, AB, BA, BB with any other allowed vector. Try every replacement without using the weights. Count both directions when both starting tables qualify. The changed table need not stay mixing or associative.

| Test | Cap one | Cap two |
| --- | ---: | ---: |
| Eligible starting tables | 18 | 439 |
| Changes tried | 504 | 45,656 |
| Same reading | 40 | 3,084 |
| Starting tables with any match | 11 | 389 |
| Changes retaining mixing | 304 | 36,164 |
| Same reading and still mixing | 12 | 1,872 |
| Still mixing with a different positive reading | 4 | 508 |

These counts condition on a successful starting table. Only 439 of 243,936 mixing tables at cap two admit a reading to freeze. Labels stay in one common frame.

If an output changes by v, the scalar law survives precisely when w·v=0. The [integer test](TABLE_CHANGES.md) needs the starting table to have a positive Perron reader. It imposes no spectral condition on the edited law. The independent calculation instead estimates weights using another bath and compares every candidate directly.

Strict positivity excludes changes that only add or only remove particles. At cap two there are 1,200 matches of total absolute coefficient change two, 1,122 of size three, 378 of size four, 308 of size five and 76 of size six. Size two trades one species for another of equal weight. Larger changes can trade unequal counts, such as B for I+A when their readings are two, one and one.

A change drawn with a density over the full three-dimensional output space hits the plane w·v=0 with probability zero. The positive discrete result relies on exact integer relations. A separate [switching test](SWITCHING_BATH.md) asks how to read a changing population when the common view does survive.
