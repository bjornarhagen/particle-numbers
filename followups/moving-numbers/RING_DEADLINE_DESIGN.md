# A better deadline does not always transfer to another ring

Experimental · [Same observer](RING_ONE_TIME.md) · [Probability bounds](RING_BLIND_DEADLINE.md) · [Verifier](ring_deadline_design.py) · [Control](ring_deadline_design_check.py)

Keep the two Y₊ inputs together at 0, one a and a fourth particle of type E or a. All headings are fair, retention is full and the hop rate is one. Record just whether absorption occurred in a chosen interval (l,r]. With l = 0 this costs one weight reading. Otherwise it costs two.

On a five-site ring, changing the pair rate from one to eight and choosing an interval can cut a sufficient launch budget by over two orders of magnitude. **The favored placement changed when the ring grew by one site.**

| Sites | Pair rate | Extra particles | Interval | Necessary | Sufficient |
| ---: | ---: | --- | --- | ---: | ---: |
| 5 | 1 | a at 1, E at 2 | (0,1.5] | 1,155,363,063 | 3,296,232,323 |
| 5 | 8 | a at 1, E at 2 | (1.5,6] | 6,429,339 | 18,342,806 |
| 5 | 8 | a at ±2 | (1.5,6] | 5,345,447 | 15,250,478 |
| 6 | 1 | a at 1, E at 2 | (0,1.5] | 675,150,517 | 1,926,193,619 |
| 6 | 8 | a at 1, E at 2 | (1.5,6] | 4,458,090 | 12,718,864 |
| 6 | 8 | a at ±2 | (1.5,6] | 6,911,725 | 19,719,044 |

Each decision error must be at most 1%. These bounds concern independent repetitions of that bit. On five sites the second a helps the sufficient bound at rate eight. On six sites E wins by that criterion. The intervals between necessary and sufficient costs overlap. This does not prove which optimal decision needs fewer launches.

## Design and check

On five sites we screened all placements of the last two inputs with the first two fixed, including stacks. The score was the squared distance between square roots of the two binary probability vectors. Endpoints came from 0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16 and 24, stopping at 6 for rate eight. The unit-rate two-a winner (1.5,24] had a lower score than the E choice. Both rate-eight winners reached the upper edge of the grid.

The screening scores use floating point. The control certifies selected probabilities by integer and rational bounds with the same transition graph. It carries the placements to six sites using the same signed offsets and times, without re-optimizing. We changed both the clock rate and the observation interval in the cross-rate comparison. There is no assertion of a global optimum or an equal elapsed-time cost.
