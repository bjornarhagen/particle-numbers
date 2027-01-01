# What did we supply and what does the search select?

Experimental classification · [Four experiments](ONE_VIEW.md) · [Scope of bounds](ONE_VIEW_BOUNDS.md) · [Verifier](one_view_search.py) · [Control](one_view_controls.py)

**Within one explicit template only two of the 45 contact pairs work. They are mirror choices under exchange of B and C.** Multiple stock settings work with either. This is a retrospective search after finding a construction. It tests dependence on choices, without establishing independent discovery.

## First search

Supply the binary table, positive weight sensor, initial 2P+I, and exactly two different unordered pair types, allowing either orientation. Ask that the final weight decrease be independent of the reaction order, linear in all four counts of arbitrary P and sensitive to exchanging B and C. Do not specify any contact types or the coefficients.

For each choice enumerate all terminal weights on basis inputs and on small packets. A difference between schedules, a disagreement with the unique linear candidate from the basis, or equal coefficients for B and C rules out the choice. All rejected choices have finite witnesses. The two passing choices have proofs for all counts.

* II with BB gives 2i+b by [counting the emitted identities](ONE_VIEW.md).
* II with CC gives 2i+c by the same argument with the types exchanged.

A separate sensitivity screen repeats the finite test for one to four copies and zero or one extra particle of each kind. The results in seed order empty, I, A, B, C are

| Copies | Empty | I | A | B | C |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 0 | 0 | 0 | 0 |
| 2 | 0 | 2 | 2 | 2 | 2 |
| 3 | 0 | 0 | 0 | 0 | 0 |
| 4 | 2 | 4 | 4 | 4 | 4 |

Counts outside the original template refer only to passing that finite screen. The I seed is convenient and the two-copy choice clears a parity remainder. Neither has been singled out as a universal constant.

## Second search

For each surviving contact pair, try every preparation P=LXR with L,R chosen independently among the four basis particles. This includes doing nothing on either side. Sixteen settings give twelve distinct linear decrease rows. Among the 495 ways to pick four different rows, 380 are invertible. Twelve admit strictly positive coefficients expressing the original weight as a combination of the four decreases. Four of those twelve work with equal coefficients.

These counts are the same for both mirror choices. The calculation replaces one row at a time by the weight row and takes a determinant ratio to solve for the coefficients exactly. The control independently checks equal sums. Positivity is a useful extra condition. It lets the observer tell when all decreases have finished, while matrix inversion alone would require knowing the final readings.
