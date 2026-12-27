# 398 · Why does adding one count cost sixteen more sites?

**The three open minima in [393](../393-gaps/)
are 22, 22 and 38.** Moving from N=128 to
129 adds just one allowed count, the prime
257. Even a sorter with arbitrary positions,
unequal weights and all labels built in
needs sixteen extra sites.

Take a wave with an unknown count from N
through 2N−1. Discard multiples of 2, 3,
5 and 7. A fixed device collects the wave
at several sites on the ring and must send
all the power to one of two outputs, prime
or composite. A single detection has to give
the correct answer with certainty.

| N | Primes | Composites | Previous bounds | Exact sites |
| ---: | ---: | ---: | ---: | ---: |
| 127 | 24 | 7 | 18 to 22 | 22 |
| 128 | 23 | 7 | 18 to 22 | 22 |
| 129 | 24 | 7 | 18 to 38 | 38 |

## What 257 changes

Take the distance between each prime and
each composite and divide by two, since
all survivors are odd. At N=128 the first
missing distances on this scale are 17,
22 and 38. There is a gap of 34, but none
of 44. Place 22 equally weighted sites at
0, 1/44, 2/44, …, 21/44 laps. This grid
separates the labels because none of the
scaled gaps is a multiple of 22.

Now **257 and 169 differ by 88**. Between
adjacent sites the prime wave makes exactly
two extra turns. The sorter would receive the same
state for a prime and a composite. The
resulting gap of 44 is the only new gap
in the entire list. At 38 sites, equally
spaced on a half lap, both it and all the
older gaps separate correctly.

## Why irregular spacing cannot save sites

Each count gives a vector with one entry
per site. The vectors for opposite labels
must be perpendicular. Their inner product
depends only on the gap. So when we make
a table of inner products for a string of
consecutive scaled counts, every required
gap forces a whole diagonal of zeros.
The number of independent vectors gives
a lower bound on the number of sites.

* In a table of size 22 just five pairs,
  each 17 apart, might overlap. No such
  pair can be parallel. Otherwise two
  consecutive steps of 17 would also give
  parallel vectors, violating the zero
  required at 34. The 22 vectors are
  independent. At equality the [additional
  row at 34](PLAN.md#why-22-and-the-equality-case)
  even forces equal weights and equal spacing
  after doubling each position modulo a lap.
* In a table of size 38 the possible
  overlaps connect the indices in one
  path, with steps of 17 or 22. A dependence
  along the path would have to survive in
  every added row. The [proof](PLAN.md#why-38)
  uses the extra zero at 44 and nearby
  rows to force an impossible overlap,
  larger than one between unit vectors.

## What if we remove just one count?

At N=129 removing either 169 or 257
restores the exact minimum of 22. Twenty
of the 31 single deletions still force
38. The other nine leave the minimum
open under these tests. For example,
removing 191 or 253 makes a 31-site
grid possible. Removing 181 or 247
makes a 33-site grid possible.

## Check the arithmetic

All forecasts passed. The [gap counts](holes.csv)
cover both directions for 64 distances on
each list. The [bounds](bounds.csv) cover
the three original promises and all 92
single deletions. A zero in the final
column means that the lower bound and
smallest working grid still differ.

From the project root run `python run.py 398`
or check the saved rows independently with
`python -B experiments/398-sorter/check.py --details`.
The programs also check the graph, algebra
and numerical inequalities of the proof.
