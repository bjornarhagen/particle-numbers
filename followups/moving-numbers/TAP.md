# What can move while the sum stays fixed?

Experimental · 1 January 2027 · [Program](tap.py) · [Original adder](STREAM.md) · [Product](PRODUCT.md)

**A new site distinguishes 1 + (−1) from (−1) + 1.** Its two readings are 1 and −1. All eleven old passive positions have identical histories for these two jobs in otherwise identical streams. Connecting this site preserves every one of those histories, even through later jobs. A sender moves differently.

This reader connects directly to two input sites. It learns something lost in the sum by visiting its sources. It cannot infer the order from the old sum alone.

## Change the drive once, then compare

Keep the original 40 links, four signed binary wires and reciprocal [edge law](bounded.py). Start at rest. On each wire independently write

    g[n] = 5s[n] + 6s[n−2]
    J[n] = g[n] − 2g[n−1] + g[n−2].

Apply J at the update n to n+1, using zeros before startup. The coefficients are 5, −10, 11, −12, 6. Use this same drive in both tests. Any extra site can connect to any subset of the four senders provided each sender gains at most one link. The extra sites start at rest and receive no commands.

For a sender of degree k and any passive site j the exact positions are

    X[n+1] = g[n] − k s[n−1]
    Yⱼ[n+2] = sum of adjacent s[n].

Thus an attached sender takes the reaction as a change of −s[n−1]. Every answer remains the same.

## Local proof

Reflect the signs if necessary so that the sender uses bits s,p,q at n,n−1,n−2. The receiving position at n+1 is p+r where −2 ≤ r ≤ 1. This includes any subset containing this sender. For degrees 10 and 11 the possible signed gaps X−Y obey the following bounds.

| p | s+q | Gap | Impulse into receiver |
|---|---|---|---|
| 0 | 0 | −1 to 2 | 0 |
| 0 | 1 | 4 to 8 | 1 |
| 0 | 2 | 10 to 13 | 2 |
| 1 | 0 | −13 to −9 | −2 |
| 1 | 1 | −8 to −3 | −1 |
| 1 | 2 | −2 to 2 | 0 |

The impulse is exactly s−2p+q. Summing over neighbors gives the second difference required at Y. The opposite reaction on the sender is −k times that difference, which together with the drive gives the second difference of X. The zero prehistory starts the induction.

## Why 5 and 6?

Suppose g = As+Bp+Cq with integer coefficients and require the same edge identity. For 010, the five possible gaps across both degrees and all other wires must lie in −13 through −9, forcing B=0. For 111 the five must lie in −2 through 2, so A+C=11. For 100 and 001 the unit impulse bounds require 4 ≤ A,C ≤ 6. The only pairs are (5,6) and (6,5), and the table verifies both. Adding degree 12 as another option gives six gaps for 010 and only five acceptable values.

These numbers belong to this graph and filter class. A rounded linear slope from 1/6 inclusive to 3/16 exclusive gives the same impulses at every visited gap. The cubic term is dispensable here.

## Changing links during a run

At update n it is sufficient that each changing wire was zero at n−3 and n−2. Both stored position vectors then match the new formulas. No other wire needs to stop. This uses an external switching schedule. Silence at n−2 and n−1 instead can fail.

Run `python3 -B tap.py`. The program checks 16 subsets, both drives, disjoint readers, 400 scheduled switches and failures of the old drive, overloading and mistimed changes. The old drive first loses a sum at tick four in a separate three-job test. This is a different input from the order example.
