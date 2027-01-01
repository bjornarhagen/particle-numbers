# How much must the receiver remember while it waits?

Experimental theorem · [Receiver](COUNTED_COMPARE.md) · [Verifier](compare_memory.py) · [Control](suffix_checks.py)

**For two twelve-letter packets the comparator needs at least 41 bits of state if it counts its own arrivals. If the final step is signaled externally, 12 bits of working memory suffice.** Both figures concern the same ideal A/B stream with arbitrary order. The second instrument has moved some work into the delivery mechanism.

## Exact model and result

Write M=2T for the promised number of labels. A complete stream has T+d copies of A and T−d copies of B for any integer |d|<K, with 2≤K≤T+1. All these totals and their permutations can occur in the [packet comparison](COUNTED_COMPARE.md). Any proper prefix may stop forever. Require a deterministic machine with a known initial state, one transition per label and a visible state output. It must report waiting on every proper prefix and latch one of two distinct terminal outputs at M. Behavior on invalid streams is unconstrained.

The minimum number of states, including the two answers, is

    2 + Σ from m=0 to M−1 of min(m+1,K,M−m+2)
      = 2 + MK − K(K−1)/2 − (K−2)(K−3)/2.

| Word length | Labels M | K | States | Bits, rounded up |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 2 | 5 | 3 |
| 2 | 6 | 4 | 19 | 5 |
| 3 | 34 | 8 | 231 | 8 |
| 4 | 190 | 16 | 2,831 | 12 |
| 12 | 310,970,270 | 4,096 | 1,273,717,460,991 | 41 |

## Upper bound

After m arrivals with a copies of A, keep m and the least nonnegative residue r of T−a modulo K. If r exceeds M−m, no future suffix can meet the residue target. Collapse all such states into one waiting state at that depth. Thereafter remember only the progress until the last label. At M report equal precisely for residue zero. The residue condition is exact by |d|<K.

There are at most m+1 prefix counts, at most K residue classes, and at most M−m+1 still possible residues plus one collapsed state. This supplies the upper bound. The verifier explores all reachable count prefixes through T=24 for every allowed K.

## Why states cannot be shared

A prefix of length m≤M is legal exactly when each count is at most T+K−1. For each m<M select one prefix for each A count in the following inclusive intervals. The B count is m minus the A count.

* For m≤M−K+1 start at max(0,m−T) and end at the smaller of m and the start plus K−1. Every selected prefix can still reach (T,T).
* In the remaining steps use [m−T−1,T]. The extra left endpoint has B count T+1. It can only finish unequal.

Each layer has exactly the claimed number of waiting states. In each coordinate the minimum across the selected prefixes never decreases with m and the spread at each m is at most K−1. Thus for an earlier and a later selected prefix the earlier counts can exceed the later ones by at most K−1 in each coordinate.

For two prefixes in the same layer, finish one that can still reach (T,T) by exactly its missing labels. The other reaches a valid unequal total. This distinguishes them. For different layers finish the later prefix at equality if possible. The earlier one remains a legal prefix by the spread bound and must still wait. If the later prefix has T+1 copies of B, finish it with only A labels. At most K−2 are needed. All earlier selected A counts are at most T and B counts at most T+1, so the earlier prefix is again valid and still waiting.

No two selected histories can share a state. The terminal outputs also need two distinct states. The independent calculation checks 473,291 pairs of waiting histories through T=13. The argument works even for machines remembering the whole order of the prefix.

If an external mechanism supplies m, the same-layer bound still forces K distinct working states at m=T. A K-state residue counter suffices when a separate final signal triggers the decision. That last comparison excludes storage of the externally supplied clock and the latched answer.
