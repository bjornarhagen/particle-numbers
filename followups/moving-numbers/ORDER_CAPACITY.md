# Can the hidden part of a packet certify its own delivery?

Experimental theorem · [Writer](LENGTH_OVERLAP.md) · [What counts as complete?](COMPLETION_ORDER.md) · [Verifier](order_capacity.py) · [Control](capacity_brute.py)

**Yes, over a bounded range. One can send every binary word of lengths five through eight without a length field, an ordered last particle or an extra species.** For this example all three arithmetic readings, the total population and the counts of I and C remain exactly as before. The A and B labels have to be prepared differently.

## Exact criterion

Allow a known range of lengths m through L with 1≤m≤L. The individual length is unknown. Preserve w,u,v of the [six-weight writer](WEIGHT_COST.md) on every word. The [invertible coordinates](THREE_READINGS.md) then fix I,C and the combined count T of A and B. Only how that count splits between A and B can change. Require distinct packets for all words and immediate detection of completion in the [unordered arrival model](COMPLETION_ORDER.md).

This is possible exactly when

    number of words = 2^(L+1) − 2^m  ≤  T at length m + 1.

For necessity, project the packets to points (a,b) counting A and B. They must be incomparable even on this plane. If one point were smaller in both counts, allowing equality in either, its smaller total would put it at an earlier length. The I and C counts are nondecreasing, making the full packets comparable too. At equal length the same point would mean a duplicate packet.

Take any point of the shortest length, say (a₀,b₀). When the incomparable points are sorted by increasing a, their b counts strictly decrease. At most a₀ points can come before the chosen point and at most b₀ after it. Including that point gives T at length m plus one.

For sufficiency give the longest words the lowest A counts. For an original index z from zero through 2ⁿ−1 set

    a = (number of permitted words longer than n) + z
    b = T at n − a.

The bound ensures nonnegative counts for every length. Longer words have strictly smaller A and strictly larger B counts. At each length distinct indices are also incomparable. This proves both detection and recoverability. Once the A,B subpacket matches a permitted pair, its interval identifies n and z. To acknowledge the full packet, wait for its I and C counts too.

## How much fits?

| Shortest length | Largest possible length | Words | Capacity at shortest length |
| ---: | ---: | ---: | ---: |
| 3 | 3 | 8 | 18 |
| 4 | 5 | 48 | 96 |
| 5 | 8 | 480 | 562 |
| 6 | 10 | 1,984 | 3,344 |
| 8 | 15 | 65,280 | 120,016 |
| 12 | 26 | 134,213,632 | 155,485,136 |

The program verifies endpoints and the next rejected length. An independent check exhausts small two-level allocations and tests all 480 packets in the five-to-eight example against one another and all three scalar readings. These results assume reliable labels, no extra particles and a known start. We have supplied a code. The [next test](PREPARE_LENGTH.md) prices implementing it without decoding the word.
