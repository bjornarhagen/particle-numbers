# A complete answer or a delayed continuation?

Experimental · [Completion condition](COMPLETION_ORDER.md) · [Six-weight table](WEIGHT_COST.md) · [Verifier](length_overlap.py) · [Control](prefix_chains.py)

**If we know the length of a word, the original packet certifies completion by counting. If the length is unknown, the ordinary value, the two signed values and even the full packet can all be misleading.** The problem concerns particles that have arrived so far.

Use counts (i,a,b,c) for I,A,B,C. Let T=a+b. When the [six-weight writer](WEIGHT_COST.md) appends either A or B the totals change by

    (i,T,c) → (3T, i+3T+5c, T+4c).

At length one start with (0,1,0). Thus the totals are independent of the letters and nondecreasing. Indeed T at least triples, so the next i is at least the current i. At length n write z for the integer encoded by the alternating signs. The [word proof](WHOLE_WORD.md) gives

    a = (T−2ⁿ+1)/2 + z,       b = T−a,       0 ≤ z < 2ⁿ.

| Length | I | A+B | C | Range of A |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 1 | 0 | 0–1 |
| 2 | 3 | 3 | 1 | 0–3 |
| 3 | 9 | 17 | 7 | 5–12 |
| 4 | 51 | 95 | 45 | 40–55 |

Within one row the packets are incomparable. The combined count T alone certifies receipt of the A and B portion, provided no particle can be duplicated or supplied by another batch. To certify receipt of the entire packet, wait for i+T+c arrivals. Neither test certifies that the labels were correct.

At length two all four packets fit inside every three-letter packet. The same holds from every length n≥2 to n+1. For n≥3, T≥2ⁿ⁺¹ by the recurrence and T at least triples, so the next minimum A exceeds the current maximum A. The same applies to B. The first transition already contains six comparable pairs out of eight, including A inside AA. In particular, the packets of A, AA, AAA and so on form a nested chain.

For a concrete ambiguity, send the packet for AA, which is (3,2,1,1). Or deliver that same set of particles first from AAA and delay the rest. Every scalar and every species count agrees up to that point. Testing the readings more precisely cannot reveal the difference. The [next experiment](ORDER_CAPACITY.md) asks what would happen if only the hidden split could be changed.
