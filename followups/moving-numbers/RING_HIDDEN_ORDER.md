# Can motion certify that regrouping works?

Experimental · [Persistent headings](RING_HEADINGS.md) · [Verifier](ring_hidden_order.py) · [Control](ring_hidden_order_check.py)

**Even watching every particle move and change type cannot settle this if contact order stays hidden.** Consider a packet product that pools all outputs from ordered cross-pairs. Reading I,A as 1 and B,C as 2 makes the reading of a product equal the product of the readings. Does a motion experiment certify that (xy)z = x(yz) before taking that reading?

## Eight ways to write the rules

Start with identity I, AA = I, AB = C, BA = B, AC = B, CA = C. A heavy pair produces I + A and the heavy opposite the left input. Independently exchange the entries for AB and BA, AC and CA, BC and CB. Three bits record the exchanges, in that order. All eight tables give the same arithmetic reading. They exhaust the ways to assign these two possible entries to each unordered pair. The other cells agree with their reversals.

| Exchanges | Mixing on both sides | Failed basis triples out of 64 |
| --- | --- | ---: |
| 000, 111 | yes | 0 |
| 001, 110 | yes | 12 |
| 010, 011, 100, 101 | no | 18 |

Mixing means that fixing either input still allows every output type somewhere as the partner varies. Bilinearity extends the basis check to all packets. For 001, **(AB)B = I + A + C** while **A(BB) = I + A + B**. Both weigh 4.

## Why these differences disappear

Suppose every contact independently picks either order with equal probability. The same unordered inputs give the same distribution of output packets. The set of possible heading donors depends only on the inputs and the selected output. Couple the output by reversing the hidden coin whenever the cell was exchanged. Then use the same donor, fresh headings, hops, waiting times and future random choices. All particle histories outside the order coins agree path by path. This also covers repeated preparations and stopping rules based on those histories.

Associativity distinguishes the two intact tables from the other six if required in advance. The observation alone cannot establish that assumption. The eight tables count labelled choices within this comparison, without a claim that these are all laws consistent with terminal weights.
