# Prepare the packet without decoding its letters

Experimental · [Capacity](ORDER_CAPACITY.md) · [Native counts](LENGTH_OVERLAP.md) · [Verifier](prepare_length.py) · [Control](relabel_control.py)

**The sender can prepare the entire set of 480 messages using only the word length and a fixed number of label changes.** It needs to know when its input is complete. The receiver does not know the length, and needs to distinguish the species.

| Word length | Change applied by sender | Final A count |
| ---: | --- | ---: |
| 5 | Change 183 B to A | 448–479 |
| 6 | Change 1,256 A to B | 384–447 |
| 7 | Change 9,689 A to B | 256–383 |
| 8 | Change 59,880 A to B | 0–255 |

## One rule per length

For length n, the original A count is lₙ+z, where lₙ is its least possible value and z the stored word index. The target A count is sₙ+z, where sₙ counts all permitted words longer than n. Convert exactly |sₙ−lₙ| particles in the indicated direction. Every permitted packet has enough particles of the needed species, since every target is between zero and T. No step needs z. With fixed individual relabelings, this many changes are also necessary for this specific translation.

The receiver counts I,A,B,C. It can use the A interval to nominate a length, then require the full totals for that length. For example a count of 257 alone is not an acknowledgment. Check the combined A and B total as well as I and C. On acceptance, reverse the translation for that length. Each relabeling preserves all three arithmetic readings because A and B have the same weights. It changes the extra order coordinate.

## Faults with two different outcomes

Deleting any nonempty subset cannot turn a complete packet into another accepted one. An independently enumerated comparison of all pairs confirms the [incomparability proof](ORDER_CAPACITY.md). The receiver will keep waiting on permanent loss. It cannot tell how long the missing particles will take.

A single B relabeled A at the receiver gives another accepted message in **476 of the 480 cases**. Only the top of each A interval has no higher neighbor at the same length. Merely checking the arithmetic values does not address substitutions.

The relabeling is an added operation. It may need sorting, counters, a supply of conversion events and a channel for resetting the device. A prearranged length range also supplies information. The [next control](PRODUCT_CONFLICT.md) asks why the original packet program cannot do the entire job by itself.
