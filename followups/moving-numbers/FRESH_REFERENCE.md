# How expensive is the native signal compared with a fresh one?

Experimental comparison · [Two-port receiver](COUNTED_COMPARE.md) · [Memory proof](COMPARE_MEMORY.md) · [Verifier](fresh_reference.py) · [Control](fresh_chains.py)

**A fresh two-label sender needs 4,095 arrivals per twelve-letter word. The native A/B portion needs 155,485,135.** Both comparisons allow arbitrary order, a missing particle and no end signal. The price buys something specific in the native case. The signal already exists as a by-product of a multiplication that preserves three arithmetic readings. The fresh sender needs the word index, and has no such multiplication requirement.

## A bound that even variable sizes must obey

Suppose one source can send at most T particles in d distinguishable species. All its messages must be incomparable under componentwise order. Otherwise hold the other source fixed and deliver just the smaller message from the larger one. One run is complete and the other must still wait. This is the [same completion obstruction](COMPLETION_ORDER.md) even if the receiver is only asked for equality.

Project away the last coordinate. No two messages can have the same projection because they would then be comparable. Each projection extends uniquely to a vector of total T by filling the last count. Conversely that entire layer is incomparable. Counting placements of d−1 dividers among T identical particles gives the exact maximum

    choose(T+d−1,d−1).

This is a single-source capacity. Separate ports suffice to attain it for comparison. The statement alone makes no guarantee for a merged stream. With two labels the maximum is T+1, and we can attain it even after merging. Send (z,T−z) from the first writer and (T−z,z) from the second, with T=K−1 for K messages. Use exactly the earlier comparison and the same minimum-state formula.

## A cost control

| Twelve letters per input | Arrivals per source | Comparator states | Bits | Chance of both arriving intact |
| --- | ---: | ---: | ---: | ---: |
| Fresh two-label split | 4,095 | 16,781,311 | 25 | 99.1843% |
| Native A/B portion | 155,485,135 | 1,273,717,460,991 | 41 | 8.86 × 10⁻¹³⁶ |

Here each particle independently disappears with probability one in a million. We require all arrivals, giving (1−10⁻⁶)^(2T). The probability is for getting a decision. Loss alone cannot produce a wrong answer. A common loss of an entire batch, a replacement or retransmission would require a different calculation. The rate is illustrative.

With separate ports, three fresh labels reduce the minimum budget to 90 and four to 28. A conventional ordered twelve-bit string uses yet another interface. These comparisons give no evidence of a communication advantage. They also leave open a different question. If the particles are already present, what can a local observer learn without first translating them?
