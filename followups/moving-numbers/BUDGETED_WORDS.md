# How many letters fit in the population?

Experimental comparison · [Single particles](EXACT_COST.md) · [Prepared letters](COMPOSITE_INPUTS.md) · [Budget calculator](budgeted_words.py) · [Contact optimizer](budget_controls.py)

**A million particles in the final packet hold eight complete binary letters in the six-weight writer and ten in the prepared writer.** A conventional register stores those prefixes in eight and ten bits respectively. The models demonstrate how a richer object can carry information that a numerical view discards. They offer no storage advantage.

| Cap on final particles | Single-particle letters | Three-particle letters |
| ---: | ---: | ---: |
| 10 | 2 | 1 |
| 1,000 | 4 | 5 |
| 1,000,000 | 8 | 10 |
| 100,000,000 | 11 | 13 |
| 1,000,000,000 | 12 | 15 |

These are guaranteed recoverable prefix lengths for the two specific writers when we stop at the cap. We discard later letters by not processing them. A controller must stop the feed. This is different from using the same packet as a rolling history of an arbitrarily long stream. The visible answer also differs between columns, 6ⁿ versus 4ⁿ. At very small budgets the prepared letter overhead can dominate.

## Final population is only one cost

Let N(k) be the common population for any k letters of a given writer. Prices come from the [two](EXACT_COST.md) [exact formulas](COMPOSITE_INPUTS.md). A left-to-right calculation uses N(1) times the sum of N(k) for k from one through n−1 pair contacts. In any tree with subtrees of lengths i and n−i the final gate costs N(i)N(n−i) contacts. Since the outputs are associative, we may minimize over the last split.

    C(1)=0
    C(n)=min over i of C(i)+C(n−i)+N(i)N(n−i),   1≤i<n.

At twelve letters the single-particle writer drops from 62,195,145 contacts to 44,718,179. The prepared writer drops from 11,184,819 to 7,462,227. Each contact can release multiple particles, so contact totals can be smaller than the final population. These are costs for trees with no subexpression sharing. They omit peak storage for simultaneous operands and outputs, transport, readout, and the cost of supplying the extra identities.

In the computer experiment, four integer counters and the fixed table simulate a packet. Their bit lengths grow only linearly in the word length. That is an efficient conventional representation of the counts. It does not make that many physical particles cheap.
