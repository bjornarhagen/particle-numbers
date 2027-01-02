# Forgetting a launch coin can still help

Experimental · [Fixed placements](RING_GRID.md) · [Recorded assignment](RING_SWAP.md) · [Verifier](ring_blend.py) · [Control](ring_blend_controls.py)

Keep the five-site ring, a directed heavy at zero, the unknown light and one supplied I. Place both lights two steps away. Put them on the **same side with probability 11/32**, on opposite sides otherwise. Reflect the whole pattern fairly and forget both choices. Use the independent one-step placement error model, with an unknown common e between zero and 1/2 chosen independently of the current launch coins. The rate can change from trial to trial. Stop once at an independent exponential clock and record only the weight.

Score weights 4,3,2 by c,0,1. Report I if the average exceeds t. The table gives exact trial guarantees for errors at most 1% under either label. Thresholds shown are rounded. Use the exact midpoint from the program.

| Stop rate | c | t | Sufficient | Uniform necessary |
| ---: | ---: | ---: | ---: | ---: |
| 1/2 | 0.270 | 0.247235982126 | 6,551,296 | 20,509,134 |
| 1 | 0.177 | 0.159054882857 | 10,323,267 | 58,325,807 |

The two launch laws are averaged before the [score check](RING_SCORES.md). Take t halfway between the two means at e=1/2. All four restricted cubic coefficients under I are at least its endpoint mean. All four under A are at most its endpoint mean. Bound the second moments in the same basis. The proof works conditionally on past trials. This explains how changing the launch restores a test even at rate one, where the earlier [fixed pattern admits exact mimicry](RING_THRESHOLD.md).

## Is 11/32 special?

It is one design choice that works at both rates. At the upper error endpoint, the chance of zero losses is label independent. Thus the absolute difference in two-loss probabilities equals the total variation distance of the three outcomes. Among laws symmetric under simultaneous reflection and light exchange, every signed difference is a mixture of the 25 symmetrized placement differences. Their largest absolute value bounds any such mixture. Our gap reaches 99.93% or more of that upper bound at each clock. This comparison is only about raw gap at one endpoint. It does not establish minimum trial cost or a unique mixing fraction.
