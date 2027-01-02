# Two multiplication tables, two different limits on observation

Experimental obstruction · [Ordered transfer](SIX_RECEIVER.md) · [First table](ONE_VIEW.md) · [Verifier](unordered_six.py) · [Control](six_cycles.py)

**The six-weight table cannot guarantee full recovery by any finite number of fixed unordered chambers under arbitrary weakly fair scheduling. Here weak fairness means that every continuously enabled contact type eventually runs.** This applies even when all three numerical readings and every contact time are reported. It concerns deterministic guarantees, not performance averaged over random schedules.

Choose two packets (4,5,4,4) and (4,4,5,4). They agree in all three readings since the readings see A+B. Any fixed preparations by pooling and ordinary products preserve this agreement. In each chamber the known readings therefore give the same I count, C count and A+B total on both runs.

If the preparation is independent of the input, use identical runs. Otherwise expand it as a sum of products. A surviving product containing the input has at least two of every species. Indeed multiplying a vector with all counts at least two by any basis particle on either side preserves that property, as checked in the control. Further sums cannot undo it.

## Construct matching histories

Allow any fixed subset of the ten unordered pairs in each chamber, with both orientations possible. Repeat the following schedule independently.

1. For each selected pair without I, use both orientations successively, or just one event for an identical pair.
2. Visit every selected identity contact in both available orders, executing each if possible.

The first part never reduces any of the A,B,C counts across a whole pair of orientations. For example AB followed by BA has net change (+1,+1,+2) in those coordinates. Starting with at least two of each ensures every such block is legal. Identity contacts remove only I, whose availability agrees across runs. Any continuously available contact type is serviced repeatedly. With only identity contacts both histories end together.

The schedules add the very same count changes to both packets at every step. This preserves numerical agreement forever. Coupling the times of corresponding events defeats any observer required to be correct for every fair schedule. No matter how many copies it sees, it cannot distinguish these two inputs. The audit checks all basis products and net changes directly. The verifier exercises all 1,024 selections.

The first table always spends a decreasing quantity on each contact. The second can keep producing the stock for the next contact. The success of the [ordered transfer](SIX_RECEIVER.md) depends on breaking that feedback.
