# Can several particles carry the same reference?

Experimental · [Single reference](SINGLE_OBSERVER.md) · [Joint arithmetic](RELATIVE_ARITHMETIC.md) · [Verifier](parallel_reference.py) · [Control](mobile_race.py)

**A shared comparison can spread without any named B or C stock if each heavy particle has an individually addressed twin.** This is an alternative to a single moving reference. It demands more spatial information.

Prepare X and XA per packet with corresponding slots kept together. The heavy species in XA are unchanged. Use the single selector I to move a heavy twin from XA into service. Its unknown initial type defines sign zero. An active reference carries a phase bit by location, saying whether its current type is opposite to that first one.

1. Any active P may meet any unprocessed original heavy Y in the order PY. Store A in Y's slot with vote equal to current phase XOR disagreement. Send I to the collector. The opposite of P becomes active with reversed phase.
2. When that slot still has its twin, the stored A may activate it by left multiplication. The result is the opposite of the twin, so initialize its phase to one minus the recorded vote. Keep its original vote address even if its phase changes later.

Induction on contacts shows that each vote identifies agreement with the original reference. Each vote is stored as either one A or one activated heavy in its addressed bin. Read the former by ordinary weight and the latter by half its weight, excluding the initial selector's mobile reference. The selected slot has no twin left to activate and keeps its A. The vote total cannot change on activation. For the light counts read leftover A in each original X and XA light output separately, isolating dormant heavy slots. The unit collector can thus finish even when optional activations remain. If no heavy exists no selection is required.

The price is individual correspondence between the two inputs and tracking packet, vote and phase addresses. For H>0 heavy particles the work is one selection, H votes and at most H−1 activations. With original B,B,C and first slot selected, interchange the last two twins. The second B can vote zero and activate an incorrect reference which then records the C as zero too. The flag still fires. Exact enumeration checks 88,020 reachable states through five heavy particles. The damaged example has 14 states with incorrect complete votes.

## Conditional scaling test

After selection suppose each active reference encounters each unprocessed heavy at rate 1/H and local activations have unit rate. Assume instantaneous mixing and address updates. A single mobile reference would need H J_H mean time for H votes, where J_H is the harmonic sum.

Let a be the number active and b the number awaiting activation. Until at least half the H−1 ordinary slots other than the selected one have voted, the rate of progress by an ordinary vote or activation is at least a/2+b, hence at least (2a+b)/4. Each increases 2a+b by one. This quantity starts at two and reaches at most 2H. Summing reciprocal rates for this phase costs at most 4J_H since the value before a step is at most H when fewer than half the ordinary slots have voted. The selected slot's own vote does not change a or b. Allow another J_H time in expectation to finish activations already waiting, then at most 2J_H to complete outstanding votes with at least H/2 active references. This gives an upper bound of 7J_H. Each remaining payload has rate at most one, giving a lower bound J_H by comparison with H independent unit-rate waits.

At H=64 exact state recursion gives a mean of 12.23 instead of 303.61 for the serial comparison. This excludes preparation, selection, final collection and transport. It assumes both rapid mixing and local access to a stored twin. It demonstrates a time versus address tradeoff under those assumptions only.
