# Five known lights can identify the rule

Experimental · [First memory term](RING_MERGER_TREE.md) · [What hidden order loses](RING_HIDDEN_ORDER.md) · [Verifier](ring_five_rules.py) · [Control](ring_five_rules_check.py)

Supply two names, I and A, for lights of weight one. Drop the identity and associativity assumptions. Each ordered pair produces one of the two names deterministically. Pick the order fairly and keep it hidden. On a matching product always inherit a heading, choosing fairly between matching parents. All other products draw a fresh fair heading.

**One launch composition, IIIAA, is enough to distinguish all twelve observable rules** given its exact terminal weight law near time zero. Five is the smallest maximum packet size when the assignment of types to starting trajectories is exchangeable. This is a statement about how much the law contains. One observed launch cannot do this.

## The upper bound

Use independent uniform sites, fair persistent signs and known common rates. Encode the outputs on II, IA, AI, AA by 0 for I and 1 for A. A mixed pair cannot reveal which of IA and AI came first. Show only representatives with the middle bits sorted. The [scaled seventh derivative](RING_MERGER_TREE.md) takes twelve distinct values.

| Rule | 4T | Rule | 4T |
| --- | ---: | --- | ---: |
| 0000 | 8823 | 1000 | 4368 |
| 0001 | 9291 | 1001 | 5790 |
| 0010 | 8073 | 1010 | 4578 |
| 0011 | 9060 | 1011 | 6666 |
| 0110 | 7551 | 1110 | 4872 |
| 0111 | 9315 | 1111 | 7884 |

For example 0110 is the original light multiplication, with I an identity and AA = I. The control computes the seventh derivative directly on a three-site ring and independently enumerates the potential donors below.

## Why four cannot always work

Compare 0001 and 0111. One favors I whenever it is present, the other favors A. Their labelled outputs differ, and both always have a matching donor. Randomly assign the known multiset of labels to otherwise exchangeable initial trajectories.

* For the first pair, each parent is equally likely to be the donor under either priority.
* If the next reaction uses two untouched originals, the two donations are independent fair choices by separate swaps within the pairs.
* If the next reaction uses the first survivor and an untouched third, condition on their three original labels as a multiset. A homogeneous triple selects the survivor as donor with probability 1/2. In a mixed triple with one priority label the survivor wins with probability 2/3. With two priority labels the chance is 1/3 + (2/3)/2, again 2/3. Swapping the first pair makes its original donor fair even conditional on that second choice.

The path may select which second pair meets. Conditional on the first donor, those paths depend on the random walks and reaction clocks, so the same conditional donation laws apply whichever second pair was selected. With at most four lights, the last remaining reaction cannot affect any future weight. This couples the entire weight histories for either priority, including any independent common heading refresh. Repetition with fresh exchangeable starts cannot break this tie. Controlled assignment of labels to sites changes that resource.

These two rules are related by exchanging label names. The question fixes what I and A mean in a preparation. Even rules unrelated by renaming can tie on small packets. For instance 0000 and 0110 agree through three lights with exchangeable starts. They have the same matching behavior on identical inputs and a fair marginal donor on a mixed pair. On IIAA their T values differ by eight.
