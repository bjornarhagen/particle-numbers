# Where a contact rule first enters the final weight

Experimental · [Three-particle calculation](RING_MEMORY.md) · [Verifier](ring_merger_tree.py) · [Control](ring_merger_tree_check.py)

Now the input labels are **known** and the two-light reaction rule is unknown. Every reaction makes one light. Can weight alone teach us the rule?

Write f, g, q for the chances of A from II, AA and a mixed pair. A matching input donates its persistent heading with probability p, selecting fairly if both match. Otherwise the product draws a new fair heading. All choices use independent randomness. Hop rate α and reaction rate κ are common and positive. Start m ≥ 2 lights at independent uniform sites of an n ≥ 3 ring with independent fair headings.

Let P(t) be the probability of one particle left and P₀ its counterpart with p = 0. The latter needs no knowledge of f, g or q. The derivatives at zero of P−P₀ vanish through order m+1. The first possible contrast is

    T(word) = n^(m−1) × (P−P₀)⁽ᵐ⁺²⁾(0) / (α² κᵐ).

**T can be computed without a ring.** This is an identity for derivatives, with no claim that high derivatives are cheap to measure.

## Count the extra operations

In a power of the backward generator use a positive event for a jump or a merger and a negative diagonal for the corresponding rate. A reaction diagonal tests co-location but leaves both particles in place. A hop diagonal has no position test.

Ending with one particle requires exactly m−1 positive mergers. Their constraints form a tree on the initial particles. Conditional on the merger sequence, labels, heading choices and hops, each join aligns two independent origins, costing 1/n for any offsets. Without an additional contact constraint there is no dependence on heading memory. With at most one actual hop a fair heading cannot reveal its source. So the first relevant term needs **two actual hops and one negative contact diagonal**. This accounts for all m+2 factors. These are derivatives, with no factorial divisor.

## Count the placements of those operations

A stage is the set of live clusters after a given number of positive mergers. Mark clusters by the original particles they contain. For each ranked sequence of pair choices, assign the output labels with their stated probabilities. The last output does not matter.

1. Put the two hops at stages a < b on clusters X and Z with X strictly inside Z. Multiply the chance of transmitting X's heading along every edge on that path. Each edge contributes p divided by the number of matching inputs if this input matches, zero otherwise.
2. For every stage j ≤ a count its clusters inside X and its clusters disjoint from Z. Multiply the two counts. This places the two ends of the extra diagonal.
3. Multiply by the transmission probability and by 1/2. Sum over placements, output labels and ranked pair choices. Each eligible pair contributes its rate, so the pair choices are summed without averaging.

To see why this exhausts the contrast, trace the extra equality from its two clusters forward until their first common descendant. Earlier displacements cancel. Only hops on those two legs affect the equality. Hops on distinct legs have independent headings since the legs are disjoint. Hops on the very same unchanged particle already share a heading under both rules. The remaining case is two hops on one leg separated by a merger. With a fresh independent heading the second hop undoes the first with probability 1/2. With a transmitted heading the two hops cannot cancel modulo n ≥ 3. The negative diagonal changes the sign to positive. The hopping leg already selects which endpoint is inside X.

The control expands the full spatial generator at rational probabilities through five particles, including unequal rates and a two-particle zero check. The history count grows quickly with m. This reduction removes the dependence of T on the ring size.
