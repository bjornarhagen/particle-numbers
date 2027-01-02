# Can a weight reveal agreement without reading a product name?

Experimental · [Known reference](RING_NAMED_PROBE.md) · [Direct comparisons](RING_EQUALITY.md) · [Verifier](ring_anonymous_probe.py) · [Control](ring_anonymous_probe_check.py)

An ordinary weight path gives no information about the choice between the two [five-type tables](RING_HIDDEN_FAMILY.md). We can change what a merger does without ever naming its output. **Copy one parent's name by its assigned role.** Matching then creates a measurable response to whether the parents happened to agree.

## How to do it

Prepare three independent hidden products U,V,W. Each consumes two named nonunit particles from the same unknown rule. Use Y₊Y₋ for U and the same specified recipe for both V and W. Reset headings independently of the products. Use the [known-reference placement, rates and deadline](RING_NAMED_PROBE.md) with V,W as the references.

At an encounter with U, copy the reference's label before matching. If the reference labels meet first, copy either reference. Use full retention and a fair tie between matches. There is no output-name readout. A controlled distinction between preparation roles and the label-matching operation are both required.

U can donate only when it matches its partner and wins the tie. The choice of first partner is independent of the hidden names. If r and v are the distributions of U and a reference, the probability of this ideal bit is

    q = (Σᵢ rᵢ vᵢ)/2.

As in the known-reference protocol, the weight-one indicator differs in probability from q by less than 10⁻⁸. If the references meet first it counts toward the same small motion error. If we had copied a uniformly chosen parent, U would donate with probability 1/2 whether or not the names agree. The control checks both rules directly.

## What a different preparation buys

| Reference recipe | q at s = 0 | q at s = 1 | Decide s = 1 at or above | Sufficient launches |
|---|---:|---:|---:|---:|
| Y₊Y₋ | 2021/19200 | 2069/19200 | 409/3840 | 566,868 |
| X₊Y₊ | 197/1920 | 1033/9600 | 1009/9600 | 141,536 |

The second recipe doubles the probability gap. It attains the largest gap, 1/200, over all 100 ordered choices of two unordered nonunit recipes including repeats. It gives an asymmetric reference distribution even though the reference outcome is unobserved. These are sufficient launch counts with six prepared inputs per launch. No optimality is claimed for the counts.

Use the midpoint of the two ideal probabilities x < y. The nearest adverse endpoint is at distance d = (y−x)/2−10⁻⁸. For either binomial tail the Chernoff exponent per launch is at least d²/(2y(1−y)). Indeed use the worst success probabilities x+10⁻⁸ and y−10⁻⁸. The second derivative of binary relative entropy in its first argument is 1/(t(1−t)) on the interval up to y < 1/2. Integrating twice gives the bound. The verifier uses 4.606 > log 100 for each error below 1%.
