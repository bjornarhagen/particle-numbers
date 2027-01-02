# What can one informative direction choice be worth?

Experimental · [Random replacement](RING_REPLACEMENT.md) · [Recovering a table](RING_UNIFORM_PROBE.md) · [Affinity bound](RING_AFFINITY.md) · [Verifier](ring_donation_cost.py) · [Control](ring_donation_cost_check.py)

In the five-type example, compare s = 0 and s = 1. Launch Y₊, Y₊, X₊, E and use replacement probability 1/2 before matching, with full retention. **At least 388,341 independent launches are needed** for both errors below 1%, even if every weight change is timed. That is at least 1,553,364 prepared inputs.

This lower bound concerns this composition and intervention. It allows any starting geometry independent of the unknown answer. It gives no matching upper count and does not cover different mixtures, feedback during reactions or extra operations such as [comparing saved products](RING_EQUALITY.md).

## An observer with extra information

Four particles give three reactions. The last reaction's output has no effect on weight. The first two donations are the only ones that could matter. Every first donation probability agrees under both tables. The only output distribution among possible first pairs that differs is the product of the two Y₊ inputs. On that branch a first donation fixes the output name. If instead the output was fresh, the difference is a shift between X₊ and X₋. That shift can affect the next donation only when the first product meets X₊, since a unit cannot distinguish the two X labels here.

Give a hypothetical observer one draw per launch from the table below. Pretend the first pair is the two Y₊ inputs and the second pair is their product with X₊. The entries are masses out of 115,200.

| Event | s = 0 | s = 1 |
| --- | ---: | ---: |
| A first parent donated | 14640 | 14640 |
| First fresh, then the product donated | 12901 | 12757 |
| First fresh, then X₊ donated | 21642 | 21498 |
| Both fresh | 66017 | 66305 |

This draw is sufficient to **simulate the actual weight path** with additional randomness independent of s. Generate the initial paths and first meeting and reaction clocks. If a different pair reacts first, ignore the draw and use its common law for the first two donations. If the Y₊ pair reacts first, use the first donation flag, breaking a tie fairly. A fresh heading is independent of the unresolved label. Generate the next encounter using these headings. Use the rest of the draw only on the informative second pair following a fresh first output. Otherwise the relevant conditional donation probabilities are common. Continue the motion to the final reaction.

The path can select the next pair based on earlier headings. The simulation conditions on the first donor and uses independent hops and fresh signs. It never conditions on a future pair when drawing the first donor. The control enumerates the joint donor probabilities for all 6 × 3 choices of the first two pairs.

## Translate the extra information into a lower bound

Let ρ be the sum of the square roots of the four pairs of corresponding probabilities multiplied together. Independent draws give affinity ρⁿ. A binary decision with both errors at most 1% requires ρ²ⁿ ≤ 0.0396 by the [affinity inequality](RING_AFFINITY.md). The verifier uses integer square-root lower bounds and the logarithm inequality from that calculation. Even the more informative draw requires the stated count. Any weight experiment simulated from it inherits that lower bound.

The probability difference in a derivative established identifiability. This calculation shows why it does not by itself establish an economical measurement.
