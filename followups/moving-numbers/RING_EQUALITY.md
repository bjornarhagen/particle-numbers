# A different question breaks the tie

Experimental · [Identical weight histories](RING_HIDDEN_FAMILY.md) · [Scalar readings](RING_SCALAR_VIEWS.md) · [Verifier](ring_equality.py) · [Control](ring_equality_check.py)

Suppose the hidden parameter s is either 0 or 1 in the five-type family. No number of ordinary weight observations separates them. **What if we can ask whether two finished products are the same type, without reading either name?**

Prepare fresh Y₊ and Y₋ for each product and sample the output independently. Supply an equality comparison as an extra operation. None of the earlier weight experiments provides that operation. Here are the output masses out of 240.

| s | E | X₊ | X₋ | Y₊ | Y₋ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 34 | 42 | 42 | 61 | 61 |
| 1 | 34 | 30 | 54 | 61 | 61 |

Every output still weighs one. The **third smallest frequency** changes from 42/240 to 54/240. This survives any renaming.

## Three experiments with the same 1% error target

| Extra operation | Decision for s = 1 | Sufficient independent products |
| --- | --- | ---: |
| Compare disjoint pairs once | Equal fraction ≥ 2045/9600 | 760,000 |
| Keep unnamed representatives for repeated comparisons | Median fraction ≥ 1/5 | 5,600 |
| Compare with a known X₊ standard | X₊ fraction ≤ 3/20 | 3,800 |

Each product consumes two prepared inputs. These are sufficient counts from concentration bounds. They do not establish optimal costs.

**One comparison per pair.** For probabilities rᵢ the equality chance is Σ rᵢ². The opposing shifts in the two X masses cancel at first order, leaving an increase s²/200 over the baseline 2021/9600. At s = 1 this gives 2069/9600. Use 380,000 independent pairs at a margin 1/400.

**Reuse representatives.** Keep one output from each new class and compare later outputs to those retained representatives. Count matches, include each first example in its count and pad unobserved classes with zeroes. Sort the five counts and take the middle one. This needs at most five stored examples and five equality checks per new output. The comparisons must leave the representatives reusable. If every empirical fraction is within 1/40 of its true probability, so is every sorted fraction. A union bound over five types and both tails gives error at most 10 exp(−2 × 5600/40²) < 0.01. The grouped counts need no names or assumed identities of the hidden samples.

**Known standard.** The X₊ chance moves from 7/40 to 5/40. The same margin now needs only one tail. Both one-tail designs have error at most exp(−4.75) < 0.009.

Changing s to −s exchanges the two X probabilities in this preparation. Equality alone cannot orient that swap. And an arbitrary equality comparator is a real cost. In the original motion model, two particles meeting does not automatically provide such a test. This is a controlled example of what a new observation can add.
