# Even an observer who sees the turns needs many launches

Experimental bound · [Delayed distinction](RING_LATE_MOMENTS.md) · [Affinity calculation](RING_AFFINITY.md) · [Verifier](ring_direction_word.py) · [Control](ring_direction_word_check.py)

Suppose we use the minimum possible number of particles per launch in the delayed family. Give the observer **all** the weight timings and allow a new preparation and placement after each trial. Even with perfect clocks, many independent launches can be necessary.

| r | Names | Particles per launch | Necessary launch cap |
| ---: | ---: | ---: | ---: |
| 2 | 7 | 4 | 2,757 |
| 3 | 8 | 5 | 1,756,062 |
| 4 | 9 | 6 | 980,664,353 |
| 5 | 10 | 7 | 1,462,534,002,929 |

These are lower bounds for a fixed maximum number of launches with each error at most 1%. A stopping rule can be padded to its cap. The result concerns the two specified tables, with common rates and the original heading rule. **Larger packets, direct label measurements and changes to the collision rule fall outside this bound.**

## Give away more information

Let k = r−1. In r+2 particles a difference can only propagate if the first merger is YY and the next k mergers before the last each combine its surviving X with a single a. Any other merger spends one of the k available steps without accumulating the necessary power of v. This is the vanishing-moment argument in the linked construction. In particular the last direction is never tested.

Imagine an assistant who tells us whether X keeps (+1) or reverses (−1) its heading at each of these k contacts, even when we cannot see it. We get an entire word of signs. The starting distribution is x = v+sεh, with s = 0 for the first table, +1 for the second with equal Y labels and −1 for the second with opposite labels. Here s incorporates that label choice. A sign z updates unnormalized masses by

    x′ⱼ = vⱼ (Σᵢ xᵢ + zρ xⱼ)/2.

Indeed the new label is j with probability vⱼ. Only a match j = i permits the old heading to be retained with probability ρ. A fresh heading still agrees half the time. Sum the final masses to get the word probability.

One such word and common randomness can simulate the weight history. Generate the starting motion first. The first meeting and its Y signs, if applicable, are determined before using any word. After a Y pair the new heading is fresh. Draw the word for the chosen Y labels and use its signs only along the specified chain. Clocks and motions between contacts are independent of the hidden label given the headings. If the chain breaks, ignore unused signs. Conditional on a prefix, a unit can preserve the signed difference but cannot raise its degree, and any nonunit other than a kills it on meeting X. A disjoint merger also consumes a step. The remaining degree is too small even after all later contacts, so the conditional future weight law is then common and can be simulated using the first rule. A later Y pair has insufficient time to matter too. This argument concerns the observed law, without simulating unobserved label differences. Smaller launches carry no information.

## How much can the word tell us?

For ρ = 1 the probability shift of each word is

    s ε (−1)ᵏ k! (∏ zᵢ) / (2S)ᵏ.

This follows by applying the update to the initial signed difference. Until the final step each intermediate difference has sum zero. Reducing retention just flips the reported signs independently with probability (1−ρ)/2, which cannot help.

For two word distributions P,Q put A = Σ√(PᵢQᵢ). Reporting a function or noisy version can only increase this affinity by Cauchy–Schwarz. Take the smaller affinity across the two Y choices. Conditional on any transcript the next observation has at least that affinity. Summing over common prefixes shows that B adaptive trials have affinity at least Aᴮ. Two decision errors at most 1% require affinity at most √0.0396. The verifier rounds each square root down and uses the linked conservative log bound.

The growth continues beyond the table. Each word has probability at least ((1−2/(r+1))/2)ᵏ under either rule by the update. Using half the sum of squared differences of square roots gives

    1−A ≤ ε²(k!)² / (8 S^(2k) (1−2/(r+1))ᵏ).

Since k! ≤ kᵏ and S = r(r+1)/2, the right side eventually shrinks faster than any fixed exponential in r. The inequality Aᴮ ≥ 1−B(1−A) then forces faster than exponential growth in the required cap **at the minimum launch size for this family**. This is a statistical limit on the chosen observation.
