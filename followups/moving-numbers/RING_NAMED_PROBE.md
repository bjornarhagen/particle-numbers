# A known reference turns a hidden match into one weight reading

Experimental · [Five names](RING_HIDDEN_FAMILY.md) · [Other measurements](RING_EQUALITY.md) · [Uniform replacement](RING_ALL_PREPARATIONS.md) · [Verifier](ring_named_probe.py) · [Control](ring_named_probe_check.py)

**Exactly 2,386 independent launches suffice and are necessary** to make each error smaller than 1% in the following fixed protocol, allowing a randomized decision. The number refers to a *model calculation*. We did not run a physical experiment. This uses more control than uniform replacement.

1. Prepare one ordinary product U of Y₊ and Y₋ under the unknown s = 1 or 0. Do not read its label. Reset its direction independently of its value.
2. Relaunch U with two known X₊ particles. Use opposite headings for U and the two references, with an optional common fair reversal. Each stop, placement and motion decision must be independent of the hidden name except through the permitted weight history.
3. At every probe reaction **force the output to X₊** before matching. Use full retention and a fair tie between matching parents. Only weight is observed.

This costs four prepared inputs per independent launch, or **9,544 inputs** for the stated test, with no reuse across launches. Time, sites, compulsory output control and preparation are separate resources.

## Why fewer launches cannot suffice

The hidden name matters only if U reacts with a reference while another remains. U then donates its heading precisely if its name is X₊ and it wins the tie. The chances are a = 5/80 at s = 1 and b = 7/80 at s = 0. If the references react first, the final donation is irrelevant. Thus **one independent Bernoulli draw per launch** is sufficient to simulate every weight path in this protocol with extra hypothesis-independent randomness. This remains true for adaptive placements within a fixed launch budget.

For n ideal draws the likelihood ratio increases with the success count. At n = 2,385 the least possible maximum of the two errors is about 0.01001765. The count rule chooses the higher probability above 177 and randomizes at 177 to equalize errors. To see optimality, weight the two hypotheses so the likelihoods tie at 177. The rule minimizes that weighted average by choosing the larger weighted likelihood at every other count. Equal conditional errors make this a lower bound for every rule's maximum error. The control checks the weighted bound directly. Smaller budgets can be padded to 2,385.

## How a weight can recover that bit

Use a ring of n = 24,000 sites with independent rate-one hops and rate-one reaction per co-located pair. Put the references at 0 and n/2 moving left. Start U at n/4 moving right. Set h = 30n. Read whether only one particle remains at time 2h.

If U wins the first donation the remaining pair moves towards repeated encounters. Otherwise the two survivors travel in parallel. Couple each reference to an independent rate-one path, continuing along its path when it wins. The observed bit agrees with the ideal one except on the following events.

* Two parallel reference paths meet by 2h. Their relative displacement is the difference of two independent Poisson counts. The exponential maximal inequality in both directions bounds this probability by g = 2 exp(2h r²/(1−r²/12) − rn/2) with r = 1/240. Indeed the exponential of r times displacement minus elapsed time times 2(cosh r−1) is a mean-one martingale, and the power series gives 2(cosh r−1) ≤ r²/(1−r²/12).
* No first reaction by h, or no second by 2h after a first win by h. For either stage an opposing pair makes Poisson(2h) relative hops in h if continued without reaction. With 50n hops it completes at least 50 visits. At each visit reaction beats the two hops with probability 1/3. A Poisson lower-tail bound and a union bound give ε ≤ exp(−60n/72)+(2/3)⁵⁰ for one stage. Equivalently, couple potential visits to uninterrupted paths and independent reaction clocks. For the first stage it is enough to follow U and one fixed reference up to any intervening reaction. For the second use memorylessness.

Thus the disagreement probability is at most g+2ε < 10⁻⁸. The verifier uses rational exponential bounds. It then tests the least favorable binomial probabilities a+10⁻⁸ and b−10⁻⁸ using integer counts.

At **2,386** launches decide s = 0 above 177 successes and choose it with probability 226/1000 at exactly 177. The two error bounds are 0.00999774 and 0.00999836 rounded to eight decimals. A deterministic threshold of at least 178 works at 2,389 launches. These are deliberately generous motion resources to make the count bound attainable. With zero retention, both laws agree again because the forced heading no longer carries any match information.
