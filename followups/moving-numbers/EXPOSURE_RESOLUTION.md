# The cost of replacing a trajectory by one average

Experimental · [One random exposure](ONE_EXPOSURE.md) · [Smaller comparison task](FINITELY_TIMED.md) · [Verifier](exposure_resolution.py) · [Control](affinity_bounds.py)

**At the best tested clock for separating all means through weight ten, even an observer keeping every sampled weight needs at least 260,591,920 independent preparations to distinguish one difficult pair at 1% error per side.** The exact average distinguishes them. A practical instrument would have a much harder job.

This is a mathematical bound for one observation protocol, without any physical trials. All rates use the unit light clock, λ=2, μ=1. Each specimen receives a fresh B+C and is weighed **once** at an independent exponential time with rate q. Discard the time itself. Give the estimator the reaction rates, the alternatives and the rule. No changes of preparation or intermediate measurements are allowed.

## Search fixed in scope

Try q in {1/4, 1/2, 1, 2, 3, 4, 5, 8, 10, 16, 32, 64}. Enumerate every packet through the stated original weight up to B/C exchange. Compute means by exact rational recursion. Choose the setting with the largest smallest gap, with the first setting breaking ties. These are choices from a grid, with no continuous optimality claim.

| Maximum weight | Best tested q without initial reading | Smallest mean gap |
| ---: | ---: | ---: |
| 4 | 3 | 0.00173574 |
| 6 | 2 | 0.00053697 |
| 8 | 2 | 0.00030851 |
| 10 | 4 | 0.00015024 |

At weight ten the closest pair for q=4 is 6A+2B and I+5A+2B before adding the balanced stock. Each becomes a packet with H=4 and z=4. This is precisely the [fourth-order cancellation](MEAN_WEIGHT.md) family. Giving the observer the exact initial weight cannot separate these two inputs. Optimizing the minimum gap only among equal starting weights selects q=1 on this grid and still leaves this pair as the closest one.

## A necessary number of trials

Let p and r be the two **full distributions** on observed integer weights for that pair. Compute the affinity A=Σᵢ√(pᵢrᵢ) by rounding every square root down to 16 decimal places for a conservative lower bound. For n independent observations the affinity is Aⁿ by multiplication.

Two error rates at most 0.01 require total variation distance at least 0.98, by considering the event of deciding the first case. Write each difference of probabilities as a difference of squares of their square roots. Cauchy–Schwarz gives total variation at most √(1−A²ⁿ), itself at most √(2n(1−A)). Hence

    n ≥ 0.98² / [2(1−A)].

At q=4 this gives the headline lower bound. At q=1 it gives 233,107,747. Across all twelve settings **on that same pair**, the weakest lower bound is 207,461,710, at q=2. These are necessary counts, not suggested simulation budgets. The audit checks both moments of the computed laws and compares the sorted-gap search with 23,653 direct pair comparisons per setting at three rates.

## A sufficient bound for a specific estimator

For the entire weight-ten catalogue at q=4 the stopped values lie between 2 and 14. With minimum mean gap g, choosing the nearest mean can fail only if the empirical mean misses the true mean by at least g/2. The [two-sided Hoeffding bound](https://nowak.ece.wisc.edu/ece901_concentration.pdf#page=4) gives a sufficient sample count of ceil(2×12²×5.3/g²), since 5.3 exceeds log(200). That conservative count is 67,622,198,045. The wide gap between the necessary and sufficient counts remains open.

The [261 paired trials](FINITELY_TIMED.md) compare two pure heavy singletons under a different promise and use event order. They never gave a sample budget for general reconstruction. The natural next test is to change the preparation for this difficult pair and measure its effect on statistical separation at fixed material cost.
