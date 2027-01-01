# Can we count descendants with a bounded sample?

Experimental · [Population reading](MIXING_READER.md) · [Lost descendants](GROWTH_NOISE.md) · [Exact moments](capped_growth.py) · [Enumerated branches](thinning_paths.py)

**A device can keep at most ten particles between stages and still estimate a population of 87,381 without bias.** It must count every child in the retained branches before thinning and carry a scale factor. Even when two totals are estimated correctly on average, their ratio can be biased.

At each step a fixed nonempty packet produces children by an integer matrix L with entries between one and M. Count all m children of the current sample. Keep h=min(m,N) uniformly without replacement and multiply the accumulated scale by m/h. After k steps report the retained count times that scale. Suppose the initial packet fits the cap. This method can also use different matrices at successive stages under the same bounds.

## Proof with a variance bound

At stage s assign to each surviving particle the number of terminal descendants it would produce through the remaining exact stages. For the proof only, sum these future counts and multiply by the accumulated scale. Initially this is the exact target. A contact step conserves this sum. After thinning, the adjusted sample total has the original total as its conditional mean by equal inclusion probabilities. The resulting sequence of scaled sums is a martingale. Its last value is the reported estimate.

At any nonterminal step the remaining counts lie between some a>0 and b≤Ma. Indeed each is a sum of the next stage's future counts with coefficients in [1,M]. For a uniform choice X among the children, (X−a)(b−X)≥0 gives Var(X)≤(b−μ)(μ−a), where μ is the mean. Dividing by μ² and maximizing gives at most (M−1)²/(4M). Sampling N without replacement divides this bound by at least N since distinct draws have nonpositive covariance. If m≤N the step adds no variance. At the last step every future count is one.

Consequently the conditional second moment grows by a factor at most 1+(M−1)²/(4MN) at each of the first k−1 steps. For k≥1,

    Var(estimate) / target² ≤ (1+(M−1)²/(4MN))^(k−1) − 1.

## A check and a trap

Use the full bath with BB=I+A+B, AA=I, AB=BA=B. From B after eight steps the target is 87,381. At caps one, two, five and ten the exact relative variances are about 0.827, 0.316, 0.097 and 0.044. An independent test lists individual child subsets over three steps.

After two steps from B and I, two independent cap-one estimates give expected ratio 91/45, whereas the actual ratio is 21/11. Averaging ratios repeats this bias. The method is for estimating totals. It assumes a tally before thinning and a uniform selection device. It cannot bring back unobserved early losses. A bounded sample size also does not bound the number of bits in the scale register.
