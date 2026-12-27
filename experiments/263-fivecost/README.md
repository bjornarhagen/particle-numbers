# 263 · The first ambiguity in five costs

With unknown gain and offset, the local error coefficient lies between **3.50378 and 3.50388**. The cheapest pair of explanations uses five genuine readings. Permitting arbitrary values at exact denominator zeros leaves this coefficient unchanged.

We study the [232 wave family](../232-subsequences/) with crossing time T=4πλ. Each reading is a limiting optimal perturbation cost at one fixed harmonic. The five labels are known, N through N+4. Each explanation may use a different positive gain and real offset, fixed across its five readings. Bound the error on each reading in original units before applying the gain.

Let e_N(I) be the least error budget, in the sense of an infimum, allowing two candidates in I with N|λ−λ′|≥1/100 to explain the same list. For each sufficiently small fixed closed interval I about the reference λ₀, the [proof](PLAN.md) gives

    N² e_N(I) → min of c(λ) over λ in I.

The numerical interval above is for c(λ₀). It applies in the limit as I shrinks after N grows, or as the half-width of symmetric I goes to zero more slowly than 1/N. We give no finite starting index and no guarantee for separations smaller than the chosen cutoff.

## Why the second or fourth reading matters

For any competing explanations at this error scale, [245](../245-five/) makes their starting phases agree in the limit. So a phase can approach a node in only one position, shared between the two lists. Four ordinary readings remain. Their cross ratio is unchanged by calibration. Its sensitivity to errors gives a lower bound on the cost of a match.

| Position approaching a node | Coefficient at λ₀ |
|---|---:|
| N or N+4 | 6.69346 to 6.69363 |
| **N+1 or N+3** | **3.50378 to 3.50388** |
| N+2 | 8.36372 to 8.36389 |
| No position | At least 6.65391 |

The first three rows are attainable in the limiting sense. The last is a lower bound. Reversing the order gives the ties. For each possible shared position we solved for the shift, gain change and phase change that minimize the largest discrepancy on the four ordinary positions. The fitted residuals agree with the bound from the cross ratio.

The fifth reading still needs to match. For N+1, the two scaled displacements x,y in the [construction](PLAN.md#a-genuine-pair-realizes-the-bound) are about 1.464 and 4.545. They lie on opposite sides of the maximum of the limiting cost profile, at equal height. Both slopes are nonzero. Adjusting one displacement by an amount tending to zero therefore makes the two actual exceptional readings agree exactly for large N. The ordinary errors are split evenly between the candidates.

## What changes if one calibration is known?

Knowing either constant strictly raises the lower limit of the required coefficient. In the normalized comparison X versus U+VY, subtract two ordinary readings. The errors enter as

    X_i−X_j + O(N⁻²) = V [Y_i−Y_j + O(N⁻²)].

The leading differences on both sides have the same nonzero coefficient of 1/N. The bracket thus bounds the initially unknown V, giving V=1+O(1/N). The fitted physical gain and offset changes at the minimizing positions must both be nonzero to first order. Holding either fixed excludes that optimum. This gives a strict lower bound on the liminf for each known constant. We have not computed the new sharp limits.

At N+1 with offset known, one triple gives a necessary coefficient above 17.05 while another gives a bound below 1.96. A single weak subset can hide the constraint. See the [intervals](cases.csv) for all 16 contrasts and the [test margins](controls.csv). All forecasts passed.

The [259 unresolved integer](../259-single/) concerns **different** exceptional positions. This proof uses only 259's cotangents. The [258 slopes](../258-amplitude/) enter only the tests with one constant known. Run `python run.py 263` and `python -B experiments/263-fivecost/check.py --details` with the verified upstream studies. Both implementations use rational enclosures with saved endpoints at spacing 2⁻⁸⁰.
