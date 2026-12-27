# 262 · How much error hides a different crossing time?

**An invented value at an undefined cost can make two times much easier to confuse.** For unknown gain, just one such substitution in the two explanations cuts the limiting error coefficient from about 1.94 to .68. For unknown offset, one substitution brings the coefficient below .48. Allowing two brings its upper bound below .043. Two tests failed for this last case, so this study leaves its positive lower bound open.

The model is the [232 family](../232-subsequences/) with T=4πλ. We use four consecutive limiting costs N through N+3 as in [259](../259-single/). A candidate explanation has either an unknown gain with zero offset or an unknown offset with gain one. Bound the error in each reading in original units before applying the gain. Substitutions are allowed only at **exact** zeros of the denominator B_n.

| Unknown | No substitutions | At most one | Up to two |
|---|---:|---:|---:|
| Positive gain | 1.93648–1.95102 | .67321–.67852 | .67321–.67852 |
| Offset | .55625–.62737 | .36790–.47747 | 0–.04283, unresolved lower bound |

The substitution count applies **across both explanations**. The table gives outward bounds at λ₀ on the coefficient of 1/N². The error threshold e_N(I) is the infimum budget at which the same list can come from two candidates in I with N|λ−λ′|≥1/100. For the five cases with a verified positive threshold, N²e_N(I) tends to the minimum of the corresponding coefficient over any sufficiently small fixed closed interval around λ₀. The table applies in the limit as this interval shrinks. It also applies if the half-width tends to zero more slowly than 1/N.

## Where the ambiguity comes from

Most phases are far enough from a node for the ordinary expansion of each cost to apply. Four ordinary positions require a coefficient above 6.65. A candidate can have at most one exceptional position. It can approach a node and still give a defined cost. With two such candidates we have two possible arrangements.

* **Same position.** The other three readings leave one constraint after calibration and a small phase adjustment. Its smallest maximum discrepancy can be attained. The exceptional values match at different displacements on either side of the maximum of the cost profile, both with well-defined costs. For unknown gain and no substitutions, this is cheapest at N+1 or N+2.
* **Different positions.** Only the outer pair N and N+3 or the inner pair N+1 and N+2 can survive the phase comparison. Two shared ordinary positions then constrain an integer. Each exceptional reading has to match an ordinary one. A genuine return and a replacement at a zero give different possible displacements, and therefore different distances to the integer. A blank cannot match an ordinary reading.

For gain with at least one substitution the outer pair with exactly one replacement wins. For offset without substitutions the outer pair with two genuine returns wins. The outer pair also wins with a one-substitution budget, using one genuine return. The smallest upper bound with two substitutions is for the inner pair, each candidate reporting a value at its own undefined position.

## Failed checks and limits

The [259 near miss](../259-single/README.md#which-comparison-failed) occurs precisely for that inner pair with two substitutions and unknown offset. The required shifted interval straddles 2. This failed prerequisite was known after the [plan](PLAN.md) was frozen. Before scoring, we changed both scripts to record the strict positivity test instead of aborting on its first failure, as specified in [266](../266-correlation/PLAN.md#preserve-the-first-test). We kept the signed 259 endpoints. For an actual distance the lower bound becomes zero when the interval crosses an integer.

Both `offset_12_0_positive_gap` and `offset_allow2_positive` failed. The upper bound still follows by construction. Zero as a lower bound leaves the strict positive threshold unproved here. We do not infer that a pair can match at zero noise. Study 266 tests a narrower estimate separately. All other [controls](controls.csv) passed, including the comparison of the three-position fit with its optimum, the equal-height profile examples and the ranking tests.

Use `python run.py 262` and `python -B experiments/262-threshold/check.py --details`. The [case intervals](cases.csv) use units of 2⁻⁸⁰. The proofs require the specified ideal costs at each fixed frequency. There is no numerical bound here on the first usable N, on the width of the interval I, or on the full range of uncertainty for smaller separations.
