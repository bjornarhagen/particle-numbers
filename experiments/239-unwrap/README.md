# 239 · Two short groups identify the crossing time

For the mathematical family in [232](../232-subsequences/), **24 high-frequency costs identify the crossing time exactly if the data are exact and the family is known**. With small bounded measurement errors the worst possible time uncertainty is proportional to the error. There is also a simpler estimate needing no calibrated cost values. One control showed that it may use fewer measurements than expected.

The quantity to find is λ=T/(4π), where T is the time at which the otherwise unchanged wave passes through zero. The family varies the sine amplitude 2 by a sufficiently small amount. Each cost Lₙ is itself a limit of an optimization over further launch changes, as in [226](../226-restricted/). The claims concern ideal access to these numbers. They do not show how to measure a cost from a single observation or simulate an arbitrarily narrow pulse.

## How to read the phase

Take twelve consecutive costs starting at a large integer N, then another twelve starting at N+s with s the integer part of √N. The [direct method](PLAN.md#a-direct-estimator) needs the branch 0<λ<1/2 and the established spacing. It does not take a prior numerical estimate of T as input.

1. In each group of twelve use the [236 cross ratio](../236-ordinal/) on three disjoint groups of four. The median gives a first estimate of λ with error of order 1/N. A ratio of neighboring differences also recovers the fractional part of Nλ, or of (N+s)λ in the second group. The leading unknown offset and scale cancel.
2. Subtract the two fractional phases. The result gives sλ up to an integer. Multiplying the first estimate by s only amplifies its error to order 1/√N. Rounding therefore fixes the missing integer eventually.
3. Use the refined estimate to fix the integer in Nλ itself. This gives λ with error of order 1/N², even with errors up to 1/N² in the costs. The argument permits arbitrary entries at frequencies where the cost formula is undefined.

The asymptotic proof does not give a starting N. It holds uniformly within a sufficiently small neighborhood of the original launch.

## How exact identification follows

If two candidate parameters could explain the observations, the direct method puts them within a constant times 1/N² of each other. On this short interval at least one of the observed costs has a derivative of fixed sign bounded away from zero. The reason is that three successive well-separated phases cannot all have the same squared sine. [The derivative calculation](PLAN.md#stronger-result-using-parameter-derivatives) controls the errors left after differentiating the expansion. At the original parameter the largest absolute **leading** derivative among such a triple is at least 1.066. The rigorous bound for the full derivative is asymptotic.

If each observation error is at most ε≤1/N², this confines all compatible λ to an interval of length at most a constant times ε. At zero error the compatible parameter is unique. This last step requires the full cost model in a sufficiently small parameter interval. The [lower-bound proof](PLAN.md#a-lower-bound-without-differentiating-the-spectral-error) shows why the order 1/N² cannot be improved at ε=1/N² by using a different fixed finite number of frequencies from N to 2N.

## Finite checks and one failed prediction

The [trials](trials.csv) use a synthetic cotangent law. They test phase recovery and integer choices separately from the wave proof. Here are upper bounds on the worst errors in each set. The factors in the headings are multipliers of the absolute error.

| N | Trials | First estimate × N | Final estimate × N² |
|---:|---:|---:|---:|
| 256 | 8 | .109 | .525 |
| 4,096 | 8 | .113 | .542 |
| 53,760 | 12 | .081 | .484 |
| 1,048,576 | 10 | .113 | .543 |

**We expected direct rounding without the second group to fail at least once. It never did in these 38 trials.** Even the largest first error multiplied by N stayed below .113, leaving room before an incorrect integer choice. The negative margin in `direct_failure` remains in the [controls](controls.csv). A possible explanation emerged after the plan was frozen, before seeing the trials. The second-order change in the cotangent profile may cancel from the cross ratio. This deserves a separate test.

The last two trials deliberately change the synthetic angle from λ to λ+1/N. Both groups then see phase changes much smaller than a whole cycle because the main shift is one full cycle. The largest cost differences multiplied by Ns were under 264. Both methods selected the shifted angle, missing the intended one by about 1/N. This illustrates ambiguity with a larger error allowance in a synthetic law with fixed offset and scale.

## Further deduction after the plan was frozen

The derivative estimate gives a lower bound even if the observer can request **every** cost in the band, in any order. This goes beyond the planned fixed-list test.

Fix a rational p/r strictly inside the allowed interval of λ. For each large N set λ(N)=p/r+1/(3rN), using the same N in the denominator throughout the band. At each index j from N to 2N, jλ(N) differs from a point of the 1/r grid by between 1/(3r) and 2/(3r). Every phase is at least 1/(3r) from an integer. Throughout an adjacent interval of length 1/N² the phases still stay at least 1/(4r) away for large N. The upper derivative bound therefore holds for **all** these costs there with one constant.

Choose two parameters in that interval separated by a sufficiently small positive constant times ε. At every index their costs differ by at most 2ε. Returning the midpoint value at each index gives exactly the same admissible responses for either parameter, even on an adaptive path. This proves a worst-case error of at least a constant times ε for positive ε≤1/N². The hard parameters can change with N.

## Replay

After verifying 232 and 236, use `python run.py 239` and `python -B experiments/239-unwrap/check.py --details`. The [checker](check.py) recomputes all 40 finite trials. The [coefficients](constants.csv) and control intervals use outward endpoints. Empty pass flags indicate recorded diagnostics without a score. See the [plan](PLAN.md) for the two separate uses of smooth dependence and the precise branches and numerical conventions.
