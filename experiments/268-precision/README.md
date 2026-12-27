# 268 · Four or seven directions at the same shot count?

**Four gives smaller current errors in this comparison.** At exact axes the mean squared error of the pair (B,C) is less than 77% of the seven-axis value for every pure d orbital. Every nonzero real linear combination of B and C also has strictly smaller variance. The estimate of A is identical. These are statements about current estimates. Whether the estimated winding is more often right is a separate question.

The [255 designs](../255-seven/) infer the current A+B cos(2θ)+C sin(2θ) around the equator. In the [254 angular model](../254-octupole/), each shot on a fresh identical preparation gives one angular momentum outcome m. Both designs use half the shots on the pole for A, then split the other half evenly among tilted directions. Both use the same linear contrast on the tilted scores.

| Design | Tilted axes | Tilt height | Score on each tilted shot |
|---|---:|---:|---|
| Seven | 6 | 1/√3 | 5(m³−m)/8 |
| Four | 3 | 1/√5 | (5m³−17m)/8 |

The first score retains just the directed mean current. The second uses a combination of the first and third angular moments. Both are calculated from the same kind of individual outcome. The largest absolute tilted score drops from 3.75 to 1.5. The exact comparison also accounts for the different tilts and for how the outcome probabilities depend on the state.

## Why the first attempt failed

The variance of the score on one state can be written as a quadratic form on **two identical copies** of the state vector. If the difference of variances were positive on the entire symmetric tensor space, we would be done. That test failed. Even a symmetric vector can mix terms from several distinct states. The sign on those extra vectors can differ from the sign on identical copies.

We kept the variance operator on two factors and added identity operators on extra factors. This leaves its value on identical copies unchanged. Requiring the whole vector to be symmetric across more factors restricts which two-factor expressions it can produce. This is an algebraic certificate. It does not require a joint quantum measurement or more experimental shots.

| Test | Outcome on the larger symmetric space |
|---|---|
| Two factors, total variance | A negative direction |
| Two factors, B alone or C alone | A negative direction in both tests |
| Three factors, total variance | Four below 77% certified. The 76% test has a negative direction. |
| Three factors, B alone | Strict improvement certified |
| Three or four factors, C alone | A negative direction in each test |
| Five factors, all directions | Strict improvement certified |

The B and C comparisons correspond to projection angles 0 and π/2. The latter gives the same sign test as π/6 by rotational symmetry. [The polygon argument](PLAN.md#one-finite-test-covers-all-angles) covers every angle by an affine combination of 22 rational tests. All their 126-dimensional forms passed. The negative results explain why weaker certificates failed. They do not exhibit real states attaining a 76% ratio or establish an optimal constant.

## Deciding the winding with sampling and axis errors

Let N be a multiple of 12 and δ the maximum deviation of each intended axis in radians, set before outcomes are observed. With probability above 99%, the sum of the absolute error in A and the Euclidean error in (B,C) is at most

    K δ + 4 √(V/N).

| Design | Upper bound on K | V | Upper bound at N=120000 and δ=.001 |
|---|---:|---:|---:|
| Four | 12.290 | 1675/24 | .10876 |
| Seven | 12.411 | 2025/8 | .19613 |

The angle term hardly improves. Although the largest absolute four-axis tilt score is only 1.5, its operator can change at a rate as large as √189/4 per radian. Using the score range alone to bound axis effects would miss this sensitivity.

If the estimated |A| exceeds the estimated length of (B,C) by more than the bound, report two turns with the sign of the estimated A. If the length exceeds |A| by more than the bound, report zero. Otherwise abstain. The probability of reporting a wrong result is below 1% overall. This does not give a conditional error guarantee among the accepted cases.

## Limits for any rule required to answer

* At perfect axes there are pairs with opposite classifications and margin ||A|−‖(B,C)‖| above 1/(4√N) where the worst error probability exceeds 32%. Their overlap makes the entire N-shot records hard to distinguish, even if the protocol chooses each axis after seeing earlier outcomes.
* For small positive δ an unknown common rotation can make two states with margins above 4δ give identical observations at all actual axes while having different windings on the intended circle. Then even unlimited shots cannot lower worst error below 50%.

The [lower examples](PLAN.md#how-small-a-margin-can-defeat-any-decision) fix the orders of the two contributions, leaving gaps in their constants. We made no comparison with other allocations or optimal estimators.

Two disclosed numerical pilots guided the proofs. Both exact implementations verified all 30 [matrix tests](bounds.csv) and all [controls](controls.csv) including the negative directions. They use different constructions of the angular operators and symmetric tensor sums. Run `python run.py 268` and `python -B experiments/268-precision/check.py --details`. There are no external data files.
