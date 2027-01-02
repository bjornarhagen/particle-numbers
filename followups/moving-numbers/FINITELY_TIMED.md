# A finite comparison using only which weight drops first

Experimental · [One-vessel assumptions](UNFORCED_WEIGHT.md) · [General identification](WELL_MIXED_VIEW.md) · [Verifier](finitely_timed.py) · [Control](chamber_race.py)

**For a promised pair of heavy singletons, a conditional test can reach both error probabilities below 1% in 261 paired trials.** This is a smaller task than reconstructing a general packet.

Let X,Y each be one B or C. In two synchronized, equally fast, independent vessels pool X+X and X+Y using fresh copies. These are sums, before any contact. The initial weights are four. A first hidden contact with rate r leaves one I, one A and one heavy. All three possible pairs now have unit rate. After the next contact only one light and one heavy remain. Consequently the weights go from four to three to two, with independent waiting intervals

    Tᵣ = Exp(r) + Exp(3),     U = Exp(1).

No labels have been observed. Count a win if the X+Y vessel drops first. The probability is one half when X and Y agree. Otherwise, with λ the matching rate and μ the mixed rate, it is

    1/2 + 3(μ−λ)(λ+μ+3) / [2(λ+μ)(λ+3)(μ+3)].

One derivation conditions on the winner of the first exponential stage. At any stage with rates a,b the first arm advances with probability a/(a+b). Recursing until one arm completes gives the expression. The audit checks 196 integer rate pairs this way.

## Decision fixed for rates one and two

Either assignment of those rates to λ and μ is allowed. Disagreement gives win probability 0.35 or 0.65. On 261 independent comparisons report disagreement at 109 wins or fewer, or 152 or more. Exact binomial sums give 0.91993% false positives and 0.98970% missed disagreements. The cost is 522 vessels over the trials and 1,044 input particles, with a common start and fresh copies. There is no claimed optimality and no uniform guarantee as the rates approach each other.

For a separate control with known rate assignments one can use a single vessel per trial and compare its two intervals. The probability Tᵣ<U is 3r/[4(r+1)]. On 340 repetitions report rate two at 149 or more successes. Both errors are below 0.979%. This second test uses durations, so a nonlinear clock change can affect it.

## What the comparison cannot cancel

A common strictly increasing clock transformation preserves who wins. A persistent speed difference between vessels is a separate issue. If both pairs are identical with matching rate one, but the test arm runs twice as fast throughout, the win probability is 76/105. The original rule falsely reports disagreement with probability above 99.9999%.

Independently randomizing the assignment of the two samples to physical vessels with fair odds restores the null probability to one half by symmetry. With the same twofold speed difference and the stated rate alternatives, however, the missed-disagreement probability rises to 7.77%. Randomization fixes this bias under the null. Power still needs calibration. This is a model-based prediction for an experiment, with no laboratory data.
