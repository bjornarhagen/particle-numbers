# What happens when a bounded cloud gets Gaussian tails?

Experimental · [Compact threshold](WIDTH_TEST.md) · [Pure Gaussian](TAIL_READING.md) · [Finite estimator](mixed_stock.py) · [Swapped copies](mixed_pairs.py)

**Positive Gaussian blur changes a loss of information into a change in how fast information accumulates.** For a uniform stock on [−1,1], the old drift threshold was one. With fixed blur and bounded heights the multiplier can always be recovered. The two open ranges on either side of one have sharply different rates.

Take u=Z+σX+S and v=Y+bu with Z uniform on [−1,1], X an independent standard normal and (S,Y) independent of both. Fix σ,M>0 and |S|≤R, |Y|≤M. Consider the smallest worst expected absolute error from N independent observations over all slopes and disturbance laws.

| Shift radius | Error order as N grows |
| --- | --- |
| R<1 | 1/√N |
| R>1 | 1/log N |

These powers hold with the other parameters fixed. This comparison leaves the critical case R=1 open. Exact identifiability there already follows from bounded Y and unbounded u. Without the Gaussian part, the [copy construction](WIDTH_TEST.md) can destroy identifiability at R≥1. For a given M take the two slopes small enough to respect it.

## Below one

The first k=floor(1/(1−R)) positive frequencies πj give the [arc bound](TILTED_PROBES.md) with no tilt. Write c=cos(πR). For at least one j, |E exp(iπjS)|≥(c+cos(π/(k+1)))/[(1+|c|)k]. The calibrated quantities are

    Dⱼ=E u exp(iπju),     Nⱼ=E v exp(iπju)=bDⱼ.

The uniform transform has derivative of magnitude 1/(πj) at iπj. Gaussian blur multiplies it by exp(−(σπj)²/2). Thus the largest denominator is bounded below by

    f=exp(−(σπk)²/2) [c+cos(π/(k+1))] / [(1+|c|)πk²].

Use empirical means and pick the largest denominator magnitude. If that exceeds f/2 take the real part of the ratio. The empirical residuals N̂ⱼ−bD̂ⱼ are averages of centered variables of magnitude ≤M, so the expected absolute error on this event is O(1/√N) by summing over the fixed list. Use v/u at the largest |u| otherwise. This fallback event has probability O(1/N) by Chebyshev at a population witness. Its error is bounded by M/max |u| with uniformly bounded second moment for N≥3, by the scaled [Gaussian density bound](TAIL_READING.md). Cauchy–Schwarz suffices. No prior bound on b is needed. The calibration can become extremely ill-conditioned near one. Numerical underflow of f requires a different precision or a smaller test range.

For the matching lower order set S=0 and choose independent Y with density cos²(πy/(2M))/M on [−M,M]. Its square root extended by zero has square-integrable weak derivative. Translating by hu changes that square root in L² by at most |hu| times the derivative norm, by integrating the derivative. For slopes zero and h, the squared distance between joint square roots is therefore O(h² E u²). For N copies this is at most N times as large by multiplying the affinities. Total variation is bounded by the L² distance of the square roots by Cauchy–Schwarz. A sufficiently small constant times N^(−1/2) as h gives fixed positive common mass and proves the lower order.

## Above one

For the upper bound divide u by σ. Regard (Z+S)/σ as a bounded shift and bσ as the desired slope. The [Gaussian score](TAIL_READING.md) gives error O(1/log N) after rescaling.

For the lower bound let r=R−1 and c=M/(2r). Take signs ε=±1 and slopes b=εd. Start with an independent copy Z′ of Z and an independent Gaussian shift G of variance σ²d/(c−d), 0<d<c. Use

    S=Z′+G,    Y=−ε(2dZ′+cG).

The observed pair splits into independent sums

    (Z+Z′, εd(Z−Z′)) + (σX+G, ε[dσX+(d−c)G]).

Swapping Z and Z′ preserves the first law across signs. The second is Gaussian with zero covariance and identical variances across signs. Cut to |G|≤r. This enforces both bounds for sufficiently small d. With L=log N take

    d=c r²/[r²+2σ²(L+log L)].

As in the [simple pair](GAUSSIAN_COST.md) the discarded mass is o(1/N). The N-observation common mass tends to one, so worst error is at least (1−o(1))d. The construction also has centered disturbances. The duplicate spends one unit of available shift and the remaining r hides the Gaussian information. This argument gives the order without using the proposed sharp Gaussian constant.

At σ=0.1 and R=0.75 the certified gain below the boundary is already only about 0.00054. These are asymptotic statements. They do not order all readers at practical sample sizes.
