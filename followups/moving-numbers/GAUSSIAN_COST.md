# A million observations can still hide the sign

Experimental · [Gaussian stock](GAUSSIAN_STOCK.md) · [Overlap bound](gaussian_cost.py) · [Independent integral](gaussian_overlap.py) · [Upper bound](TAIL_READING.md)

**With unit disturbance limits and one million observations, slopes about ±0.0295 can give clouds whose entire data sets overlap by at least 99%.** The overlap concerns the distributions of complete experiments. It is independent of how the observations are processed.

Use X standard normal, independent of (S,Y), with |S|≤R and |Y|≤M for fixed positive R,M. Observe N independent copies of u=X+S, v=Y+bu. Measure the worst expected absolute error of estimating b over all slopes and disturbances. The argument also applies if S and Y must both have zero mean.

## Two nearly identical preparations

Let c=M/R and 0<d<c. Start with an unbounded Gaussian shift of variance d/(c−d) and mean zero. For a sign σ=±1 use

    b=σd,        Y=−σcS.

Then u=X+S, v=σ[dX+(d−c)S]. They are jointly Gaussian with zero covariance. Their variances are c/(c−d) and cd for either sign. Both experiments have the same uncut density.

Condition each preparation on |S|≤R. This supplies the required bounds and preserves centering and independence from X. In observed coordinates the events are |du−σv|≤M. Each loses the same probability q. Their intersection contains mass at least 1−2q of the original common law. On that intersection the conditional densities are identical. Thus the common mass of the N-observation laws is at least

    [(1−2q)/(1−q)]ᴺ       when q<1/2.

On the common mass the sum of the two absolute errors is at least 2d. Even the best estimator must have worst-case expected error at least d times the displayed fraction. Similarly the equal-prior probability of a wrong sign is at least half the common mass.

## Logarithmic cost

Take L=log N with natural logs, for sufficiently large N. Choose

    d=RM / [R²+2(L+log L)].

The cut is at √(2(L+log L)) standard deviations, so q=erfc(√(L+log L)). Integrating the normal tail gives Nq→0. The common mass tends to one and the lower bound times log N tends to RM/2. At unit limits the finite bound on expected error is 0.029226 for one million and 0.015841 for a trillion, rounded to six places. The independent check integrates the joint event |v|+d|u|≤M. The [upper bound](TAIL_READING.md) has the same logarithmic order. These examples alone leave a factor of two in the leading constant.
