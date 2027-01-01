# How many independent samples does a hidden input cost?

Experimental · [Four-bin error](BIN_NOISE.md) · [Separation calculation](cloud_samples.py) · [Sampling illustration](sample_fit.py)

**For one two-step stock, the rate for halving worst-case error changes from fourfold to 64-fold sample scaling once neighboring bands meet.** These factors describe the powers of N in the asymptotic rates. The bounds do not give exact sample-count ratios.

Take the [two fair steps](BIN_NOISE.md) and a known bound M>0 on mean |v|. A sample reveals one final coordinate pair (u,v) drawn independently from the joint law. No initial labels are available. The risk is expected absolute error in b, minimized over all estimators and maximized over all admissible preparations. Constants below may depend on M.

| Shift radius | Order of the best worst-case error with N samples |
| --- | --- |
| R<1/2 | N^(−1/2) |
| 1/2≤R<1 | N^(−1/6) |
| R≥1 | Bounded away from zero |

## Four empirical bins suffice for the upper bounds

Form the [four means](BIN_READER.md) at t=1/(4M). Each observation contributes a complex value of magnitude one to one bin. The sum of the four empirical mean squared errors is at most 1/N by independence. Write e for the random sum of absolute coefficient errors. Cauchy–Schwarz gives mean e at most 2/√N.

When R<1/2 minimize |2 exp(itb) H₀−H₁| on |b|≤2M using the empirical coefficients. The true b gives a residual at most 2e. At the minimizer the residual for the true coefficients is at most 4e. The coefficient |H₀|≥3/16 and the bounded phase arc give error of order e.

For larger R<1 minimize the sum of absolute polynomial value and first derivative at z=−exp(−itb) on the same compact interval, using the empirical polynomial. The true b scores at most 4e. At the minimizer the corresponding true score is at most 8e. The [double-root estimate](BIN_NOISE.md) gives error at most a constant times e^(1/3). Concavity gives the N^(−1/6) expectation bound. The observer uses a one-dimensional optimization. The script illustrates a coarse grid on a smaller interval. Its noisy results are not used to infer the rates.

## Even full samples cannot improve the exponents

For 1/2≤R<1 compare the two [opposing slopes](BIN_NOISE.md) b=±d, S an independent fair half-step and Y=−3bS+Z. Take Z Gaussian of standard deviation σ=M/2. Then v=Z+bT with T=X−2S, |T|≤2 and mean T conditional on u equal to zero. Choose a=d/σ=(1/4)N^(−1/6), so the first absolute moment bound holds.

Conditionally on u, in units of σ, the two densities divided by the standard normal density φ are

    L±(y) = mean over T given u of exp(±aTy−a²T²/2).

Jensen's inequality gives L±≥exp(−2a²). Multiplying out the square, integrating the Gaussian and expanding the exponential gives

    ∫ φ (L₊−L₋)² = 4 Σ over positive odd j of a^(2j) (mean[Tʲ | u])² / j!.

The j=1 term vanishes. Since |T|≤2 the result is at most 4(4a²)³ exp(4a²)/6. Dividing by the lower bound on L₋ controls the integral of squared density difference divided by the negative density. It therefore also bounds the squared distance of the square roots of the densities. The same bound holds after averaging over u, whose distribution is identical in both models.

For N independent observations the integral of the product of square roots becomes its Nth power. Hence the squared distance of square roots grows by at most N. Total variation is bounded by this distance by Cauchy–Schwarz. With the chosen a we get

    TV for N observations ≤ √[N · 4(4a²)³ exp(6a²)/6] < 0.13.

On the common part of the two laws the sum of absolute estimation errors is at least 2d. Thus at least one expected error is at least 0.87d. This is a lower bound for every estimator using even the complete samples.

For R<1/2 use S=0 and Y=Z. Conditional on X the two Gaussian locations differ by 2dX. Completing the square gives affinity exp(−d²X²/(2σ²)), the integral of the product of their square roots. Taking d=σ/(4√N) keeps the product laws' total variation below 1/2 by the same argument. At R≥1 the [equal-cloud construction](BINOMIAL_RANGE.md) needs no noise. Scale its vertical values to fit M. In every case |b|≤2M gives a trivial constant ceiling.

Slow rates from indistinguishable mixtures are familiar in statistics. [Heinrich and Kahn](https://arxiv.org/abs/1507.04313) study a different estimation problem for finite mixing distributions. The bounds here follow from the specific observation and nuisance model above. They say nothing about dependent samples, observing trajectories or reusing the original operands.
