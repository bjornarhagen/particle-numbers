# Equal width, different cost of seeing the second input

Experimental · [Phase law](SMOOTH_PHASE.md) · [Profiles](fixed_width.py) · [Independent samples](width_samples.py)

**For the calibrated phase ratio, splitting mass equally between the endpoints is optimal in two specific senses.** It tolerates the greatest guaranteed shift radius and gives the lowest possible first-order sampling noise for the disturbance below. A smoother blank can be easier to prepare. No energy or fabrication cost is equated here.

## Keep the same width

Use a centered horizontal coordinate X on [−1,1]. Set S=0.2Y, where Y takes ±1 with equal probabilities, independently of X. Read u=X+S, v=Y+bu. The ordinary mean v vanishes, even for b=3. For each profile choose a calibrated sine f(u)=sin(ku) at a simple cancellation. Let D=mean u f(u). The table uses the same width and disturbance. It does **not** fix variance.

| Profile | k | Guaranteed radius below | Variance of X | D | Noise scale |
| --- | ---: | ---: | ---: | ---: | ---: |
| Equal endpoints | 1.571 | 1 | 1 | 0.9511 | 1.00 |
| Projection of a uniform circle | 2.405 | 0.653 | 0.500 | 0.4603 | 1.64 |
| Uniform interval | 3.142 | 0.500 | 0.333 | 0.2575 | 2.75 |
| Smoothed interval | 3.927 | 0.400 | 0.220 | 0.1714 | 4.12 |
| Raised cosine density | 6.283 | 0.250 | 0.131 | 0.0164 | 43.13 |

The smoothed interval is 0.8 times a uniform coordinate plus 0.2 times an independent symmetric smooth bump as in the [phase construction](SMOOTH_PHASE.md). The raised cosine has density (1+cos(πx))/2. For the circle the frequency is a zero of the Bessel function J₀ because the average of exp(ik cos θ) around the circle gives J₀(k). See [NIST's integral representation](https://dlmf.nist.gov/10.9.E1). The code locates the zero by quadrature and bisection. This is a geometric source of a familiar constant, not a universal particle frequency.

## Two lower bounds

A real Fourier zero at positive frequency k requires k≥π/2, since cos(kX) is strictly positive at smaller k. At equality all mass must be at the endpoints, and centering fixes the split. The [phase margin](SMOOTH_PHASE.md) π/(2k) therefore cannot exceed one in these units.

The empirical quotient differs from b by the sample mean of Y f(u) divided by the sample mean of u f(u). Its first-order noise scale per square root of the sample count is

    sqrt(mean f²) / |D|.

Here Y²=1 and mean Y f=0. Since f has zero mean conditional on S, D=mean X f. Cauchy–Schwarz bounds the scale below by 1/sqrt(mean X²), itself at least one. The equal endpoints attain both bounds since f(X+S)=X cos(0.2k). The second bound also holds for other weights satisfying the same conditional cancellation. A fixed variance comparison would isolate the remaining cost of the choice of weight.

This describes local large-sample fluctuations. It is not a finite-sample variance guarantee for an unclipped quotient with possible small denominators.

## Controls and baselines

The independent check draws 160 sets of 1,024 observations at each of three profiles. Scaled empirical standard deviations were 0.97, 1.74 and 2.86, respectively. Ordinary regression through the origin is biased because Y and u are correlated. Its population slope differs from b by 0.2/(mean X²+0.04). Knowing the disturbance law would let a competing observer correct that bias. Knowing the original input b would make the measurement unnecessary. This comparison addresses recovery from final coordinates with calibrated stock and an unknown correlation, not an advantage over storing the inputs.
