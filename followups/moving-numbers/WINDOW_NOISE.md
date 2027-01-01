# A different optimum for sampling noise

Experimental · [Uniform overlap](UNIFORM_WINDOW.md) · [Exact energies](window_noise.py) · [Repeated sampling](window_samples.py)

**For a uniform cloud, halving the common interior costs a factor of eight in samples for the best direct reading at zero.** Here the samples are independent and the error measure is variance. The best response to rare large errors and the best response to ordinary sampling noise differ.

Use the [uniform cloud](UNIFORM_WINDOW.md) with d=1−R>0. Require one fixed mean of F(u,v) to equal b for every allowed joint law of the shift S and vertical offset Y, including unknown bias. Test noise at one particular law with deterministic shift t and independent centered Gaussian height noise of variance σ²>0. The kernel may be nonlinear and of at most polynomial growth. The estimates below are for direct sample averages, not arbitrary estimators.

## A lower bound even for a nonlinear kernel

Choose any slope b₀. Define

    f(u) = mean over Y of Y [F(u,Y+b₀u)−b₀] / σ².

Shift the Gaussian height by an arbitrary small constant. Differentiating the exact mean with respect to that constant gives mean f(u)=0. Differentiating instead in b at b₀ gives mean u f(u)=1. These derivatives act on translated Gaussian densities and are justified by polynomial growth on a bounded horizontal domain. They hold for every t in the uncertainty interval. The [common interval proof](UNIFORM_WINDOW.md) forces f to vanish outside [−d,d] in the observed domain.

Conditional Cauchy–Schwarz at each u now gives

    mean (F−b₀)² ≥ σ² mean f² ≥ 3σ²/d³.

The last inequality follows from mean u f=1 and mean of u² restricted to [−d,d] equal to d³/3. The lower bound is sharp. Set f(u)=3u/d³ inside the overlap and zero elsewhere. The reading

    F(u,v) = b₀+(v−b₀u) f(u)

is exact for every b and attains the bound at its chosen reference b₀. The reference is a tuning parameter. A reader tuned at zero does not attain this variance at every unknown slope.

## What changes the optimal shape?

For unit variance and b₀=0, the variance per sample is

| Weight optimized for | Variance |
| --- | ---: |
| Mean square, linear inside the interval | 3/d³ |
| Peak gain, signed step | 4/d³ |
| Position slope, odd tent | 16/(3d³) |

All three satisfy the same exact mean. At d=1/4 even the best weight costs 192 in variance per sample. The independent simulation uses **different** noise, a symmetric height ±1 tied to maximum shifts. It checks 640 batches of 4,096 samples per width. Conditional on retention the horizontal position is uniform and independent of the disturbance because each layer supplies exactly the same central density. The linear weight's noise formula still applies at its reference.

A second option divides the empirical sum of u v on the retained points by the sum of u² there. At the Gaussian test law it has the same asymptotic normal scale without a supplied slope reference. This is a large-sample distributional claim. Given k retained points, its conditional Gaussian error has variance σ²/Σu² for their positions. Integrating near the origin in k dimensions, the absolute first moment diverges at k=1 and the second moment diverges at k=1 or 2. For finite variance use a positive denominator floor or withhold the estimate for all k below three. A floor may introduce bias. At d=1/4 eight samples miss the whole interval with probability about 0.1001. The simulation uses much larger batches. A correct implementation has to handle insufficient observations separately from a valid zero.
