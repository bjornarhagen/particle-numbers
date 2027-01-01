# A centered stock error can turn a hidden zero into a signal

Experimental · [Uniform observer](UNIFORM_WINDOW.md) · [Sampling cost](WINDOW_NOISE.md) · [Exact perturbations](gain_errors.py) · [Budget check](gain_bins.py)

**Keeping total mass and center fixed is insufficient.** With a shift radius of 0.9 and two balanced heights ±1, a one-percent relative change in the density can make the least-peak-gain uniform reader give 0.2 instead of zero. The ordinary vertical mean stays zero.

## An unknown change in preparation

Let 1/2≤R<1 and d=1−R. Use the uniform-calibrated direct reading mean v f(u). Its weight vanishes off [−d,d] in the operating region, with integral zero and first moment two. Allow the horizontal density on [−1,1] to change to (1+e(x))/2 with |e|≤ε≤1 while preserving mass and center. Keep X independent of (S,Y), |S|≤R, |Y|≤H. Take b=0.

For an odd weight the worst absolute error is exactly

    ε H ∫ from 0 to d of |f(u)| du.

The upper bound follows by applying the relative density error to the reading conditional on each shift and height. To attain it choose Y=±H with equal probabilities and matching shifts ±R. The two intervals in the original X that enter the observer are centered at −R and R and do not overlap except possibly at an endpoint. On the negative interval set e(x)=ε sign f(x+R), then reflect evenly onto the positive interval. Use zero elsewhere. Oddness makes the integral change zero, and reflection keeps the center fixed. The two height contributions now agree in sign. The **same** altered stock serves both populations.

## Best resistance under a fixed peak budget

Suppose |f|≤C with C≥2/d². We can restrict the minimization to odd functions. The odd part still has the required moments, and the reflected perturbation above forces at least the error of that odd part even on a nonsymmetric reader. To minimize absolute weight for a prescribed first moment, put all positive-side mass as far from zero as possible. The optimal weight is C on [a,d], zero on [0,a), extended oddly, where

    a=√(d²−2/C),       worst bias=2εH/(d+a).

Indeed for mass m=∫₀ᵈ |f| the largest possible first moment is dm−m²/(2C), by filling an interval of length m/C from the right. The first moment must be at least one. The formula for a attains equality. With the least feasible peak gain a=0, the bias is 2εH/d. Unbounded gain can at best halve it in the limit. Concentrating the measurement at the edges also increases the sampling variance. A sensor designed for this error has a different shape from the [best direct sensor at Gaussian noise](WINDOW_NOISE.md).

The verifier integrates the piecewise constant laws exactly for nine cases. A separate finite calculation fills weights on a hundred bins. The result concerns a frozen uniform calibration and one class of readers at zero. The error does not mean that the entire cloud loses the input.
