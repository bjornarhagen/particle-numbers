# The ordinary product can require unbounded gain

Experimental · [Full mixed response](RELATIVE_SERIES.md) · [Finite comparison](COMPARISON.md) · [Gain bounds](ordinary_gain.py) · [Approximation check](edge_bound.py)

**At a fixed nonzero coupling below one, no reader can recover the exact product of areas from the whole final velocity profile with uniformly bounded gain for every smooth signed input.** This includes nonlinear readers. It holds even with the earlier amplitude and slope restrictions if arbitrarily small launches are allowed. It does not apply to a finite alphabet with rounding.

Gain here means a constant L such that the absolute answer near silence is at most L times the largest absolute velocity anywhere on the unit observation interval. Any Lipschitz reader that assigns zero to silence has this property. Only p₂ at t=2 is observed. The carrier is the original quartic.

## From an arbitrary reader to a linear test

Assume this bound and exact recovery. Multiply both inputs by the same amplitude a, divide the inequality by a² and let a tend to zero. By the [mixed derivative](RELATIVE_SERIES.md) we must have

    |D₀| ≤ L ‖R‖∞

for all smooth directions g,h. A sharp direction can be scaled down to fit the bounds before taking this limit.

Let K(d) be the continuous spatial profile in the mixed formula with Dₖ=dᵏ/k!. Choose g concentrated at z=1/2 with unit area and h a signed sum of smooth approximations of point masses inside (2,3). The kernel is continuous by uniform series convergence. The inequality passes to

    |Σ cᵢ| ≤ L ‖Σ cᵢ K(dᵢ)‖∞,    3/2 < dᵢ < 5/2.

Thus sending each K(d) to 1 defines a bounded linear functional on their span. Zero combinations must have zero coefficient sum. Extend it to continuous profiles without increasing its norm by the real Hahn–Banach theorem. This argument allows the original reader to be nonlinear.

## Why the linear test fails

Applying the functional to K(d) gives a real analytic function of d on the whole line by the factorial denominators. It equals one on an open interval. Its Taylor coefficients at zero give

    L₀(f)=1/λ,      L₀(f F^(2j))=0 for j≥1,

where L₀ denotes the extended functional. Put H=F/F(1). Then L₀ assigns 1/λ to f(1−H²)^m for every positive integer m. Yet these profiles converge uniformly to zero. In fact H=10s³−15s⁴+6s⁵≥s³, so

    f(1−H²)^m ≤ 16 s²(1−s⁶)^m ≤ 16/(3m+1)^(1/3).

The last bound follows by maximizing in s⁶. Boundedness is impossible. Even eliminating just the first m higher even shapes requires gain at least (3m+1)^(1/3)/(16λ) for a linear reader normalized on f.

## Approximation remains possible

For the ideal mixed profile only, take λ=1/64 and ∫|g|,∫|h|≤1. With absolute error 0<η≤1/256 in the profile choose s=η^(1/8) and divide the measured value there by λ f(s). The area product error is at most 26 η^(3/4).

Indeed |Dₖ|≤3ᵏ/k!. Put x=9λF². Dropping the factorials, the terms beyond D₀ cost at most (1+F/(3f))x/(1−x). For s≤1/2, f≥4s² and F≤16s³/3, so x≤4s⁶ and F/(3f)≤2/9. The bias is at most 10s⁶. The measurement error costs at most 16η/s². This result excludes the cost of measuring a derivative by finite launches.

A projection can be unique in the algebra and identifiable in ideal data, yet have no uniform linear error budget for a particular physical measurement.
