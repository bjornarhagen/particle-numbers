# How much accuracy survives in another perspective?

Experimental · [Hidden differences](QUIET_VIEWS.md) · [Recovery weights](view_rate.py) · [Moment checks](view_rate_check.py)

**One family of alternative arithmetic readings has a limiting error exponent of one half.** In the ideal mixed response, for every fixed nonzero real c the exponential reading with weight exp(cx) can be approximated with error O(η^β) for any 0<β<1/2 as measurement error η tends to zero. No fixed exponent above 1/2 works. These assertions concern a worst case over smooth signed pulses of bounded integral norm. The constants can be enormous.

At c=0, ordinary area multiplication has error at most η with a single measurement on the same carrier. This gives a direct comparison using the same information source.

## Observing a power series in position

Use the [flat central carrier](CARRIER_ERROR.md) with a=1, b=1/2. On |u|≤h=1/10 with u=s−1/2 we have f=1 and F=u. Normalize the mixed velocity by dividing by λ=δ², with δ=ε/4 fixed in (0,1/4). Use sender profiles of integral absolute value at most one. Write Dₖ for the divided moments of the actual separation d in [1,3]. Its signed distribution has total variation at most one.

The [mixed formula](RELATIVE_SERIES.md) becomes an ordinary power series in u. Its even and odd coefficients are

    p₂ⱼ   = δ^(2j) D₂ⱼ / (2j)!
    p₂ⱼ₊₁ = −δ^(2j) D₂ⱼ₋₁ / (2j+1)!    for j≥1 in the odd case.

The linear coefficient vanishes. Truncation after odd degree m≥3 retains precisely D₀ through Dₘ₋₁. Since |Dₖ|≤3ᵏ/k!, the omitted signal is at most

    Uₘ = (3δh)ᵐ / (m!)² / (1−3δh/(m+1)²).

This bound follows by dropping one extra power of δ and two powers of u on odd moments, and using a geometric bound.

## Recovering the desired scalar without knowing the inputs

Our target is the integral of exp(c(d−2)). Truncate its Taylor polynomial in d−2 through degree m−1. The omitted integral is bounded by exp(|c|)|c|ᵐ/m!. Convert the polynomial to divided powers of d. The coefficient of Dₖ is

    cᵏ Σ from i=0 to m−1−k of (−2c)ⁱ/i!.

The code substitutes the relations for p above to obtain one row of weights acting on the polynomial coefficients. The largest absolute weight is at most m! Bᵐ for a constant B depending only on c and δ.

Interpolate the measured profile on m+1 equally spaced points in [−h,h] by a polynomial of degree m. Each datum can be wrong by η, so relative to the true truncated polynomial the discrepancy at each node is at most η+Uₘ. The sum of absolute monomial coefficients of all Lagrange basis polynomials is bounded by

    (1+h)ᵐ (m/h)ᵐ / m! ≤ [e(1+h)/h]ᵐ.

Indeed the ith denominator magnitude is (2h/m)ᵐ i!(m−i)!, while the numerator's coefficient sum is bounded by (1+h)ᵐ. Multiply the interpolated coefficients by the fixed row and sum. Altogether the error is bounded by

    Cᵐ (1/m! + m! η)

for a fixed C large enough. The weight and interpolation steps can be combined into a single sensor row.

## Reading this as a rate

For sufficiently small η choose the largest odd m with (m!)²≤1/η. The next odd degree fails that inequality, so 1/m! is at most (m+1)(m+2)√η and m!η≤√η. Since log(m!) grows like m log m, the remaining exponential and polynomial factors are smaller than η^(−γ) for any fixed γ>0 once η is sufficiently small.

The [finite-difference launches](QUIET_VIEWS.md) exclude every better exponent than 1/2. To use them as a noise test, observe the midpoint between the silence record and the nonempty record. Either input is then compatible with the same observations and one of the two answers must incur at least half their difference. The boundary exponent itself requires a separate estimate.

## Limits of this bound

The crude interpolation estimate is a proof of convergence. For c=1 and δ=1/8 it is still uninformative at m=65 even with errors below 10⁻¹⁸¹. The [finite comparison](VIEW_SAMPLES.md) instead computes exact weights and a smaller bound. All statements here use errors on the normalized mixed derivative. A real detector would also have to separate this derivative from other powers of the sender amplitudes.
