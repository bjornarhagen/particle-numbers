# 173 · The energy of one zero

**On any ring of length L≥25, a single energy threshold separates guaranteed preservation of winding from possible changes at any integer.** For smooth periodic data, energy at or below this threshold protects winding. At every higher budget, however small the excess, some smooth launch changes from m turns to m−1 for any prescribed integer m. The threshold at L=25 is about .942809041582.

These claims concern the continuum wave with positive damping and freely chosen initial displacement and velocity. The crossing statement is **local in time**. It makes no prediction about the final winding of the constructed launch. It does not show that an earlier family starting at the constant field reaches every integer.

## Equality depends on smoothness

Call the threshold B(L). Among periodic H¹ profiles that meet zero, the lowest possible spatial energy is attained by a real arch up to position and phase. H¹ here means that the profile and its spatial derivative are square integrable. The arch starts at zero, rises to a maximum b below one and returns to zero at the seam. The increasing branch follows

    R′=√(2[V(R)−V(b)]),       V(r)=(1−r²)²/4.

Choose b so that the round trip takes length L. Then

    B(L)=L V(b)+2∫₀ᵇ √(2[V(r)−V(b)]) dr.

The [minimization proof](PLAN.md#the-least-cost-of-a-zero) explains why this choice is unique. The two one-sided spatial derivatives at the seam are nonzero and opposite. Thus the minimum is possible in H¹, while a continuously differentiable periodic profile with a zero must spend **strictly more**. This distinction is what protects smooth waves even at equality.

The protected states also satisfy [170's convergence result](../170-settle/) with the same explicit rate. There is a subtle point in [extending the proof](PLAN.md#protection-including-equality). At equality, convergence in H¹ alone would allow a limit with a zero. The decaying free wave disappears in that limit, and the remaining part has a uniform H² bound. This gives a continuously differentiable limit and excludes the arch.

## How one zero changes a very large winding

Near the seam the arch is almost zero. Rotating the field rapidly there is cheap because the angular energy density is the squared radius times the squared phase gradient divided by two. For an integer m choose q=2m−1. Rotate the arch through qπ over a short interval of length h/q², with 0<h≤1. The two endpoint directions are opposite, which makes the signed arch join smoothly at the seam. Supply imaginary velocity i h/L.

This constructs the wave **at the crossing**. The spatial and temporal derivatives at the zero are nonzero and perpendicular. Before the crossing the short arc around the seam contributes an angle near +π. Afterward it contributes near −π. The rest of the curve contributes near qπ on either side. The [local argument](PLAN.md#a-crossing-between-any-adjacent-integers) gives the integer change m→m−1. Reverse the velocity for m−1→m, or use q=2m+1 with that reversed velocity to start at m and gain one turn.

The excess energy at the crossing is below 4h independently of m. By continuity a launch just before it also fits that budget. For example at m=137 and h=10⁻⁸ the phase rotation fits within a length of 1/7452900000000 and the excess is below 4 × 10⁻⁸. The same argument works for every integer. No arithmetic feature of 137 is used.

## When the lowest energy exists

For a fixed winding m, put κ=2πm/L. A uniform twist exists for |κ|<1 and has energy L(2κ²−κ⁴)/4. If this energy is at most B(L), the twist attains the least energy for that m. In all other cases B(L) is the infimum. One can get arbitrarily close from above, but no nonvanishing profile of that winding achieves it. The [proof](PLAN.md#the-infimum-at-each-integer) uses compactness below the threshold and the crossing construction above it.

The [finite-length correction](PLAN.md#how-close-is-bl-to-the-infinite-length-value) is positive. These bounds on 2√2/3−B(L) are rounded outward.

| Length | Lower bound | Upper bound | Winding magnitudes with a minimizer |
| ---: | ---: | ---: | --- |
| 25 | 3.12 × 10⁻¹⁶ | 4.51 × 10⁻¹⁴ | 0, 1 |
| 8π | 2.55 × 10⁻¹⁶ | 4.51 × 10⁻¹⁴ | 0, 1 |
| 216 | 1.53 × 10⁻¹³³ | 2.21 × 10⁻¹³¹ | 0, 1, 2, 3 |

## Controls and checks

* Removing the transverse velocity leaves the seam at zero for a time interval. This follows by finite propagation from a neighborhood where the signed arch is stationary.
* Replacing q by q+1 only in the phase, keeping the original width, breaks the spatial derivative match. Its two slopes are opposite.
* Using width h instead of h/q² makes the same excess estimate fail for |q|≥3. This concerns the bound.
* On a short ring of length 3, the constant zero profile attains the least cost of a zero at 3/4. Protection at equality fails.

Run `python run.py 173` at the project root and `python -B experiments/173-arch/check.py --details` for the arithmetic checks. The [bounds](bounds.csv) and [lengths](lengths.csv) enclose the estimates using separate exponential series in the two implementations. The gap and threshold columns are integers in units of 10⁻¹⁸⁰. The [54 crossing formulas](turns.csv) and [controls](controls.csv) use exact rational comparisons. These are checks on the [analytic construction](PLAN.md). They do not sample near-zero waves on a finite grid.
