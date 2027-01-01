# A position budget for the whole receiver

Experimental · [Flat carrier](PLATEAU.md) · [Slope proof](flat_error.py) · [Tolerance check](plateau_tail.py) · [Original failure](POSITION.md)

**Use ε=1/(1024N) for triples of capacity N.** The three integers still round correctly with both kinds of errors present. Each of the five positions can move independently by at most 10⁻⁶/N² of one pulse width in either direction. Each velocity reading can have an additional error of magnitude at most 10⁻²³/N⁶. The result includes any nonnegative normalized spatial average confined to the corresponding position interval. Timing and input shapes remain fixed.

These are sufficient bounds. At the same ε=1/1024 and N=1 in the original quartic case an unknown shift of 10⁻¹² in one location sends the last reading of (1,0,0) times itself into the interval (5.93,5.97). With the new carrier even the largest permitted shift leaves that reading within half an integer of zero. The new guarantee spends energy and velocity precision. Compare [the stronger coupling available for exact positions](SIXTH.md).

## Proof

All shifts stay on the [designated flat regions](PLATEAU.md). Thus the leading term and the fourth-order term proportional to f do not change. Reuse the [continuum bound](MARGIN.md) with the carrier envelope replaced by 1 throughout. Its sixth-order tail is below 2.6 × 10⁻⁵ ε⁶. It applies separately at every position and to any permitted average.

Let M,N₂ be the two multiplier areas. As before m=2/15 bounds their absolute values. Divide each receiver weight by N²/ε⁴. The resulting coefficient is affine in ε², so its absolute value and any positively weighted sum of absolute values are convex. Checking 0 and 1/1024² suffices, with the first endpoint obtained by extrapolating the affine coefficients. The maximum row sum is below 4.6 × 10⁹. The fourth-order contamination and the tail therefore give total bias below

    [385 m²/48 + (4.6 × 10⁹)(2.6 × 10⁻⁵)] / 1024² < 0.115.

This calculation uses the tail at the actual sensor locations. It remains to bound the variation of the explicit fourth-order shape W from the [two-pulse expansion](MOMENTS.md).

On either flat region, f is zero or one. Differentiate the formula there.

    W′ = −f(N₂ B_g+M B_h)/128 − F(N₂ C_g+M C_h)/512
         + fF(2D₂−F D₁)/512.

For B and C expand each cubic in the three fixed launch polynomials and sum absolute values of all 27 ordered integrals. For the last term the two D expressions have nonnegative coefficients in the normalized sender labels. Indeed the local divided moments have nonnegative coefficients by the [launch calculation](TRIPLES.md). The separation is two plus the two local coordinates. In particular D₂−D₁ has nonnegative coefficients. Thus the coefficient sum of 2D₂−F D₁ is largest at the minimum F in the position interval. All other occurrences of F outside this difference can use the maximum F. The finite check multiplies these derivative bounds by the absolute normalized weights and sums over the five sensors. Every row is below 270,000. The contribution from movement is therefore at most

    N² × 270000 × 10⁻⁶/N² = 0.27.

The measurement noise adds at most (4.6 × 10⁹) 1024⁴ × 10⁻²³ < 0.051. The three bounds sum to less than 0.44. We have no corresponding guarantee for errors in the preparation, an unknown time offset or a detector that exerts force on the signals.
