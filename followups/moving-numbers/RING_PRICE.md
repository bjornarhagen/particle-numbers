# The sampling price of keeping only a few particles

Experimental · [Three frequencies](RING_THIN.md) · [Testing bound](EXPOSURE_RESOLUTION.md) · [Verifier](ring_price.py) · [Control](ring_spacing.py)

For the specified anonymous thinning experiment on X+I+B+C at p=1/W, the worst-case trial count at fixed confidence is of order **W⁴**. Here W is the augmented weight. This is a sample count. Preparing the specimens and sampling them cost extra. The result does not apply to every way of observing a particle number.

## Upper bound

Use the exact finite-time responses at the clock setting 1/5, without estimating derivatives. The empty probability has adjacent spacing p(1−p)ᴺ, at least 1/(4W) since N≤W and (1−1/W)ᵂ≥1/4 for W≥2. After rounding to the correct N, the nonzero heavy coefficient in the no-loss reading has magnitude at least |0.0259|/(4W²), using the exact programs for the strict inequality in the response gap. Adjacent distinct integer bc values differ by at least one.

Having recovered the heavy counts, subtract their known contribution to the last reading. For L≥2 the absolute light coefficient is at least

    0.00039 H(L−1) / (4 W³).

Here H(L−1)≥N−2≥W/4. At L=1 the light is known. Thus each stage needs only an absolute frequency precision bounded below by a positive constant times W⁻² for nearest-candidate rounding. The constants can be poor. The three frequencies are averages of bounded indicators. A union bound and the [two-sided Hoeffding inequality](https://nowak.ece.wisc.edu/ece901_concentration.pdf#page=4) give O(W⁴ log(1/ε)) independent trials for error at most ε. Samples may be shared across all three estimates.

## Why even a more informative anonymous observer can need that many

Compare augmented heavy counts (m,m) against (m+1,m−1), with the same single I and m≥2. Both are legal and W=4m+1. Give an observer the retained heavy counts in a fresh random order plus the retained light count. The latter has identical independent law. Reflection symmetry means the observer can simulate even a complete terminal weight history from these data.

Let j,k be the two reported heavy counts. The null distribution is a pair of independent binomial(m,p) draws. For j,k≤m the symmetrized alternative likelihood ratio minus one is exactly

    j(j−1−k)/[2m(m+1−j)] + k(k−1−j)/[2m(m+1−k)].

This follows by dividing binomial masses before averaging the two assignments. For j+k≤m/2 its square is bounded by a constant times (1+j+k)⁴/m⁴. Both totals have law binomial(2m,p) with uniformly bounded moments of every fixed order, by expanding into factorial moments. The complement has probability O(m⁻⁶) by the sixth moment, including any mass outside common support.

Squared Hellinger distance, here one minus affinity, is half the sum of squared differences of square roots. On the common central region use (√r−1)²≤(r−1)² with r the likelihood ratio. The tail is bounded by its mass under both laws. The distance is therefore O(m⁻⁴) per trial. Affinity multiplies, so total variation after T trials is O(√T/m²). Any fixed error below 1/2 requires Ω(m⁴) trials. The subsequence W=4m+1 proves the worst-case lower bound for weights up to a budget.

The program checks exact ratios, including the center boundary, and sums the full finite supports numerically. At m=128, W⁴ times the squared distance is about 4.05. This number depends on the sampling convention and alternatives. It is not needed for the order bound.
