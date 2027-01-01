# When the complete cloud is only cube-root stable

Experimental · [Finite observer](BIN_READER.md) · [Direct and full limits](BINOMIAL_RANGE.md) · [Signal comparisons](bin_noise.py) · [Density check](cloud_noise.py)

**For two fair steps the hidden factor stays identifiable after neighboring bands meet, but the accuracy guarantee changes sharply.** When the shift radius reaches 1/2, even the full final distribution may need about a thousandfold reduction in error for a tenfold improvement in the hidden factor. The statement concerns worst-case **total variation** error in the distribution, with a fixed known upper bound M>0 on mean |v|. It is not a timing, bit-count or sample-count theorem.

Take X as the sum of two independent fair ±1/2 steps. Assume X independent of (S,Y), |S|≤R, mean Y zero, u=X+S and v=Y+bu. For two possible final laws write τ for their total variation distance, half the integral of the absolute difference against a common dominating measure.

| Shift radius | Worst-case change in b between laws at distance at most τ, as τ tends to zero |
| --- | --- |
| R<1/2 | Order τ |
| 1/2≤R<1 | Order τ^(1/3) |
| R≥1 | Even identical laws may have different b |

## Upper bounds from four complex means

Use [four bins](BIN_READER.md) with frequency t=1/(4M). For a candidate law the measured polynomial is

    H(z)=(1+wz)²Q(z)/4,      w=exp(itb),     degree Q≤1.

Here |H(1)|≥3/4 and |tb|≤1/2. For two laws let ε be the sum of the absolute differences of corresponding coefficients, at most 2τ by the disjoint bins and unit-modulus weighting. If R<1/2, Q is constant. The ratio of coefficients H₁/H₀=2w is stable since |H₀|≥3/16. The phase stays on an arc of length at most one, giving a linear bound for the difference in b.

In general let z′ be the other law's double root and d=|1+wz′|, which equals the distance between the two w values and is at most one. If d>0, the other polynomial and its derivative vanish at z′. Thus |H(z′)|≤ε and |H′(z′)|≤3ε. Substitution gives

    |Q(z′)| ≤ 4ε/d²,
    |Q′(z′)| ≤ 12ε/d² + 8ε/d³.

Since Q is at most linear, 3/4≤|H(1)|≤|Q(1)|≤44ε/d³. The angle difference is at most πd/2, so |b−b′|≤π(176ε/3)^(1/3)/(2t). These are conservative constants. One can use any admissible model fitting the four measured coefficients within the error budget and apply the comparison at twice that budget. Solving for a nearly repeated root without checking the fit is a different procedure.

## A matching failure even for the whole distribution

Allow R≥1/2. Take S one more independent fair half-step. Let Z have a fixed centered smooth density ρ with integrable third derivative and mean absolute value below M/2, for example a scaled Gaussian. For small signed b choose Y=−3bS+Z. Then

    u=X+S,      v=Z+bT,      T=X−2S.

Both laws at b and −b are admissible for sufficiently small |b|. By exchangeability of the three steps, mean S conditional on u equals u/3. Thus mean T conditional on u is zero. In the two conditional densities, expand ρ(v∓bT) to second order. The constant and quadratic terms agree. The linear terms vanish by that conditional mean. Integrating the absolute Taylor remainder gives

    τ ≤ |b|³ mean |T|³ · ||ρ‴||₁ / 6.

The two desired factors differ by 2|b|. This shows the cube-root exponent cannot be improved by another observation of the full distribution. The audit integrates the density differences for a standard Gaussian. The ratio τ/|b|³ approaches about 0.3774. Without the Gaussian, the four-bin gap at t=1 is |2 sin b−sin(2b)|/2, also cubic. That last example concerns the bins alone, since distinct point clouds can be far apart in total variation.

For R<1/2 take S=0, Y=Z and compare zero with a small b. The same translation estimate at first order gives τ≤|b| mean |X| · ||ρ′||₁/2. This supplies the matching linear lower example. At R≥1 use the [identical-cloud example](BINOMIAL_RANGE.md), with the vertical coordinates scaled down if needed to satisfy M.

The loss of stability is due to the allowed correlation between S and Y. It is not predicted merely by counting how many measurements we take.
