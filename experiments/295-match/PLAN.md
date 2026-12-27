# 295 · Can one light compare two unknown winding counts?

Overlay two rings. At each angle take one arrow times the conjugate of the other, average those products over a lap, and read the length M of that average. For two pure windings the light reads one if their signed counts agree and zero otherwise. Rotating either set of arrows through a constant angle makes no difference. No absolute phase reference is needed.

**Forecast.** The overlap still decides equality for all counts if each ring's root mean square variation in turning speed is at most .45. By .50 some matching and mismatched pairs give the same reading. We expect a sharp boundary between those budgets, with ambiguity at equality. This tests the single global overlap. Spatially resolved measurements can retain more information.

## The prior and the measurement

Measure position θ in radians. Take two unit waves

    f = exp(i(nθ+g(θ))),    h = exp(i(mθ+j(θ))).

Here n,m are arbitrary integers. Take g,j real, absolutely continuous, 2π-periodic with mean g′² and mean j′² each at most B². All means use uniform measure. The relative phase is

    φ = dθ+w(θ),    d = n−m,    w = g−j,    mean w′² ≤ b²,    b = 2B.

Every allowed w occurs by splitting it between the waves as w/2 and −w/2. Likewise comparing the product of two waves with a third tests n₁+n₂=n₃ with b=3B. Split w into thirds with the third sign reversed. Supply the prior independently in both cases.

Write M = |mean exp(iφ)|. A global measurement of each of |f+h|² and |f+ih|² averaged over the ring gives 2+2 Re and 2+2 Im of the complex overlap. Both require a stable relative reference between exposures. An unknown constant offset cancels when taking the length. If reporting power instead, square M and the decision threshold. An error budget on M does not directly transfer to its square.

## Weighted lengths

Use the normalized complete elliptic integrals of [294](../294-opposite/), for 0 ≤ s < 1. In this display the mean is over 0 ≤ t ≤ π/2.

    K(s) = mean (1−s sin²t)^(−1/2)
    E(s) = mean (1−s sin²t)^(1/2)
    U(s) = E(s)−(1−s)K(s).

For the matching case it suffices to work through b = 1.05. At b=0 the pure answers apply. Take 0<b≤1.05 and d=0. Center the range of φ about zero, writing it as [−A,A]. This changes no overlap length. A circuit visits both extrema and returns, so 4A ≤ ∫|φ′| ≤ 2πb, giving A<π. Put r=sin²(A/2), v(y)=√(r−sin²(y/2)). Counting travel in both directions and using Cauchy–Schwarz gives

    b² mean v(φ)² ≥ (mean |φ′|v(φ))² ≥ [(1/π) ∫_{−A}^A v(y)dy]² = 4U(r)².

The substitution sin(y/2)=√r sin t evaluates the integral. It also gives ∫_{−A}^A dy/v(y)=2πK(r) at r>0 and U′=K/2 by differentiating the weighted length, or by integrating first in r. Hence

    M ≥ mean cosφ ≥ 1−2r + 8U(r)²/b².

The right side is minimized at the unique s solving b²=4K(s)U(s), since its derivative is −2+8K(r)U(r)/b². The product increases from zero to infinity. This yields

    L(b) = 2E(s)/K(s)−1.

To attain it, travel from −A to A at speed 2K(s)v with r=s and return symmetrically. The transit takes π. The weighted length gives mean φ′²=4KU and symmetry gives mean sinφ=0. This achieves M=L whenever L≥0, which we will check up to 1.05. L is strictly decreasing there.

## When the counts differ

By conjugation take d>0 and rotate the overlap to the positive real axis. Now choose q(y)=√(1−s cos²(y/2)) with 0<s<1. The chain rule gives mean φ′q(φ)=d E(s), even with backtracking. Since mean φ′² ≤ d²+b², a second Cauchy–Schwarz estimate gives

    (d²+b²) [1−s(1+M)/2] ≥ d² E(s)².

This bound is attained by going forward at speed φ′=d K(s)q(φ). The trajectory makes d turns in 2π, has mean sinφ=0 by symmetry and gives

    b²/d² = K(s)E(s)−1,     R(b/d) = 2(1−E(s)/K(s))/s − 1.

Indeed its mean square speed is d²KE and it spends more time near positive cosφ than near negative cosφ. The product KE increases strictly from one to infinity. To see strict increase, write KE as the average over two independent angles of (ρ+1/ρ)/2, where ρ is the ratio of their square roots √(1−s sin²t). For distinct angles the larger of ρ and 1/ρ increases strictly. Thus every b/d>0 has exactly one parameter s. Also R increases strictly with b/d. Use the sharp bound at a larger budget in the inequality for a smaller one, where it gives a strictly smaller upper bound. The largest mismatch overlap occurs at |d|=1.

If L(b)>R(b), comparing M with the midpoint decides equality. The exact allowable absolute reading error is **strictly below half the gap** since the extremes are attained. The crossing gives identical readings with opposite labels. Both witnesses remain eligible at every larger budget. With no derivative prior even a zero overlap can tie. Take d=0 and a phase rising linearly from 0 to 2π over half the lap and falling back on the other half, or d=1 and a pure winding.

## Finite observation

With N point pairs at θ=2πj/N, j=0,…,N−1, replace the integral by the uniform average. For pure waves d=N gives exactly the same samples as d=0. No fixed N works for unrestricted counts.

If |d|≤D there is a useful sufficient bound. Integrate the difference between exp(iφ) and its value at each cell center by parts over the two half cells. The kernel multiplying its derivative has magnitude falling linearly from π/N at the center to zero at the edges. Its RMS is π/(√3 N). Cauchy–Schwarz thus bounds the absolute error in M by

    π √(D²+b²)/(√3 N).

This uses point samples at exactly paired locations. Full-ring coherent averaging and a sparse array are different measurement assumptions.

## Checks before scoring

Only hand estimates of the integrals and the algebra above guided these tests. No numerical pilot was run. Use standard Python in `match.py` with an independent `check.py`.

1. In `limits.csv` take relative budgets b=.50,.90,.95,1,1.05. For each report L(b), R(b), R(b/2) and the parameter s for each branch. Predict positive L even at 1.05, strict L>R through .95 and strict L<R from 1 on. Find a bracket of width at most 2 × 10⁻⁸ for the crossing by adding two more rows. Require a certified sign at each end and absolute errors below 10⁻⁸ on reported overlaps.
2. For |d|≤2 and N=128 compare the finite observation bound with half the gap at .90 and .95. Predict it suffices at .90 and fails to certify at .95. An inconclusive bound leaves actual separability open.
3. Use `examples.csv` for observed overlaps at N=16 and 128 for the five fixed budgets, d=0,1,2 and w=√2 b sin θ. These spend the full relative budget. Use signed counts n=−7+d, m=−7. Repeat with independent constant offsets 1 and −2 radians and require the change in length below 10⁻¹². Check that the readings are within 10⁻⁸ of the exact integral. At b=1 predict the sine still gives a larger reading for matching counts than for either mismatch even if the unrestricted guarantee has failed.
4. Include pure d=N and the returning triangle above at both sample counts as internal controls. Require both pure d=N overlaps within 10⁻¹² of one and both returning overlaps within 10⁻¹² of zero. Also compare a product with a third wave for signed counts 3,−7,−4−d at the same five budgets and sample counts. Split w into thirds as above and require agreement with the two-wave results within 10⁻¹².

Compute K,E by [the arithmetic-geometric mean](https://dlmf.nist.gov/19.8#i), with modulus √s, and bisect the monotone equations. Certify the saved parameters and overlaps independently by rational enclosures of the [power series](https://dlmf.nist.gov/19.5). The coefficients for K are binom(2j,j)²/16ʲ and those for E use the same coefficients divided by 1−2j. Bound positive tails geometrically. For the sine control expand exp((b/√2)(exp(iθ)−exp(−iθ))) and take the coefficient at −d. The length is the absolute value of

    Σ_{j≥0} (−1)ʲ (b/√2)^(2j+d) / (j! (j+d)!).

Check the alternating tail. Discrete sampling retains coefficients whose index plus d is a multiple of N. Reject each failed forecast separately and keep all rows. An unresolved enclosure precludes that numerical claim. The general bounds rely on the proof, including exact coverage and the supplied phase prior.
