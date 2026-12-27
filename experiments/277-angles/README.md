# 277 · One tilt works at every spin

**Fix the second spin axis at twice the arctangent of the square root of the golden ratio.** At every spin, any two exact distributions along these axes leave at most finitely many pure states. The [adaptive third setting](../272-adaptive/) can then separate them. Several other tilts have the same guarantee.

Write θ for the angle between the axes, x=tan²(θ/2), m for twice the spin and n=m+1. We count rays up to common phase. One criterion governs whether a measurement pair always leaves a finite list. Every square submatrix of the transition matrix must have nonzero determinant.

## Why some tilts fail

* If x=p/q is positive rational in lowest terms, failure is guaranteed at **every m≥p+q**. At equality a single transition amplitude vanishes. At higher m, a larger submatrix can be singular even when all its entries are nonzero. In 272, t=1/2 meant x=1/4. Its first two failures at m=5 and 6 continued at 7 and 8. The [explicit witnesses](PLAN.md#explain-both-failures-at-once) passed all tests through denominator 13 of sin²(θ/2)=p/(p+q), covering four successive degrees each.
* Irrationality alone is insufficient. At x=2−√3, a diagonal entry vanishes at m=4. Even a 45° tilt with x=3−2√2 failed there, now in a two-row submatrix.
* Every transcendental x works at all spins. So does every positive algebraic x with a negative real conjugate, another root of its irreducible polynomial. At that negative root, the determinant calculation converts to a sum of positive contributions from paths. A zero at the positive root would imply a zero at the negative root too.

## Does the golden ratio give the largest safety margin?

It wins a particular proof bound. For a quadratic irrational with negative conjugate, [the bound](PLAN.md#a-lower-bound-and-where-the-golden-ratio-enters) guarantees every k-row squared determinant d is at least F^{−k(n−k)}. Up to reversing the second axis, the golden ratio minimizes F, giving F<9. The determinants here use orthonormal spin amplitudes. Rescaling basis vectors can change their sizes.

The actual minima gave a different ranking. The table gives the smallest d across all square submatrices, rounded to three significant figures. Bigger is better on this measure.

| m | x=(1+√5)/2 | x=1+√2 | x=1/√2 | x=8/5 |
|---:|---:|---:|---:|---:|
| 1 | .382 | .293 | .414 | .385 |
| 2 | .0557 | .0858 | .0294 | .0533 |
| 3 | .0132 | .00736 | .0214 | .0146 |
| 4 | .000173 | .000108 | .00119 | .000212 |
| 5 | 7.37·10⁻⁶ | 1.59·10⁻⁵ | 2.05·10⁻⁵ | 5.02·10⁻⁶ |
| 6 | 4.85·10⁻⁷ | 3.99·10⁻⁷ | 4.07·10⁻⁶ | 9.27·10⁻⁷ |
| 7 | 2.12·10⁻⁸ | 2.93·10⁻⁹ | 3.68·10⁻⁹ | 5.13·10⁻⁸ |
| 8 | 1.21·10⁻¹⁰ | 2.16·10⁻¹¹ | 3.98·10⁻⁹ | 1.21·10⁻⁹ |

The prediction that the golden ratio would beat or tie both other certified choices failed at **seven of eight degrees**. Its sole win was m=7, spin 7/2. Even then 8/5 beat it. This nearby rational won five times against the golden ratio in the declared comparison m=2 through 8 and also at m=1. At m=13 it necessarily fails.

### Why the ranking changed at seven

This is an inspection **after** seeing the results. Here are row and column sets attaining the minima, with indices starting at zero. A string such as 034 means indices 0, 3 and 4.

| m | Golden ratio | 1+√2 | 1/√2 | 8/5 |
|---:|---|---|---|---|
| 6 | 034 × 136 | 012 × 012 | 035 × 036 | 024 × 125 |
| 7 | 15 × 16 | 0123 × 0123 | 0245 × 0456 | 125 × 127 |
| 8 | 1356 × 0456 | 0123 × 0123 | 2345 × 1458 | 0135 × 2347 |

At 1+√2 the first consecutive rows and columns are limiting. Their squared determinant is exactly (1+x)^{−k(n−k)}. At 1/√2 a cancellation moves the minimum far lower at seven than at six, then the minimum rises slightly at eight. In the monomial matrix at seven, divide the limiting determinant by t⁴(1+x)⁶. The remaining factor is

    45−231x+462x²−378x³+84x⁴ = 297−210√2    at x=1/√2.

That is about .0152 despite individual terms larger than 200. In the golden case at seven the limiting determinant uses only two rows. After dividing by t(1+x) its factor is

    −6+57x−147x²+147x³−57x⁴+6x⁵ = 63x−102    at x=(1+√5)/2.

Different row sets constrain the two tilts. The table uses the normalized sizes, including the powers and row weights removed here. The isolated win says nothing about [other occurrences of seven](../../WHY_SEVEN.md). We picked out that index only after comparing all eight.

## What this says about accuracy

Three issues are separate.

* Even at the best tilt some k-row squared determinant is at most 2^{−k(n−k)}. The determinant bounds singular values but need not rank the sensitivity of complete instruments.
* The **list** after two settings can change markedly. The [orthogonal example](PLAN.md#how-much-can-an-exact-list-change-under-small-errors) gives a unique ray on one input. Moving only the second distribution by at most 2^{1−m/2} in total variation can add a possibility orthogonal to that ray.
* Restricting the last test in 272 to one highest-outcome probability can be costly. On one orthogonal pair, even the best axis gives a gap only 2^{1−m}. The same axis separates that pair perfectly with the entire distribution, because the two states occupy opposite parities. The [kernel calculation](PLAN.md#conditioning-of-the-last-coherent-test) bounds the best single-probability gap from below for every orthogonal pair. It gives no common noise threshold for a whole list.

## Records

Run `python run.py 277` and `python -B experiments/277-angles/check.py --details`. Direct determinants and the exterior recurrence agreed on all [160 minima](minors.csv) and [293 controls](controls.csv), including the seven ranking misses.

In the minima table, the `zeros` column counts vanishing minors of that size. Row and column masks use bit j for index j. The exact minimum is (a+b√d)/q using the last four columns. Complementary minors have equal magnitudes, so we store sizes through ⌊n/2⌋. The tilt labels `gold`, `silver`, `root`, `near` follow the four comparison columns. The labels `half`, `right`, `central`, `eighth` use x=1/4, 1, 2−√3 and 3−2√2. The four numbers for each `tv2` test encode the squared total variation in the same radical convention.
