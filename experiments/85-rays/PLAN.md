# 85 · Are prime returns shadows of higher-dimensional directions?

The [clouds of 61](../61-golden/) come close to their old directions after some numbers of breaths. Several [record returns](../77-returns/) had prime lags. A geometric filter might favor primes even when the unfiltered physics has no preference. We have seen the earlier records. We set this test before generating new profiles or measuring these contrasts.

## Physical inputs

Use the radial equations, one positive push of 0.0002 and the two main grids of 61. The retrospective sample is profiles 0.982 through 0.986 at intervals of 0.001, cases 0 through 9. The prospective test uses **eight new profiles** at w = 0.98225, 0.98275, 0.98325, 0.98375, 0.98425, 0.98475, 0.98525 and 0.98575 on each grid. Keep radius 448, damping from 240 outward, time steps 0.1 and 0.05 at h = 0.25 and 0.125 respectively. Evolve through 110,000. Predict the direction advance per breath α = Ω/σ independently using [37](../37-spectrum/).

Use the peaks in central magnitude from the primary detector of 61, sampling every 2 and smoothing with half-width 80. The first origin is the first peak at or after 20,000. Also take each of the next 15 peaks as an origin. Measure all positive lags through 144 from each origin. Repeat the pooled tests with half-width 48 and with stride 8 and half-width 80. Apply the phase, charge, 250–700 spacing and 2 × 10⁻⁷ dip resolution checks of 61. Report unresolved cases without choosing replacements.

## Three meanings of a new direction

At lag n let xᵢ be the measured advance in turns from the chosen origin for cloud i, mᵢ = floor(xᵢ + 1/2), and yᵢ = |xᵢ − mᵢ|. A raw return requires every yᵢ ≤ 1/8 of a turn. Also test 1/16 and 1/4. Use each cloud on its own, each pair, then each triple, grouping only within a grid and sample. Group cloud directions at the same **number of breaths**. They need not be at the same physical time. The additional coordinates are an analysis choice. We simulate no interaction between these clouds.

The integer point (n,m₁,…,m_d) represents one ray in d + 1 dimensions. Compare three distinct filters.

1. **First integer point.** There is no smaller positive k with all k mᵢ/n integers. This question is arithmetic alone. It ignores what earlier peaks actually did.
2. **First observed ray.** No earlier lag k ≥ 1 at this origin had n mᵢ(k) = k mᵢ(n) for every cloud. Compare with every earlier observed point, even before the range used for the prime comparison.
3. **First close return along that ray.** The present point passes the raw return test and no earlier observed point on the ray passed it. This is the primary filtered measurement. Also report how often an earlier lattice point was available but no earlier close observation occurred.

For a rigid direction xᵢ = nαᵢ these filters agree at close returns. Any smaller integer point on the same ray has residuals scaled down by k/n. For measured clouds that implication is a test. Use the actual observations, including their timing fluctuations, for filters 2 and 3.

## A prediction before the field calculation

For independent constant advances uniform on one turn, the nearest integer modulo n is uniform and independent of its signed residual. At tolerance ε the raw return probability is (2ε)ᵈ for every n. Count how many of the nᵈ possible grid directions are new by removing directions already represented on earlier grids. If A_d(k) counts the new directions at denominator k, then

```text
A_d(n) = nᵈ − sum A_d(k) over earlier k whose grid divides the n grid.
```

The filtered probability is the raw probability times A_d(n)/nᵈ. For prime n only the zero direction repeats, so A_d(n) = nᵈ − 1. This predicts an apparent prime advantage from the filter alone. Compare with exact direct grid counts and with the rigid steps at the computed Ω/σ values. Include a synthetic nonuniform trace in which an available shorter direction is missed.

## Frozen tests

Compare prime p and composite c, both between 31 and 144 inclusive, with |p−c| = 6. This matches size closely and fixes the residue modulo six. Use every eligible pair with equal weight even if a lag appears more than once. As controls use |p−c| = 30 for the same residue modulo 30 and |p−c| = 1 for immediate neighbors. Report all counts. The prime contrast is the mean over pairs of the prime rate minus the composite rate, in probability units. The primary results average over all 16 origins. These shifted origins and overlapping cloud groups are repeated measurements.

* **Filtering effect.** At tolerance 1/8 and separation six, predict a larger prime contrast after the first-close filter than before it. Require a gain of at least 0.01 in one cloud and an absolute gain less than half the one-cloud gain in three clouds, on both new grids. Also compare the probability of a first observed ray without imposing a return threshold. The three-cloud condition is rarer, so report the geometric retained fractions separately from probability differences. Failure on these profiles is possible even if the uniform calculation is exact.
* **Extra prime preference in the field.** For one cloud at the same settings, require a positive raw contrast of at least 0.05 and a positive raw contrast in excess of the Ω/σ prediction of at least 0.05. Require both on both new grids, with both signs reproduced under the alternate detectors. For a candidate also require the shift controls below. This test could reject the candidate without proving exact equality.
* **Search controls.** Shuffle the association of lags with outcomes within the fixed 30-lag blocks starting at 31, 61, 91 and 121, preserving residue modulo six in each block. Use the same permutation across dimensions, tolerances, grids, origins and models, NumPy PCG64 seed 8501, 4,096 draws. For each draw record the largest absolute contrast across the three tolerances, three matched distances, one to three clouds, both new grids and all individual and pooled origins, for raw and raw-minus-clock rates. Use the primary detector. Compare each of the four main raw and excess contrasts to this maximum. Require at most 5% as large including ties. Also report the single-comparison tails. These are diagnostics of a chosen relabeling, not independent samples from a law of nature.

The ray count is bounded here to lags through 144. A result about primitive directions does not show that physical space has extra dimensions or that the field recognizes prime numbers.
