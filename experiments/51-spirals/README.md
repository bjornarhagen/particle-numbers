# 51 · Can a spiral give away its growth angle?

**A change of just 0.036° left the inner pattern almost unchanged and replaced every outer pair.** At the golden angle, all 5,456 points we tested had two nearest later neighbors with consecutive Fibonacci gaps in their insertion numbers. Changing the angle by 0.036° in either direction kept that result through the first two size ranges. It failed throughout the last three.

A looser resemblance was easier to find. Of 2,048 evenly spaced angles, 230 gave a gap ratio close to the golden ratio in at least one size range. Just four produced consecutive Fibonacci gaps in a majority of points in any range. The angular grid was too coarse to resolve the narrowest matches.

## What we counted

Put point k at radius √k and angle kx turns, starting at k = 1. The area between successive radii is always π. For each point k, find the two closest **later** points in the plane. If those are k + 34 and k + 55, we record the pair (34, 55). Repeatedly linking every qth point would give q chains, one for each remainder after division by q. The gap is a local measure. We did not trace complete chains or count spirals by eye.

Each column below gives the most common pair for all integer k from K up to but excluding 5K/4. These are annuli because the radius is √k. The columns skip intermediate sizes.

| Angle in turns | K = 64 | 256 | 1,024 | 4,096 | 16,384 |
| --- | --- | --- | --- | --- | --- |
| Golden x₀ ≈ 0.381966 | 21, 34 | 34, 55 | 55, 89 | 144, 233 | 233, 377 |
| x₀ − 0.0001 | 21, 34 | 34, 55 | 55, 110 | 55, 110 | 364, 419 |
| x₀ + 0.0001 | 21, 34 | 34, 55 | 34, 89 | 89, 212 | 212, 513 |
| 13/34 | 13, 34 | 34, 68 | 34, 68 | 34, 68 | 34, 68 |
| √2 − 1 | 12, 29 | 29, 70 | 70, 99 | 169, 239 | 169, 408 |

At K = 64 the golden case gave (13, 21) four times and (21, 34) twelve times. The negative and positive angle changes reproduced the same pair at 15 and 16 of those 16 points respectively. For 13/34, points 34 and 68 steps later lie on the same ray as the starting point. At √2 − 1 no annulus had a majority of consecutive Fibonacci pairs.

## Why Fibonacci gaps appear

The squared distance from k to k + q is

```text
D² = (√(k+q) − √k)² + 4 √(k(k+q)) sin²(πqx).
```

The first term favors small gaps. The second favors almost whole turns. For large k compared with q and a small signed remainder ε = qx − round(qx), the sum is approximately q²/(4k) + 4π²kε². As the points move outward, a small angular error matters more.

Let φ = (1 + √5)/2 and x₀ = 1/φ² = (3 − √5)/2. For the Fibonacci numbers F₀ = 0, F₁ = 1, Fₙ₊₁ = Fₙ + Fₙ₋₁,

```text
Fₙ x₀ − Fₙ₋₂ = (−1)ⁿ φ^(−n)          for n ≥ 2.
```

Check n = 2 and 3, then add successive identities using φ² = φ + 1. These gaps return ever closer to a whole turn, alternating sides of the starting ray. Changing x by Δx adds qΔx to that angular error before wrapping. Even a small change can overwhelm the original error at a large gap. The identity explains why these gaps are good candidates. The distance calculation tests which actually win.

## How often does a match happen?

The [plan](PLAN.md) fixed both rules before the scan. Both require the neighbors to fall on opposite sides of the starting ray, using signed offsets wrapped to half a turn. An exact whole turn or half turn has no side. The strict rule requires consecutive Fibonacci gaps. The loose rule accepts a larger-to-smaller gap ratio within 5% of φ. Each annulus passes when **more than half** of its points pass.

| Passing annuli per angle | None | One | Two | Three | Four | Five |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Strict | 2,044 | 3 | 0 | 0 | 1 | 0 |
| Loose | 1,818 | 171 | 51 | 7 | 1 | 0 |

The loose fraction with at least one hit was 11.23%, above our 5% test. The strict fraction with four or more was 1/2,048, below our 1% test. All seven planned comparisons met their thresholds. These are descriptive counts for one sweep. The five annuli share an angle and the points within them are linked by construction.

**Why the zero in the last column is inconclusive.** Reflection gives the same distances, so we used x = (j + ½)/4,096 for j = 0 through 2,047. The closest sample to x₀ was 0.3819580078125. It reproduced every golden pair through K = 4,096. At K = 16,384 every pair changed to (144, 521).

Near x₀ the golden gaps 233 and 377 land on opposite sides when 233x is just below 89 and 377x is just above 144. This requires 144/377 < x < 89/233. That interval is only 1/87,841 turns wide. The sweep step is over 21 times wider and misses the interval entirely. All sweep angles also have denominator 8,192. A finite set of strict distance comparisons persists under sufficiently small angle changes by continuity. This test cannot single out one exact angle or give a reliable probability for a continuously sampled angle.

## Scope and checks

This geometry starts with the angle already chosen. It supplies no mechanism for a plant or rotating wave to select that angle. For the distinction between this construction and observed plant structures, see [Swinton and colleagues on sunflower spiral counts](https://pmc.ncbi.nlm.nih.gov/articles/PMC4892450/) and [the discussion of different leaf arrangements](https://pmc.ncbi.nlm.nih.gov/articles/PMC8106590/).

Run `python run.py 51` for [named gap counts](neighbors.csv) and [all annulus scores](angles.csv). We considered q = 1 through 2,048. The difference in radii at q = 2,049 already exceeds the second-neighbor distance throughout each annulus. For each smaller gap the radial term decreases with k and the angular term increases or stays constant. Their endpoint bounds let us skip gaps whose best possible distance exceeds two other candidates’ worst distances.

Equal distances favor smaller gaps. No squared distances competing for the first two places were within 10⁻¹⁰ of one another. In 40 annuli several pairs tied for most common. The table records the first in numerical order and the number tied. Every pair counts toward the scores. `python verify.py` recomputes the rankings from complex coordinates using separate distance bounds and checks the totals.
