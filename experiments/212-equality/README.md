# 212 · Arbitrarily high positive winding at the critical cap

**Equality belongs on the high side.** For the [wave in 156](../156-persist/) the second critical peak A† lies between **2.181741 and 2.196895**. Allowing smooth, purely imaginary changes to the initial velocity with peak at most A† and arbitrarily small RMS permits positive winding as large as desired. For each fixed finite peak cap the winding stays at least −2 when the RMS change is sufficiently small. The final winding is −1.

These are continuum statements for this launch and this class of perturbations. The peak is a bound on the **change** in initial velocity. The construction only requires peaks approaching the allowed cap from below. A different, sufficiently narrow pulse is used for each target height. No single launch gives an infinite excursion.

## Why equality works

[209](../209-curvature/) left the boundary open. Close to the original zero at time T≈4.8707084491, the real part passes through zero once at each nearby position. Only where the imaginary part vanishes at that same time can the field change winding. Their order in time matters. If all the positive changes come first, large temporary positive winding becomes possible even though the final count stays fixed.

Let s be the imaginary spatial slope, k the real spatial curvature, d the attenuation from damping and P the accumulated conversion between imaginary and real displacements along the incoming ray. The threshold compares

    D(y) = (y²−s²)/(2y),     y = dA,
    r₀ = 2k/P−s.

When D(y)>r₀, alternating narrow lobes of the imaginary profile can put the positive changes first. When D(y)<r₀ the curvature rules out this ordering and positive excursions. At A=A† the two expressions agree exactly. A first-order comparison on the original background gives no slack.

The [proof](PLAN.md) uses two widths.

1. Send in a preliminary disturbance of width proportional to h. Its initial velocity vanishes within h of each starting point ±T of the incoming rays. The changed wave has a single crossing at time Tₕ=T+O(h²). The pulse changes s, k and P at order h. At the old cap the new value of D−r₀ is λhΛ+o(h) for the choice of sign λ in the [primitive](PLAN.md#a-pulse-with-flat-centers). We obtain **.25249 < Λ < .26734**. Choose λ=+1. The new threshold is strictly lower.
2. Hold that h fixed. Choose a second peak between the two thresholds. Now [209's construction](../209-curvature/PLAN.md) applies on the changed background. Narrow the second disturbance until its initial velocity fits wholly inside the regions where the first is zero. The peaks never add. Both RMS changes can be arbitrarily small.

The order of the choices is essential. The time shifts and spatial separations can be tiny. These arguments imply no guarantee for a particular grid or sampling rate.

## What the checks resolve

The [ray calculation](rays.csv) integrates along (r,T−r) with rigorous allowances for the spectral approximation, the uncertain endpoint, and the motion of the field within each time slab. Two algebraically equivalent expressions for Λ are enclosed separately. The [reported intersections](limits.csv) below are rounded outward.

| Slabs per time step | A† | Λ |
|---:|---:|---:|
| 1 | 1.4595 to 3.6360 | −.690 to 1.530 |
| 16 | 2.1299 to 2.2512 | .2010 to .3199 |
| 128 | 2.181741 to 2.196895 | .25249 to .26734 |

One slab was inconclusive. At 128 slabs each formula alone establishes the sign and beats the predicted .01 margin. The [omission checks](controls.csv) show why the size needs all three contributions. Holding k fixed would give Λ between .634 and .643, holding P fixed gives .422 to .442, and dropping the spatial variation of the conversion coefficient gives .364 to .385. All three keep the sign and overstate the effect.

### Two control tests remain inconclusive by direct evaluation

Subtracting the intervals for D and r₀ directly failed to resolve the signs at A†±.01 at **every** resolution. Even the finest brackets for the difference span zero, from −.00600 to .00297 below and −.00294 to .00604 above. These rows remain recorded as inconclusive.

A separate explanation after scoring uses that the same y occurs in both terms. Since D(y)=r₀ at the original cap,

    D(y+δ)−r₀ = δ [1+s²/(y(y+δ))]/2,     δ = ±.01 d.

Here y>.645 and .29<d<.30 by [196](../196-cap/constants.csv) and the finest calculation. Hence y+δ stays positive, the sign is that of δ, and the magnitude exceeds .0014. Independent interval subtraction lost this dependence. The main equality argument uses the strict sign of Λ and is unaffected.

## Reproduce

First verify [156](../156-persist/), [183](../183-slips/), [196](../196-cap/) and [209](../209-curvature/). Run `python run.py 212` and `python -B experiments/212-equality/check.py --details`. The [driver](equality.py) and [checker](check.py) use the respective independent evaluation routines of [199](../199-imaginary/). Divide the saved integral and limit endpoints by 2⁷². In the controls a sign of zero means the interval includes zero. The numerical checks concern the unchanged background and its response coefficients. The two-pulse conclusion uses the analytical proof.
