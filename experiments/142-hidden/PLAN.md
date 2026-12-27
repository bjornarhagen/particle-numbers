# 142 · Does a hidden pattern also hide its permanent winding?

Use identical point scatterers at the marked vertices of a regular polygon. Compare two readings of this same geometry. One is the full scattering intensity averaged over orientations. The other is the winding after launching the marks in the [119 wave](../119-launch/PLAN.md). Some pairs in this study tie at **every** scattering magnitude and **every** reading of a specified cubic memory. Can they still differ in the absolute number of permanent turns?

The scattering model describes idealized fixed sites. The wave dynamics here are our own rule on the ordered slots. We do not identify this rule with a force between atoms, a quantum state or a mechanism producing the scattering.

## Fixed pairs

1. Use **all six pairs on 27 slots** from [140](../140-blind/). For positive a < b < c with b+c = 9 take d = 9−a. Start with a mark at zero. The clockwise gap lists with the last step back to zero are

       X   c a d a b d
       Y   a d c a b d

   Retain the indicated orientations. Record earlier coverage by [103](../103-neighborhoods/pairs.csv) up to rotation, reflection and exchange. These are follow-up tests on a previously studied family. No selection from new outcomes. Check the 140 mask and polynomial conditions directly. The relevant exceptional r is the unique root in (0,1) of

       f(r) = 1−r^(b−a)−r^b+r^d.

   For each endpoint distance w below one lap check all pair counts and divisibility of the weighted triple difference Σ ΔT(j,w) r^(w−j) by f. Here T counts starts with marks at offsets 0,j,w, with 0 < j < w. By [140's recurrence](../140-blind/PLAN.md#rearrange-three-gaps) all cubic readings agree at the exceptional r. A check at r=1/2 must expose each pair.

2. Use **pair 0 on 24 slots** from [96](../96-triples/README.md#one-example-you-can-check). In group 20 that experiment reported +1 versus 0 through time 320 on several numerical grids. Try to certify this known absolute difference for the exact recurrence with the same samples at h = 1/16 and d = 1/40. This is a replication.

3. Try a **fresh pair on 36 slots**. Start from the six-mark pair on twelve slots in [134](../134-six/). Its masks are reflections. Place a three-mark pattern S at each tripled mark position, working modulo 36.

       X₀ = {0,1,3,4,5,8},  Y₀ = {0,3,4,5,7,8}
       S = {0,1,20},         X = 3X₀ + S,  Y = 3Y₀ + S

   The three residues modulo three ensure unique sums. Every triple count agrees because the convolution uses the same three shifts. More explicitly, expand the product of three indicators at the requested offsets. For each of the 27 choices of shifts this asks for one triple count on the tripled inputs. That count either vanishes in both or reduces to the same count on the twelve-slot rings. These inputs and the 24-slot pair should each defeat **every** cubic of a common linear filter summed over all starts. Check powers of four distinct marked taps as a contrast. Verify that no rotation or reflection relates either pair. As a control replace S by {0,1,2}. This decoration is symmetric, so the resulting pair must be related by reflection. The control is geometric only.

## What scattering can distinguish

Put sites at unit vectors pⱼ of angles 2πj/n in a plane. For one fixed orientation define the ideal intensity at vector q by

    I(q) = |Σⱼ exp(i q·pⱼ)|²

with the sum over marked sites and identical unit scattering amplitudes. Average over directions of q on a sphere of radius Q. For separation r, the cosine of its angle with q is uniform on [−1,1]. Integrating exp(iQr x) in x thus gives sin(Qr)/(Qr) with limit 1 at zero. This is [Debye's scattering formula](https://doi.org/10.1002/andp.19153510606) with Q in radians per length and the [orientation average](https://onlinelibrary.wiley.com/iucr/itc/Ha/ch3o2v0001/) over all three-dimensional orientations. For lag ℓ the distance is 2 sin(πℓ/n). The equal ordered pair counts imply **the same averaged intensity for all Q**. Check the counts exactly by lag. No need to fit sampled curves.

Predict that full oriented intensities can distinguish all eight main pairs even after rotating or reflecting the slot labels. Indeed I(q) is the finite exponential sum over **directed** difference vectors of occupied sites. A directed nonzero chord pⱼ−pₖ determines its ordered endpoints except for the alternative −pₖ,−pⱼ. To see this, the chord midpoint is perpendicular to the difference and has fixed length. There are at most two choices in this plane, opposite each other. For odd n the alternative sites do not exist. For even n merge each ordered pair with its opposite reversed pair when counting. Compare the resulting exact histograms against every dihedral alignment, including the symmetric control. A difference suffices. Restrict q to a generic line giving distinct projected frequencies. Equality for all q would force the difference coefficients to vanish by differentiating at zero and inverting the Vandermonde matrix. This argument assumes arbitrary q, calibrated axes and exact intensities.

## Dynamics and falsification

Use γ = .06, h = 1/16, d = 1/40, slot width 8, and the symmetric quintic pulse of 119. At sample j in each slot, let t = min(j+e,128−j−e)/64 and v = t³(10−15t+6t²). For mark fraction p, let μ = p mean(v) and V = p mean(v²)−μ². Set speed s = strength × (bit × v−μ)/√V. Use u₀ = 1 and u₋₁ = 1−i d(1+γd/2)s. The two cases in each pair have identical sorted velocities and cyclic autocorrelation.

| Length | Sample shift e | Strength | Mark fraction |
| --- | ---: | ---: | ---: |
| 27 | 1/2 | 2.2 | 2/9 |
| 24 | 3/8 | 1.6 | 1/2 |
| 36 | 1/2 | 1.6 | 1/2 |

Predict at least one **absolute** permanent winding difference on 27 slots. The most promising subgroup is a=1, where the first possible triple contrast arrives one or two taps earlier than for a=2 or 3. Predict at least one absolute split in that subgroup, and no absolute split for a=3. For 24 slots predict the two signed integers given above. For 36 slots predict at least one tick with different signed winding and take the stronger risk of different absolute permanent windings. Report every individual outcome, including signed ties, opposite signs with equal magnitudes, ticks missed by always predicting equality, and failures of protection. A finite disagreement alone gives no claim of permanence. This sample cannot estimate typical success on arbitrary rings.

Test one explanation of a long initial tie. Let k be the largest consecutive word width at which both histograms agree. Align a k-slot window as closely as possible to the center of each bond. Each endpoint lies at least m = 64(k−1) grid steps from the nearest exterior site. Equal counts of words with repetitions permit a bijection of the bonds for each position within a slot. For each such matched window, apply the [139 estimate](../139-contact/PLAN.md#why-a-local-transfer-proof-might-work) using the common shift e, its own gain, and the actual amplitude bounds. Require squared moduli ≤16 and

    (1+.06d/2)² (strength²/V) · (4/3) < 129(1−129d²/4).

Whenever 2·2^(−m)·(1289/711)^(t/2) < 2⁻⁴¹, every event and exclusion through tick t transfers within the two-unit allowance of 119. The exact stencil alone suffices through tick m. Test equality of positive and negative event counts separately at each tick of the guaranteed prefix. Any failure there rejects the calculation. Record the later actual first differences, if any, in event counts and winding. A failed sufficient bound is inconclusive.

Use 119's integer launch enclosure with a failed 128-bit control and then 1,536, 2,048 or 2,560 initial fractional bits. Resolve every signed cell through tick 6,000 and require [115](../115-protect/) protection at time 150 for a permanent claim. Test the limiting shape using [125](../125-limits/). Save the five launch tables, the geometry and the paired comparisons. Use an independent checker of the geometry, memory cancellation, scattering counts and chronology. Rebuild every rounded trajectory separately with `--replay`.
