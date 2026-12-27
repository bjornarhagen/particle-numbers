# 83 · Which winding will a launch leave?

Freeze these choices before running the new profiles. In [72](../72-slips/) the same late winding could follow different numbers of local and distant slips. In [81](../81-excursions/) every new directed launch left −3. A constant answer could match that test. Here we require a forecast from the **initial velocity alone**, across several transitions. The forecast never sees a dip, zero, intermediate field or final state.

## A reduced model

On the length 256 ring write u = R exp(iθ) and evolve

```text
u_tt + γ u_t = u_xx + (1 − |u|²)u,
u(x,0) = 1,   u_t(x,0) = i s(x).
```

The angular momentum density ℓ = R² θ_t satisfies

```text
ℓ_t + γℓ = ∂ₓ(R² θₓ).
```

Temporarily neglect the spatial flux. Then ℓ = s exp(−γt). Also neglect radial inertia, radial friction and all spatial derivatives in the amplitude equation. A locally circular motion at angular speed Ω balances R² = 1 + Ω². Thus Ω + Ω³ = ℓ has a unique real solution. With Ω₀ solving that cubic at ℓ = s, the total angle predicted for the independent rotor is

```text
Θ(s) = ∫₀^∞ Ω(t) dt = G(s)/γ,
G(s) = 3Ω₀ − 2 atan(Ω₀).
```

This follows by substituting dℓ = (1 + 3Ω²)dΩ into Ω dℓ/ℓ, with the sign extended by oddness. The actual initial radius is one, so the circular balance is already approximate at launch. Large gradients, radial oscillations and zeros all violate assumptions of this reduction.

If Θ stayed a continuous real phase on the ring its net winding would remain zero. We need an additional hypothesis about where twist is shed. A static uniform twist R exp(ikx) obeys R² = 1 − k² on the nonzero branch. Its spatial current k(1 − k²) is extremal at |k| = κ = 1/√3. **Assume** the field discards the excess gradient beyond this scale. Define

```text
F = Θₓ
predicted signed change density = (clip(F, −κ, κ) − F)/(2π).
```

Integrate around the ring and round to the nearest integer. Also integrate only outside |x| ≤ 12 and round independently for a remote prediction. Neither clipping nor rounding follows from the current maximum. Local and remote rounding need not add to global rounding. The model makes no claim about the unsigned number of slips.

## Forecasts frozen before new trajectories

* **Rotor** uses the formula above directly. **Linear** instead freezes R = 1, giving Θ = s/γ, with the same gradient clipping. **Contrast** uses −(max s − min s)/(2πγ) with no clipping, as if the full velocity jump above one sharp edge were shed. Reverse the contrast sign for reflections.
* **Blend** is the main candidate. It allows incomplete radial adjustment by replacing G(s) by (1−λ)G(s)+λs. Smooth the resulting angle periodically with a Gaussian of standard deviation c/γ before taking the gradient. This phenomenological smoothing allows some redistribution over a fraction of the damping time. Fit only λ = 0, 0.2, …, 1 and c = 0, 0.1, …, 0.8. Minimize mean absolute error of **unrounded** predictions on the 24 old main cases of 72 at h = 0.125. Break ties by smaller λ, then smaller c. These data helped design the formula. No new outcome can change the fit.
* **Nearest** copies 72's closest strength at the closest damping, with ties going to smaller strength and larger damping. **Interpolate** uses piecewise linear interpolation between the same old strengths and then between the two old damping values in 1/γ. **Zero** and **Three** predict 0 and −3. Reverse all these predictions under reflection.
* Use a separate periodic mesh of spacing 1/64, shift 0.375 mesh units and differences between adjacent values for all forecasts. Apply Gaussian smoothing by the exact Fourier multiplier exp(−k²(c/γ)²/2) on that mesh. Recompute the mechanistic models at spacing 1/32 with the same fit as a numerical control. Round halfway cases away from zero.

## Unseen shapes and matched inputs

Use the sampling coordinates of 72, x in [−32,224). Each ramp is 0 before its left endpoint and 1 after its right endpoint. Between them let t run from 0 to 1 and use

```text
Q(t) = 6t⁵ − 15t⁴ + 10t³
H(t) = 35t⁴ − 84t⁵ + 70t⁶ − 20t⁷
C(t) = t − sin(2πt)/(2π)
U(t) = Q(t²)
D(t) = 1 − Q((1−t)²).
```

In the table, each function has arguments (center, full width). Subtract the return column from the rise column, subtract the spatial mean, and scale to the root mean square of the centered reference times strength A. The reference is Q(0,4) − Q(138,144) as in 72. Match on each mesh separately. For reflections set x to −x modulo the circumference before evaluating the profile and match to the same reference RMS.

| Family | Rise | Return |
| --- | --- | --- |
| cosine | C(0,5) | C(140,156) |
| skew | U(0,7) | D(130,128) |
| wide | H(0,18) | C(129,170) |
| split | 0.55 H(−7,4) + 0.45 H(7,4) | H(128,136) |
| short | C(0,5) | C(120,34) |
| remote | H(0,5) | 0.45 H(100,12) + 0.55 H(154,24) |

All starts have zero winding, zero mean s and equal energy at the same A and mesh. The new shapes and the selected strengths are absent from the training set. The short and remote returns deliberately challenge the assumption that changes concentrate near x = 0.

Use γ = 0.08, 0.12 and 0.16 and these 16 strengths in each family,

```text
0.85  1.10  1.45  1.70  1.95  2.15  2.55  2.85
3.25  3.95  4.55  5.15  5.95  6.85  7.65  8.25
```

Run all 288 settings with the unchanged [72 solver](../72-slips/ring.cpp) through time 640, h = 0.125 and 0.0625, d = 0.4h. At 1.70, 2.85, 4.55 and 6.85 add h = 0.03125 with d = 0.4h and h = 0.125 with d = 0.025. At 4.55 also reflect every family at each damping on both main meshes. Total 756 trajectories. Produce all forecasts before evolving the first one.

## Measurements and falsification

* W is the final signed spatial winding. Reconcile it with signed crossings of **all** adjacent space–time patches, both triangulations as in 72. Class a bond as local only when both endpoints are inside |x| ≤ 12. Keep remote crossings and all differences in unsigned totals. Flag any edge or diagonal within 10⁻⁸ of zero. Compare cumulative changes to every stored winding reading in the solver. Save the detected patches. Verify the final winding again from 128 equally spaced vertices. For each retained arc save the minimum scalar product of its first field vector with every vertex through the next retained endpoint. A positive minimum puts the whole interpolated arc in one open half-plane and justifies using the shorter endpoint phase difference. Require these minima above 10⁻⁸.
* A resolved late result also requires no slips after 120, minimum late chord magnitude at least 0.7, maximum absolute charge and half-step energy accounting errors below 10⁻⁶. Keep failures in every primary denominator. A primary hit requires a resolved exact signed match on **both** main grids. Report absolute error on each grid and the distinct retained counts by family. Also report every change of verdict on the finer and shorter-step controls and every failed sign reversal.
* For each of the 18 family and damping combinations define the first sampled strength with −W ≥ k, k = 1, 2, 3. Its bracket runs from the preceding strength to that sample. Keep left and right censoring explicit. Do not assume monotonicity. Report any downward step in −W. A successful transition forecast requires the same finite, two-sided bracket on both grids and in the forecast. An unresolved earlier sample spoils that transition test.
* Require Blend to reach at least 216 of 288 exact matches and 36 of 54 transition brackets, to beat both history-based baselines by at least 15 exact matches, and to exhibit at least three distinct resolved common windings in each family across strengths and damping. Report failures of each condition separately. Score every competing model on the identical rows. Reusing a training damping or reflecting a launch is a control, not independent support for generalization.
* Separately require at least 75% exact remote **net** predictions, both overall and among settings with a nonzero remote net on either main grid. If that subset is empty there is no remote evidence. Report local and remote cancellations even where W alone is predicted correctly. A final match cannot by itself confirm a mechanism.

These deterministic tests examine a finite grid of launch shapes. Success would support a useful approximation within that grid. No result here can establish a universal selection law or special treatment of prime counts.
