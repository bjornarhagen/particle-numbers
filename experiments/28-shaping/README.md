# 28 · How much of a push makes the cloud expand?

**A simple phase proportional to radius squared gave almost the strongest possible push toward expansion.** Its predicted efficiency was 98.6–98.9% across our grids. With the same added energy the original pattern gave 49.3–50.5%. These percentages measure the squared response of one slow mode relative to the optimum in the linear approximation. They do not measure the fraction of total energy carried away.

We took a compact cloud just above the charge minimum of [23](../23-cube/). At each size we gave every pattern the same extra energy. The size is the amplitude we would have used for the standard phase, divided by the [predicted threshold](../22-impulse/). So size 0.85 costs about 72% of the reference threshold energy.

| Spatial phase | Efficiency on the main grid | Size 0.68 | 0.74 | 0.85 | 1.05 |
| --- | ---: | --- | --- | --- | --- |
| Standard, r²/(100 + r²) | 50.53% | — | — | Return | Expand |
| Quadratic, proportional to r² | 98.86% | Return | Expand | Expand | Expand |
| Optimal at the minimum | 100% | Return | Expand | Expand | Expand |
| Standard with the slow response removed | 0 | — | — | No entry | No entry |
| Uneven part alone | 0 | — | — | No entry | No entry |
| Equal mixture of standard and uneven | 25.27% | — | — | Return | Return |

Both signs gave these results in all six settings. We used charge offsets 1/16, 1/64 and 1/256 on the main grid and 1/64 on the three alternative grids of [24](../24-release/). A dash marks an untested size. Return and expansion describe the first excursion in 24. The center and the charge inside radius 12 agreed in all 192 trials. In 48 of those trials neither reading reached the entry level by scaled time 18. The remaining 144 agreed with the projected threshold test below. There are repeated and symmetry-related cases here, so counting them as independent statistical trials would overstate the evidence.

The uneven component in 24 added energy while keeping the radial part fixed. Here, diverting half of the available energy into that component reduced the initial push toward expansion. Compare the [long radial runs](../32-after/) and [open 3D runs](../34-open/) for what happens next.

## Predicting the best phase

Let V be the positive v amplitude at the minimum, and b the part of ∂V/∂w perpendicular to V. Write L for the stationary phase operator from 23. It obeys LV = 0. For a phase pattern f define

```text
p = V f
A = ⟨p, Lp⟩ = h Σ Vᵢ Vⱼ (fᵢ − fⱼ)²
Lζ = b,  ⟨V, ζ⟩ = 0
overlap = ⟨b, p⟩ / √(A ⟨b, ζ⟩).
```

Each neighboring pair counts once. Expanding the squares and using LV = 0 gives the bond sum. This makes L nonnegative, with only the global phase undetermined on the connected interior. The projected velocity in 22 is proportional to ⟨b,p⟩. Since this equals ⟨ζ,Lp⟩, Cauchy–Schwarz bounds the squared overlap by 1. Equality holds for f proportional to ζ/V up to a constant. Subtracting the corresponding projection from the standard phase cancels this leading response. The uneven pattern in 24 has zero overlap by symmetry.

Normalize the first four patterns to the same A at the minimum. The uneven component uses its normalization at launch as in 24. For the mixture, the recorded overlap is the projection in units of the standard pattern's cost. Its uneven part cancels by symmetry. Dividing by √2 reduces the projection by that factor. The 25.27% efficiency is the limit of the equal-cost mixture as the two shapes meet. At finite offsets we equalize the costs on the compact shape, so they can differ slightly at the minimum.

On the actual compact state with amplitude W, adjust the phase magnitude k until its exact extra energy

```text
2h Σ Wᵢ Wⱼ sin²(k(fᵢ − fⱼ)/2)
```

matches the standard target. Divide k by the predicted standard threshold and multiply by the ratio of the pattern's overlap to the standard overlap. The magnitude of this number predicts expansion above 1. It uses the linear projection at the minimum even at a finite displacement. The largest ratio among returning cases was 0.9985 and the smallest among expanding cases was 1.0447. This samples the transition without locating its exact position.

Run `python run.py 28` for [axis profiles](phases.csv), [launches](trials.csv) and [tracks](tracks.csv). The axis profiles have the central phase subtracted. `python verify.py` checks the common energy, charge, projections and both excursions.
