# 18 · What is moving inside the isolated peaks?

**The smaller peaks approach the shape and internal phase of a traveling, steadily rotating sphere.** The two that looked least certain from their energy both retained a core for 8,000 time units. They traveled about 1,567 and 1,611 units from their starting positions.

We repeated [15](../15-escape/), tracking the peaks in moving boxes from time 40. We compared their fields with the compact solutions of [16](../16-profiles/). Three quantities enter the prediction directly from each snapshot. We use its total charge to select the profile, its centroid to place it and its momentum divided by energy to predict its velocity. We adjust one constant angle to match the current stage of rotation.

## A phase pattern predicted from motion

At a fixed time a traveling sphere has a phase difference between front and back. Its amplitude is also compressed along the direction of motion. Write b = P/E, γ = 1/√(1 − |b|²), and let x be displacement from the |v|⁴ centroid. A continuum Lorentz transformation gives the following snapshot from the radial functions F and V and rest frequency ω,

```text
ρ² = |x|² + γ² (b · x)²
u  = F(ρ)
v  = V(ρ) exp(iα − iγω b · x).
```

Compute the square root of summed squared differences divided by summed squared measured amplitude, inside radius 12. Minimize the complex v error over the single constant angle α. Repeat with the same amplitude but a spatially constant phase. The table gives the range across all eight smaller copies on the main grid.

| Comparison with v | Time 40 | Time 1,040 |
| --- | ---: | ---: |
| Predicted shape and phase | 34.5–42.2% | 3.24–5.23% |
| Predicted shape and constant phase | 61.3–71.7% | 53.8–63.8% |

At 1,040 the amplitude alone agreed within 3.4%. The error for the other field, u, was 5.6–16.1% relative to its deviation from vacuum. For the two larger copies, the complex v errors were 13.5% and 14.3%. The moving sphere approximation works better for the smaller peaks. As a separate check we compared b with the displacement between times 840 and 1,040 divided by 200. The velocity difference had magnitude below 0.0021 for each smaller peak.

## Does motion change the energy test?

Yes. All eight smaller copies still had E/Q above 1 at time 1,040. A moving free wave needs enough energy to carry both Q and P. In six of the eight snapshots the measured energy fell below that stronger threshold.

Use the centered time derivative for charge Q, energy E and momentum P. Sum over the entire box. For fields a with velocity vₜ (all four real components here), use Pᵢ = −⟨vₜ, Dᵢa⟩ where Dᵢ is a centered spatial difference with mirrored edge values. Let J rotate the second field's two components by a quarter turn and set the first field to zero. Then Q = ⟨vₜ, Ja⟩. Write G² for the volume-weighted squared gradient from all nearest-neighbor bonds. Cauchy–Schwarz gives the free-wave test

```text
Q² + |P|² ≤ ‖vₜ‖² (‖Ja‖² + Σᵢ ‖Dᵢa‖²)
           ≤ ‖vₜ‖² (‖Ja‖² + G²)
           ≤ E_free²,
E_free = (‖vₜ‖² + ‖Ja‖² + G²)/2.
```

Each centered spatial difference averages its two adjacent bond slopes, with a zero outside slope at the wall. This proves the second inequality. Define M = √(E² − |P|²) using the measured **interacting** energy. If M/Q < 1 here, a free field carrying these same totals would need more energy. The remaining interaction energy and the motion of the box matter. The absorber, the shifts and discrete evolution can change these totals. The inequality describes one snapshot and cannot guarantee survival.

## Two borderline cases

For sensitivity we also use the four-neighbor derivative with weights (1, −8, 0, 8, −1)/(12h) to compute P₄ and M₄. The inequality above uses the nearest neighbors. The choice changes which side of 1 disturbance 6 sits on at time 1,040.

| Disturbance | Time | Q inside radius 12 | M/Q | M₄/Q |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 1,040 | 87.95 | 1.00010 | 0.99978 |
| 6 | 8,040 | 87.98 | 0.99832 | 0.99801 |
| 7 | 1,040 | 78.85 | 1.00407 | 1.00375 |
| 7 | 8,040 | 79.38 | 1.00247 | 1.00214 |

For disturbance 7, from time 4,040 through 8,040 the sampled charge inside radius 12 ranged from 79.38 to 79.56. The whole box still lost some charge. At 4,040 the interior held 79.42 in the main run, 79.10 with the wider box and 79.65 with half the time step. The higher energy permits dispersal. We saw no such event.

We also repeated disturbance 1 on finer grids. At time 2,040 the complex v error was 4.25% with spacing 0.75 and step 0.25, 3.88% with spacing 0.5 and step 0.2, and 2.86% with spacing 0.375 and step 0.125. On the finest grid a constant phase still gave 59.1% error. The comparison stayed close across these runs. Changing only the time step on the original spatial grid to 0.125 gave 4.74% error, so these figures do not establish a convergence rate.

## Reproduction

Run `python run.py 18`. This calculation is expensive. `WORKERS=1` limits concurrent releases. `MOTION_GRIDS=base`, `fine` or `late` selects one group for a partial run. The fine group uses spacings 0.5 and 0.375. The late group contains all runs of disturbances 6 and 7. The remaining runs form the base group. The complete reference tables use all three. We repeated the first 12 coarse cases and checked the overlap before combining the results in case order.

* [motion.csv](motion.csv) records the adjacent-layer charge `q` from 15, the centered charge `centered`, energy, both momenta and the corresponding ratios. The two charge measures can differ where friction acts. Inside radius 12 we retain the convention of 15. We accumulate its auxiliary half-step energy by rows to reduce rounding error on larger grids.
* [profiles.csv](profiles.csv) uses the continuum time convention at radial spacing 0.125 and radius 128. `rest_over_q` is the steady energy per charge. `ratio_m` divides measured M by predicted rest energy. `coherence` is the absolute normalized complex overlap in the comparison sphere. These are comparisons to a continuum transformation on sampled data. A finite grid can change the steady shape and phase speed.

Run `python verify.py` to check the ratios, repeat the eight stationary solves, compare the drift with P/E and match the 194 shared readings with experiment 15.
