# 58 · Does the interaction of two ring waves multiply their turns?

We set these tests before generating new trajectories. On a mathematical circle, pointwise multiplication of two pure waves adds their windings. Feeding one circle map into another multiplies their windings. Neither operation describes the evolution law by itself. Here we **add the two fields** and let the existing cubic interaction act.

Use the planar ring of [26](../26-harmonics/), with circumference 48π, damping 1 and initial velocity 0.75 i u. Launch

```text
u = A [exp(imθ) + 0.5 exp(i nθ + iδ)].
```

Compare (m,n) = (2,3) with the reversed strengths (3,2) and the symmetry control (2,5). Reserve (2,4) for a prediction using the same rules and tolerances. Keep A = 0.025, 0.05, 0.10, phase δ = 0 or π/5, sites 480 and 960, with time steps 1/8 and 1/16 respectively. Add linear runs for every pair at A = 0.10, δ = 0 and pure five- and six-turn nonlinear controls at A = 0.10, all on both grids.

## What would count as multiplication?

1. Test a claim about the entire field. A reliable product rule would give winding mn at **both** times 60 and 75 for all pairs, phases, sizes and grids. Test m + n separately. Our competing prediction is that the initially stronger m keeps the winding throughout. Check every step, including closure. Flag an unresolved reading if any interpolated edge approaches zero within 10⁻⁶ or any step reaches π/2. A gap prevents a conclusion about uninterrupted winding. The pure controls must recover their supplied counts.
2. Test a claim about individual Fourier components at time 2. Let k = m + j(n − m). Cubic mixing preserves this family. For integer j the earliest allowed power of A is |2j − 1|. For (2,3), predict fifth and seventh powers at k = 5 and 6. For the held-out (2,4), predict third and fifth powers at 6 and 8. The same frequency 6 is the product in the first test and the sum in the second. For (2,5), both target frequencies 7 and 10 are forbidden. Include the nearest generated neighbors j = −1 and 2 as lower-order controls.
3. For allowed targets with predicted powers through seven require amplitudes above 10⁻¹⁴ on every run at time 2. Fit log amplitude against log A on each grid and phase without imposing a power. Require agreement within 0.25 of the prediction and a relative complex phase response within 1% of exp(i j δ) on changing δ. Keep weaker or higher-order cases visible. Require forbidden harmonics in the symmetry control and all unlaunched terms in the linear controls below 10⁻¹² at that time. Keep failures visible.

A nonzero sixth Fourier coefficient alone cannot establish six turns around the ring. These comparisons apply to this equation, the chosen preparation and a finite observation interval.
