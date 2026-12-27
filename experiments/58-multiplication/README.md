# 58 · Do two and three turns make six?

**The sixth harmonic appeared. The field kept two turns.** Exchanging the strengths of the two input waves changed the winding to three. Both launches had the same sum and product. Across all 48 two-wave nonlinear runs the winding stayed at the stronger input's value at every recorded step through time 75.

## Three different operations

On a circle write the wave with m turns as fₘ(z) = zᵐ, with z = exp(iθ). Multiplication of the **values** fₘ(z) fₙ(z) gives m + n turns. Composition fₘ(fₙ(z)) gives mn. Here we launch a **sum** of waves and let the equation from [26](../26-harmonics/) determine which new frequencies appear.

```text
uₜₜ + uₜ = uₛₛ + u − |u|²u      s = 24θ
u(0) = A [exp(imθ) + ½ exp(inθ + iδ)]
uₜ(0) = 0.75 i u(0)
```

Initially we can factor out A exp(imθ). The remaining factor stays on a circle of radius ½ about 1 and cannot wrap around zero. This gives m turns. A subsequent change in winding would require a zero somewhere on the ring. A small Fourier component with six oscillations can coexist with this initial count.

## Predicting the sixth harmonic

The cubic term multiplies two waves by the complex conjugate of a third. Their frequencies combine as a + b − c. Starting from m and n, this only generates frequencies of the form k = m + j(n − m) with integer j. Each such term picks up the phase exp(ijδ).

A contribution of order A²ᵖ⁻¹ contains p input factors and p − 1 conjugated factors. The excess j of n factors over their conjugates can range from 1 − p to p. Thus the first allowed power is |2j − 1|. That rule permits a contribution. Whether its coefficient is large enough to measure depends on the dynamics.

For (2,3), reaching 6 takes j = 4, so the earliest power is seven. For the [reserved prediction](PLAN.md) with (2,4), the same frequency comes directly from 4 + 4 − 2 at third order. At A = 0.10 and time 2, the first pair gave a sixth harmonic of about 7.0 × 10⁻⁸. The second gave 0.00104.

| Inputs, stronger first | Whole-ring turns | Sum frequency | Predicted power | Measured power | Product frequency | Predicted power | Measured power |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2, 3 | 2 | 5 | 5 | 4.95 | 6 | 7 | 6.93–6.94 |
| 3, 2 | 3 | 5 | 5 | 4.96 | 6 | 7 | 6.94 |
| 2, 5 | 2 | 7 | Forbidden | — | 10 | Forbidden | — |
| 2, 4 | 2 | 6 | 3 | 2.96 | 8 | 5 | 4.95 |

We fitted log amplitude against log A at time 2 for A = 0.025, 0.05 and 0.10. Entries show the range across both grids and phases rounded to two decimals. The nearest new frequencies 2m − n and 2n − m gave powers from 2.96 to 2.97. Changing δ from 0 to π/5 changed every allowed target by the predicted complex factor to within 0.000002. This phase check follows from the symmetry of the initialization. Both grids permit the corresponding angular translation by an integer number of sites.

## Checks and limits

All spectral tests in the [plan](PLAN.md) passed. The forbidden coefficients were below 3 × 10⁻¹⁷ at time 2. Removing the cubic term kept all tested unlaunched frequencies below 7 × 10⁻¹⁷ at that time. Both grids recovered five and six turns when we launched those waves alone.

We tested 480 and 960 sites with time steps 1/8 and 1/16. In the nonlinear pairs every straight edge joining neighboring complex field values stayed more than 0.012 from zero at the sampled times. The largest phase step was below 0.054 radians. Neither proposed arithmetic rule for the whole field passed even one pair at the two late times 60 and 75. These results concern one preparation at two resolutions. They cannot exclude a zero between steps or predict other choices of initial data.

Run `python run.py 58` to regenerate [history.csv](history.csv) and [terms.csv](terms.csv). The [driver](multiplication.py) measures winding by summing phase steps. The [check](check.py) independently replays all 60 runs with staggered velocities, counts crossings of the positive real axis and compares direct Fourier sums with the saved coefficients.
