# A coupling that depends on the length of the calculation

Experimental · [Sharp gain](EDGE_GAIN.md) · [Optimum](front_tuning.py) · [Independent search](tuning_grid.py) · [One more reading](FULL_FRONT.md)

**A known change in coupling can turn exponential error amplification into growth like the square root of the number of inputs.** For eight real areas, the best gain from the final eight jumps is about 3.659. The earlier coupling gave about 17.22 million. Both numbers concern the ideal one-sided jump, with unit carrier height and Euclidean noise on the recorded velocities.

## What fixes the setting?

Write δ=ε/4. We are free to set it for a given chain. Under the [same signed area convention](EDGE_GAIN.md), minimize K=1/(δ cos δ sin(δ)^(L−1)) over 0<δ<π/2. The derivative of log K is

    tan δ − (L−1) cot δ − 1/δ.

It is strictly increasing from negative to positive infinity. Its unique zero gives the optimum. The two costs have different sources. A small sine hides the last factors. A small cosine makes the first area hard to infer from the radius when the initial velocity component is omitted.

| Inputs L | Best δ, approximately | Best gain |
|---:|---:|---:|
| 8 | 1.25624 | 3.659 |
| 32 | 1.40388 | 6.616 |
| 128 | 1.48488 | 12.55 |
| 1,024 | 1.53986 | 34.26 |

At the optimum tan² δ=L−1+tan δ/δ. Since the optimum increases with L and stays bounded away from zero, tan δ/√L tends to one. Thus (π/2−δ)√L tends to one. Using log cos t=−t²/2+O(t⁴) at zero gives

    K_best / √L → 2√e/π ≈ 1.0496.

More generally take any fixed positive c and δ=π/2−c/√L for large L. Then K/√L tends to 2 exp(c²/2)/(π c), minimized at c=1. The specific constant follows from optimizing this angle convention, fixed energy of the incident jump and the selected observations. It is not a measured universal constant. With an envelope |M|≤A and a target product of M/A, the angle to optimize is δA.

## Setting drift and ignorance are different

Known errors of a quarter of 1/√L in the setting cost less than 12% extra gain in the tested lengths 2,8,32,128,512. An independent uniform grid of 19,999 angles locates the same minima within one mesh step.

When the actual gain is unknown, every component sees only δMᵢ. At setting δ/(1+t) and all areas one, the full vector is identical to that at δ and all areas 1/(1+t). The two products differ by 1−(1+t)^(−L). These are limiting values. For strictly smooth preparations take both lists scaled down by the same factor just below one. Equality remains exact and the difference approaches this bound. Any reader of the vector alone must lose at least half the gap on one of the two runs.

For t=0.001 the limiting difference is 0.00796 at length eight and 0.120 at 128. A separate calibration or reference may be decisive. The large change in gain also requires a different physical coupling. The trace proof holds at every fixed finite coupling, but earlier weak-coupling estimates for ordinary smooth windows do not transfer. No finite bandwidth, actuator feasibility or total energy advantage is inferred.
