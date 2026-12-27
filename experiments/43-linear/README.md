# 43 · Do the two clocks cross?

**The direct calculation stays below 2π on all four grids.** For the closest pair, one breathing period spans 6.28260–6.28262 exponential growth times. The earlier [measurements in time](../31-clocks/) scatter around this trend at the two smallest offsets. The last digits of those measurements cannot settle which side of 2π the linear rates occupy.

Here we solve the small-vibration and small-growth problems on the stationary cube. The full evolutions of 31 measured a finite perturbation and include other modes. This second test avoids subtracting the motion of almost identical launches.

## How quickly do the clocks agree?

The charge is Q★ + δ with δ = 4⁻ʲ. The main grid has spacing 1, time step 0.4 and half-width 40. Write σ for the compact oscillation frequency and λ for the diffuse growth rate. One period corresponds to 2πλ/σ growth times.

| j | Timed in 31 | Linear equations here | (1 − λ/σ)/√δ |
| ---: | ---: | ---: | ---: |
| 4 | 6.13029 | 6.13695 | 0.37238 |
| 6 | 6.24676 | 6.24630 | 0.37567 |
| 8 | 6.27378 | 6.27394 | 0.37650 |
| 10 | 6.28073 | 6.28087 | 0.37674 |
| 11 | 6.28449 | 6.28203 | 0.37687 |
| 12 | 6.28142 | 6.28261 | 0.37766 |

For all 21 pairs the leading rate B δ^(1/4) of [20](../20-fold/) lies between λ and σ. The last column varies little. Dividing the charge offset by four roughly halves the discrepancy between the clocks. A square-root correction is consistent with a smooth dependence on branch position, since the two steady shapes differ by order √δ.

At j = 10 the last column ranges from 0.36969 to 0.37674 across grids. A number close to 3/8 on one grid is insufficient to identify an exact constant. At j = 12 even the displayed correction is sensitive to the small charge mismatch and linear solver tolerances. We have not established a continuum coefficient or proved a bound for all offsets.

## One calculation for growth and oscillation

Write d for the time step, θ for the steady rotation per step, Ω = sin θ/d and c = cos θ. Use the [even octant and weighted inner product](../23-cube/) of the three-dimensional cube. Let H be the two-component stationary amplitude matrix, L the phase matrix, F and V the two steady profiles and g = 4.5. The discrete Laplacian is Δ.

```text
L = −Δ + 1 − g(1−F²) + 16V² − w²
H = [ −Δ + 3F² + gV² − 1     2gFV     ]
    [         2gFV             L + 32V² ]

x =  [2 sinh(λd/2)/d]²    for growth
x = −[2 sin(σd/2)/d]²     for oscillation
```

As in [17](../17-radial/) and [37](../37-spectrum/), eliminate the imaginary part of the rotating field. The new term acts only on the second amplitude Y. The resulting matrix is H + diag(x,cx), with

```text
4 Ω² x (1 + d²x/4) (L + cx)⁻¹
```

added to the second diagonal block. V is a zero mode of L. Handle that direction analytically so the solve stays regular near x = 0. If P projects onto V, this term acts on P as 4 Ω² (1 + d²x/4) P / c. On the remaining directions keep the phase variable in a three-component system. Lift its unused V direction by adding (1 − w²) P.

Solve the system **without** the amplitude projection term, with source (0,V), to obtain (X,Y). Putting the missing term back gives a homogeneous solution when

```text
1 + 4 Ω² (1 + d²x/4) ⟨V,Y⟩ / (c ⟨V,V⟩) = 0.
```

The omitted term adds a multiple of V to the source V. The displayed scalar is their combined coefficient, provided the reduced system is invertible. At x = 0, Y is the derivative of V with respect to w divided by 2w. The scalar then reduces to Q′(w)/(Ω′(w) ⟨V,V⟩), so it vanishes precisely at the charge turning point.

Use secant iteration from zero and the signed square of the leading rate. The starting estimate uses no timed periods. We refine both steady shapes with an extra Newton step and match each charge to within 3 × 10⁻¹³. We follow the nearby root in the even symmetry sector. This procedure does not count other roots or rule out instabilities in different symmetry sectors.

## Checks

Run `python run.py 43` to regenerate the [42 modes](modes.csv) and [21 comparisons](pairs.csv). The solver restores the phase component and tests two independent quadratures against the original linearized time update. The largest absolute discrepancy in acceleration was below 3 × 10⁻¹⁰ in the chosen normalization.

`python verify.py` compares the projection trick with a full matrix inverse on a small test cube, brackets both closest main-grid roots using fresh solutions and checks each reported comparison against its individual rates. The three control grids halve d, extend the half-width to 56, or change the spacing to 0.75 and d to 0.3. They use j = 6, 8, 10 and 12.
