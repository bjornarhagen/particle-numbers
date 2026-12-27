# 251 · The derivative test for three calibrated costs

The calculation and independent replay place σ between **−3.03672 and −3.03572**. This clears the sufficient threshold −2.6 in [249](../249-calibrated/) by more than .435.

Together these results give a minimum of **three consecutive calibrated readings** to determine the reference crossing time T in the [232 launch family](../232-subsequences/PLAN.md#background-and-claims), for all sufficiently high starting frequencies on a sufficiently small interval around the original launch. Two can agree at different times. If each reading has error at most ε in original cost units, the largest possible uncertainty in T is bounded above and below by positive constants times ε for sufficiently small positive ε. We have no explicit starting frequency, neighborhood width or error constant.

These readings are idealized. At a fixed frequency n they represent the limiting cost of producing winding below −2 with most of a small velocity perturbation confined to that harmonic. The limit in [226](../226-restricted/) is taken before comparing frequencies. The observer knows the instrument scale and offset, frequency labels and reference family. The [249 convention](../249-calibrated/PLAN.md#data-and-claims) allows an arbitrary value or erasure at a zero of the response denominator. The result gives no method to measure these optima on a physical instrument.

## Why the slope matters

Away from the exceptional phases, the n-th reading is close to a common value L_g plus an oscillation with leading term a cot(π n λ)/n, where λ=T/(4π). The number σ measures the derivative of L_g in λ divided by a. A large enough downward slope prevents two times with different phases from fitting the same three readings. [249](../249-calibrated/PLAN.md#why-three-calibrated-costs-should-work) rules out all possible phase coincidences under that condition. Its numerical pilot had no error bounds.

| Quantity | Bounds rounded outward |
|---|---:|
| Common value L_g | .33121295 to .33121406 |
| Amplitude a | 2.662258 to 2.662302 |
| Slope ratio σ | −3.03672 to −3.03572 |

## What changes the slope

[250](../250-rayrates/) tracked the time and the incoming ray as the first sine amplitude changed. The ordinary cost also depends on the norm of a linear response H=I−G B to general velocity changes. To differentiate that norm we moved the triangular domain of dependence back to fixed coordinates. Then we differentiated three backward wave equations with their boundary conditions. The dot below denotes a derivative in the first sine amplitude.

* Removing −Ġ B from Ḣ gives σ between +.9713 and +.9724. **It reverses the answer's sign.** The independent expression for this change, −π Ġ/(Ṫ Δ), agrees. Using a constant G would miss how the two responses combine.
* The physical squared norm is ρ times its value in the fixed coordinates, with ρ=T/D₀ for a fixed nearby time D₀. Omitting only its logarithmic contribution ρ̇/(2ρ) shifts σ upward by .16048 to .16050. The effect persists even when ρ is extremely close to one at the launch.
* Removing the derivative of the wave coefficient times the original solution changes the first mixed Taylor coefficient for X by more than .00024 in one component. Keeping the corner value fixed would also discard a boundary derivative larger than .16. These controls test the equation and its data separately from the final slope formula.

All [forecast checks](controls.csv) passed in both implementations. The altered formulas above are deliberate errors. The [proof](PLAN.md) bounds the derivative of the signed residual identity before taking absolute values. Across cell edges the fields and their **parameter derivatives** are continuous. Their normal derivatives need not match.

## Replay

The [3,160 cell records](panels.csv) cover the triangle. The [79 trace pieces](traces.csv) give six degree-16 polynomials per piece. The [bounds](bounds.csv) use integer endpoints scaled by 2⁸⁰. Both implementations rely on the earlier field certificates and use the respective local polynomial transformations from [221](../221-adjoint/). The checker rebuilds the triangle, including boundary terms, mixed recurrences, tail allowances and trace integrals. With the prerequisite data in place, use `python run.py 251` and `python -B experiments/251-gramrate/check.py --details`.
