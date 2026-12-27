# 258 · Two instruments see opposite changes

As the crossing time increases, the high-frequency variation **shrinks in absolute terms and grows relative to the common cost**. This local result holds at the [156 reference wave](../156-persist/) along the [232 family](../232-subsequences/). It matters when just one calibration constant is unknown.

At ordinary frequencies n the limiting cost is approximately L_g + a cot(πnλ)/n, with λ=T/(4π). Here a describes the size of the oscillation after its frequency and phase factors have been taken out. The derivative of a alone cannot determine whether an individual reading increases, because its phase also moves.

| Unknown calibration | Comparison that removes it | Leading coefficient | Logarithmic derivative in λ |
|---|---|---|---:|
| Additive offset | Differences | a | −10.78020 to −10.74277 |
| Positive gain | Ratios, or differences of logs | a/L_g | 13.62879 to 13.65831 |

The sign change occurs because L_g decreases faster than a in relative terms. Subtracting its logarithmic derivative adds roughly 24.4. The [independent test](controls.csv) using the slope in [251](../251-gramrate/) agrees. Treating L_g as constant gives the wrong sign for the absolute amplitude trend.

## What needed another calculation

[250](../250-rayrates/) accounted for the way the whole incoming path moves. Three of its integrands vanish exactly at the crossing. Here we differentiate three further integrals. Two of their integrands **do not vanish** there. The moving upper limits contribute about +2.43037 to the derivative of Δ with respect to the first sine coefficient c. In terms of the two reported logarithmic derivatives in λ, this changes each by about −2.09813. We obtained this change both by removing the terms and by simplifying them independently.

The other new term is the derivative of the inner product between two responses to velocity changes. The separate contributions are near −275.8 and +223.0, leaving a total between −52.856 and −52.664. The [bounds](bounds.csv) account for both sources of error even though their nominal values partly cancel.

## Scope and replay

Both implementations verified [780 cumulative integral bounds](rays.csv) and recomputed inner products from the 79 trace pieces in 251. All forecasts passed. The [plan](PLAN.md) gives the derivative formulas, controls and earlier proof requirements. Stored binary endpoints use units of 2⁻⁸⁰. Use `python run.py 258` and `python -B experiments/258-amplitude/check.py --details` with those inputs available.

The signs and rates refer to the mathematical limits taken at fixed harmonic before comparing frequencies. The next question is whether they suffice to distinguish crossing times from four consecutive costs when a calibration constant is unknown.
