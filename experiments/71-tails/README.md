# 71 · Can overlapping tails explain the current?

**Four of five new settings passed on both grids.** Simply adding two stationary rotating profiles predicted the direction, size and timing of much of the current in the full equations. The closest pair defeated the prediction. Its first peak looked convincing, but the rest of the curve did not follow.

In [65](../65-coupling/) changing the initial direction of one field reversed the current between two nearby clouds. Its first large excursion occurred near half a turn of their relative phase. Those runs motivated the [plan](PLAN.md). The new tests used no breathing push. They changed the phase, separation or rotation rate.

## A prediction without fitting a curve

The outer parts of the clouds overlap even while the bright centers are far apart. Approximate the complex field at each point by the sum of two static profiles from [16](../16-profiles/) rotating at their own rates. Let a and c be the left profile's values on the two grid cells straddling the midplane, in left-to-right order. Let b and e be the right profile's values there. Write the time step as d and the spacing as h.

```text
Ωᵢ = 2 asin(wᵢ d/2)/d
ψ  = (Ω₁ − Ω₂)t − δ
v_left  = a exp(i Ω₁t) + b exp(i Ω₂t + iδ)
v_right = c exp(i Ω₁t) + e exp(i Ω₂t + iδ)
Im(conj(v_right) v_left) = (ae − bc) sin ψ
```

Multiply the last line by the cell volume divided by h² and sum over radius. This gives the predicted charge current. Positive means flow to the right. We used the corresponding bond energy current from [65](../65-coupling/flux.cpp). The [plan](PLAN.md) gives its coefficient. We integrated both over solver steps with no fitted amplitude, timing or phase.

At δ = 0 the current starts at zero. The first maximum in **accumulated** transfer comes after half a relative turn. At δ = +π/2 the current starts negative and the first minimum in accumulated transfer comes after a quarter of a turn. Changing to −π/2 reverses the prediction.

## What happened in the coupled fields?

The left profile always has w₁ = 0.984. Separation is the full distance between centers. The table uses the finer grid. For each launch we subtracted the corresponding two single-cloud currents. The peak is the strongest signed excursion in the prespecified first part of a relative turn. Both errors compare curves over the full first turn, using the RMS of the prediction as denominator.

| Separation | Right w₂ | Offset δ | Predicted charge peak | Measured peak | Predicted time | Measured time | Cumulative error | Current error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 48 | 0.978 | +π/2 | −0.0575 | −0.0557 | 260 | 272 | 5.4% | 7.7% |
| 48 | 0.978 | −π/2 | +0.0575 | +0.0548 | 260 | 264 | 7.8% | 9.5% |
| 48 | 0.979 | 0 | +0.1488 | +0.1410 | 628 | 608 | 9.9% | 13.6% |
| 40 | 0.978 | 0 | +0.6479 | +0.6049 | 524 | 464 | 27.9% | 50.4% |
| 56 | 0.978 | 0 | +0.0210 | +0.0199 | 524 | 504 | 4.6% | 10.0% |

The current columns use mean rates in four-unit blocks. All ten new paired launches got the sign right, the time within 0.1 period and the peak magnitude within 20% for both charge and energy. The model **overestimated every first peak**. Predicting zero performed worse for both curves in every new launch. Reversing the predicted signs for the two quarter-turn settings also performed worse.

Both curve errors had to stay below 25%. At separation 40, the main grid gave 27.4% cumulative charge error and 45.9% current error. The fine grid confirmed the failure. At time 1,044, just before a complete relative turn on the fine grid, the prediction was +0.000006 in cumulative charge and the measured value was +0.0666. The widest pair also showed grid sensitivity. Its current error changed from 20.6% to 10.0% on refinement.

The five older comparisons from 65 all passed on their first turn. They were averaged across the original push signs. We omitted those pushes from the simple prediction. Their agreement is exploratory because those data inspired this test.

## What the energy check adds

The energy results had the same passes and failures. For example, at separation 40 the predicted first energy peak on the fine grid was +0.6343, the measured peak +0.5923, and the current error 50.4%.

After seeing this agreement we checked whether the two observations were effectively redundant. We multiplied the **measured** cumulative charge transfer by the ratio of the model's two current coefficients. The result matched the measured cumulative energy transfer to within 0.11% RMS relative to measured energy transfer in every new paired run. These two tests supply little independent evidence. Extending the charge current comparison through time 1,300 also left the same setting outside the 25% tolerance on both grids.

The predicted fields never move, deform or change their assigned profile charges. Their sum has an interference current anyway. That sum need not satisfy the coupled equations. The measured midplane current in the full equations is real transport between spatial halves. These measurements cannot tell us that one persistent object gave that much charge to another. They offer no evidence that a special ratio of breathing rates was needed.

## Reproduce

Run `python run.py 71` for [starts.csv](starts.csv) and [history.csv](history.csv). The [driver](tails.py) reuses the [axially symmetric equations of 57](../57-rotations/) and the [flux calculation of 65](../65-coupling/). Each grid has five new paired and seven new isolated runs through time 1,300. Spacing and time step are (1/2, 1/5) or (1/3, 2/15). Both peaks met the separation and power criteria through the sampled intervals. Charge and energy accounting errors were below 6.7 × 10⁻¹¹, with maximum relative drift of centered energy plus work below 4.2 × 10⁻⁶.

The `distance` field gives **half** the separation. The offset is in quarter turns. Old rows describe the four-sign means, except for the most restrictive centroid and peak measurements used to check separation. Single-cloud transfer sums are saved separately from raw paired transfers.

Run `python experiments/71-tails/check.py --details` for [independent checks](check.py). They recompute the coefficients from complex fields on three adjacent time layers, sum the rates step by step, reconstruct the older comparisons from 65 and score every new trial.
