# 65 · Can two nearby clouds keep separate breathing clocks?

We fixed these tests before the trajectories. [63](../63-partials/) found breathing frequencies near 3:2 for the compact profiles at w = 0.984 and 0.978. Those frequencies were calculated for **isolated** clouds. The head-on runs in [57](../57-rotations/) ended before a single slow breathing period of about 429. Start the clouds at rest and let the equations decide how long they stay apart.

## Launches

Use the coupled fields and cylindrical solver of 57, with real u, complex v and axial symmetry. Sum the two v profiles and the two u deviations from vacuum, using [16](../16-profiles/) at radial spacing 1/16 and radius 128. Both rotate positively. The left center starts at z = −24 with w = 0.984, the right at +24 with 0.978 or 0.980. Set their instantaneous rotation rates to w √(1 − (wd/2)²) for time step d. Initialize the previous layer by the centered equation with the **combined** acceleration. Right carrier offsets are 0 or π. These angles set the direction of v, separately from the phase of breathing.

For each pair use all four sign combinations of the phase push ±0.005 r²/(100 + r²) measured from each center. Run each profile alone in its original position with both signs. Use a damping ramp of the same shape and thickness as 57. Sample every four time units through 4,000. Use these 34 runs.

| Spacing | Step | Radius | Axial half-width | Paired settings (right w, offset) | Singles | Runs |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 1/2 | 1/5 | 48 | 80 | (0.978, 0), (0.978, π), (0.980, 0) | 6 | 18 |
| 1/2 | 1/5 | 72 | 104 | (0.978, 0) | 4 | 8 |
| 1/3 | 2/15 | 48 | 80 | (0.978, 0) | 4 | 8 |

Measure initial half charges relative to their single controls. Require agreement within 2% for each cloud. Require charge balance per half including the signed current through z = 0 and absorption, and the full discrete energy balance with work and integration defect, within 10⁻⁶ in absolute terms. Test the midplane energy flux against an independent split of the one-step energy identity. Record drift of the centered physical energy plus work separately.

## What counts as an interaction?

In each undamped half measure the axial centroid and root mean square distance from it using |v|⁴ weights. Also record charge in radius 12 about the original center, peak power in each half and maximum power on the two layers adjoining the midplane. A pair remains distinguishable only while both centroids are at least 12 units from the midplane, both peaks have power ≥ 0.03, and the midplane power is below one quarter of the weaker peak. Use the first uninterrupted such interval from launch across all four signs. A migrating, merging or dispersing peak can terminate this interval.

1. Predict that the primary pair (0.978, 0) will transfer a measurable net charge before losing distinct peaks. Subtract the two corresponding single-run signed transfers from the paired transfer. Average the difference over the four push combinations at each time. Require its absolute value to reach 1% of the smaller initial mean half charge, with the same sign at first passage on all three grids or boxes. Compare the cumulative energy flux after the same subtraction. This tests transport through a plane. Interference, carrier exchange, motion and radiation can all contribute. The flux does not isolate a breathing mode.
2. Test independent response on 800 ≤ t < 4,000 only if the pair remains distinguishable throughout. For each width y measure the response to the left push as the mean of sₗ y over the four sign choices, sₗ = ±1. Repeat with sᵣ and sₗsᵣ. Compare with the signed half difference for the corresponding isolated cloud. The direct response should match its own isolated signal with RMS error ≤ 25% of the isolated RMS. Both neighboring and mixed responses should each be ≤ 25% of that same RMS. No rescaling, phase or timing fit. Require both sides on all three settings for an independent-clock verdict. Report loss of the two peaks separately from failure of this response test. Also compare the fixed-ball charge signal as a check on translation.

## A phase test that can be inconclusive

On [37’s main grid](../37-spectrum/modes.csv) the angular breathing rates at w = 0.984, 0.978 and 0.980 are approximately 0.01465805, 0.02197973 and 0.01976076. These give nominal free phase-slip times 2π/|3σₗ − 2σᵣ| of about 428,000 and 1,410 for the near and detuned pairs. They are references from a different grid. The near pair cannot demonstrate locking in the planned duration. Its weak mode also has an estimated decay length of 103, larger than either box radius. Check the isolated responses before reading any phase shift.

Where both peaks last, fit the direct width response and the isolated control in each half of the 3,200-unit window. Use a constant, slope, sine and cosine at the predicted breathing rate, plus sine and cosine at the difference of the two grid carrier rates 2 asin(wd/2)/d. Require at least three nominal periods in each segment, RMS residual below 30% of the response RMS, and paired breathing amplitude at least half its isolated value. Otherwise flag the phase comparison as unresolved. Compare the changes of fitted phases between segments relative to the isolated controls. A phase shift could arise from a change of charge or shape. Neither one crossing of 3:2 nor bounded phase over less than a free slip establishes phase locking. A robust claim would need independent detuning and duration controls, a reproducible phase relation and resolved separate motions over at least a full free slip.
