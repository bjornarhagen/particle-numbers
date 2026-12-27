# 48 · Does the predicted wave carry the missing charge?

**Yes for the second and third harmonics at the two new frequencies. Only partly for the fourth.** Across the first 24 launches, the signed current in the predicted line agreed with the absorber within 0.08% in the primary interval. The fourth harmonic had the expected power law, but in six of twelve launches it accounted for only 33–67% of the measured loss. Near a propagation threshold the first harmonic above threshold depends on how hard we start the vibration.

## Can the right number come from the wrong source?

[44](../44-start/) found that doubling a third-harmonic launch increased the absorbed charge rate about 64 times. Here is a deliberately misleading way to obtain that number. In [the launch table](../44-start/trials.csv), select spacing 0.25 and radius 896. Square the error in the charge **before** its final adjustment, average the two displacement signs and divide the large-amplitude result by the small-amplitude result. The three factors are 63.66, 63.81 and 63.85. No wave has had time to travel anywhere.

An error of order A³ gives a square of order A⁶. This example is a diagnostic constructed after the fact. The squared error has different units from the loss rate. To identify the wave itself we need its frequency, direction and **absolute current**.

## Results away from a threshold

Use nominal center amplitudes 0.0004, 0.0006 and 0.0008. Start each vibration at phases 0, π/2, π and 3π/2. The two displacement starts are phases 0 and π. For each phase, separately fit the slope of log observable against log **measured** amplitude A across the three sizes. The theory predicts 2n − 2 for fractional drop and 2n for the two currents. The [decision rules](../../FALSIFICATION.md) allow a power error of 0.25.

| First open n | Profile w | Fractional drop power | Absorber power | Power at the predicted frequency | Launches passing all current tests |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 0.9875 | 2.0004–2.0005 | 4.0004 | 4.0003 | 12/12 |
| 3 | 0.98945 | 3.984–4.017 | 6.012 | 6.012 | 12/12 |
| 4 | 0.98985 | 3 invalid, one 3.97 | 7.056–8.002 | 8.063–8.066 | 6/12 |

These are the primary results at times 160,000–288,000. Each range spans four phases. For n = 4 the smallest launch had a negative measured drop in three phases. All four drop fits failed. A negative drop this small gives no convincing evidence of growth. The largest absolute fractional change at n = 4 was below 7 × 10⁻⁹.

| n | Line / prediction | Line / absorber | Minimum ratio of line to strongest control | Passes in the earlier interval |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1.00018–1.00041 | 0.99923–0.99997 | 1.0 × 10¹¹ | 12/12 |
| 3 | 1.00228–1.01060 | 0.99971–0.99994 | 5.1 × 10⁹ | 12/12 |
| 4 | 1.03161–1.07751 | 0.33420–0.98598 | 6.21 | 2/12 |

Only the last column uses times 32,000–160,000. We require a positive current, agreement with both the prediction and absorber to 10%, and at least tenfold separation from each control. All four radii gave the same pass or fail verdict as their mean in both intervals. For n = 4 the earlier interval had ten absorber misses and six control misses. Later there were six absorber misses and two control misses. The latter two occurred at the largest launch, at phases π/2 and 3π/2. The problematic control was a quarter of a breathing frequency below the target.

### What a doubling test would have missed

Compare the two endpoint launches as in 44, averaging phases 0 and π before dividing. The primary fractional drop factors for n = 2 and 3 were **3.995 and 16.05**. The corresponding absorber factors were **15.96 and 64.52**. At n = 4 the drop comparison is unusable, but the absorber gave **255.51**, close to the expected 256. It looks excellent until we include the other two phases. Their absorber powers were 7.056 and 7.057 against a prediction of 8. The current at the fourth harmonic still scaled approximately as A⁸.

As an exploratory diagnostic, fit the excess of the absorber rate over the line current in the fourth-harmonic cases. The four powers were 6.05–6.08 in the primary interval. This excess fell between intervals. A transient left by a launch accurate through second order could produce such a signal. The subtraction combines different locations and time weightings. It does not establish the source of the excess.

The smallest signals need caution. The largest sampled global charge imbalance exceeded the fitted charge loss over 96,000 time units in 5 of 12 third-harmonic and all 12 fourth-harmonic launches. The damping integral and local currents avoid subtracting the charge of the whole cloud at two times. Their agreement is useful evidence, but both come from the same numerical evolution.

## At the edge the small-amplitude forecast breaks down

At w = 0.989073 the linear frequency of the second harmonic clears the propagation threshold by about 5.35 × 10⁻⁶. At finite amplitude measure the carrier and breathing frequencies from the center. Define the clearance as carrier + 2 × breathing frequency − threshold.

| Launch amplitude | Measured clearance × 10⁶ | First order above threshold | Second-line current / linear forecast at R = 896 | At R = 1,280 |
| ---: | ---: | ---: | ---: | ---: |
| 0.0004 | +3.03 to +3.11 | 2 | 0.048 to 0.055 | 0.427 to 0.438 |
| 0.0008 | −4.13 to −3.50 | 3 | −0.113 to −0.102 | −0.141 to −0.126 |

The sign of the **frequency clearance** held for both displacement signs, both time intervals and both box sizes. All eight primary current comparisons failed against both the linear forecast and the absorber. Even the smaller launch depends strongly on the box. For the larger launch, the projected second-line current was positive in the earlier interval and negative later. The nominal second harmonic stays in the comparison throughout.

These runs give evidence for a shift in the central frequencies. They cannot identify a steady outgoing third harmonic as the new dominant loss. The angular frequency spacing 2π/128,000 ≈ 4.91 × 10⁻⁵ exceeds the clearance. Center frequencies can be fitted more finely for a coherent signal, but the filtered distant field includes nearby frequencies. Slow propagation, transient fields and the finite absorber complicate that measurement.

## Reproduce the test

Use spherical symmetry, spacing 0.25 and time step d = 0.1. Set the outer radius to 896 except for the larger box at the edge. Damping starts at radius 352. Use [40](../40-emission/) for the linear launch at n = 2 and [44](../44-start/) for the second-order launch at n = 3 and 4. This is one spatial resolution. The earlier grid checks do not cover all the new phase choices.

1. Within each interval use four consecutive windows of 32,000 units as in [42](../42-decay/). Compute the drop as 1 − last size / first size and the absorber rate as the fitted slope of cumulative absorbed charge against window midpoint. Use the mean of the four sizes as A for fitting. Compare the line current with F times the mean of the four sizes raised individually to 2n, using the coefficient F from the stationary calculation.
2. Measure the carrier from the slope of the unwrapped center phase after removing the steady rotation. Find the breathing frequency σ at the strongest nonzero peak of the center magnitude. Use a cosine-to-the-eighth taper on the full interval.
3. At radii 224, 256, 288 and 320 project the complex field r v onto the carrier plus nσ. If L and R are the projected fields at neighboring sites one spacing h apart, the signed current is −4π Im(conj(L) R)/h. This uses neither a predicted wave number nor an assumed propagation direction. Average the signed currents over the radii before taking ratios. Repeat at offsets −σ, −σ/4 and +σ/4 as controls. Also save the next higher harmonic.
4. Run `python run.py 48` to regenerate [forecasts](forecasts.csv), [launches](starts.csv), [window measurements](windows.csv) and [complex projections](spectra.csv). Run `python experiments/48-loss/report.py` to score the saved tables. A missing log fit appears as `nan`. The verification suite checks the launch charge, stationary calculation, test outcomes and signed currents. Synthetic tests include incoming, outgoing, standing and evanescent waves.
