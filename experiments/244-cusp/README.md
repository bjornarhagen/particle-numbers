# 244 · Two crossings disappear sooner than the cubic predicts

**There is a narrow range where the cubic in [241](../241-branch/) predicts three crossings and the numerical wave shows one.** A correction computed from derivatives at the central crossing predicted this range at two new launch amplitudes. It also reduced the errors in the positions, times and crossing strengths away from the merger.

Use the same ring, constant initial field and velocity

    i [2 sin θ + b sin(2θ) + c cos θ],     θ=x/4.

Let μ be the amount by which b exceeds the transition near 1.1722992. With c=0 the central crossing has two companions. Increasing |c| makes two of the three approach each other and disappear. The **fold** is the value of |c| where they meet.

## How far does the threshold move?

The cubic places the fold at about 24.072 μ³ᐟ². Write ρ for c divided by that scale. The [next prediction](PLAN.md#a-separate-prediction-at-the-fold) places it at

    |ρ| ≈ 1 − 28.834 μ.

For each μ we tested the old threshold and two points either side of the corrected one. Here are the [finer Fourier results](folds.csv), rounded. Both signs of c gave the same counts.

| Excess μ | Three crossings at abs(ρ) | Corrected fold | One crossing at abs(ρ) | One at old threshold |
|---|---:|---:|---:|---:|
| 1/2048 | .983105 | .985921 | .988737 | 1 |
| 1/8192 | .995776 | .996480 | .997184 | 1 |

Both test points flanking the prediction lie below one, so the cubic predicts three crossings at both. For example, at μ=1/8192 we detected three near |c|=.0000323290 and just one near .0000323747.

For a second check, follow each arrow until it reaches the imaginary axis. Plot its height there against position. Two crossings merge when a local extremum of this height reaches zero. For positive c, the height at the nearby maximum had opposite signs at the two flanking launches. For negative c the minimum gave the reflected result. Interpolating these heights gave estimates −27.61 and −28.53 for the coefficient of μ in the fold location. Both are within 5% of the prediction. The sign change is the primary test. Interpolation only estimates the location.

## Where does the correction come from?

The cubic retains just three terms of the height. One measures the tilt caused by varying b, one the bending in space and one the response to c. The [calculation](PLAN.md#corrections-on-the-real-zero-curve) adds five contributions. These account for changes in the tilt, cubic coefficient and cosine response, as well as the fifth power of position and a mixed position and cosine term. All coefficients come from the central event and nearby derivative measurements. Neither new set of crossing locations was used to fit them.

The fifth power alone contributes −18.22 to the predicted shift coefficient. Omitting it gives −10.62. The mixed term contributes +12.24, partially canceling the effect. Keeping just the largest contribution would miss much of the shift.

## Accuracy away from the merger

At ρ=0, ±1/2, ±5/4 we compared each predicted outer or middle crossing with the corresponding observed one. The determinant measures the signed area change of the map from time and position to the complex plane. Small magnitudes make crossings harder to separate. Here are the largest absolute errors in the [scaled variables](PLAN.md#corrections-on-the-real-zero-curve) on the finer Fourier grid.

| μ | Measurement | Cubic | With correction |
|---|---|---:|---:|
| 1/2048 | Position | .04417 | .00502 |
| | Time | .10223 | .01459 |
| | Determinant | .21974 | .02953 |
| 1/8192 | Position | .01195 | .00035 |
| | Time | .02818 | .00103 |
| | Determinant | .06024 | .00208 |

All six errors fell by more than the predicted factor of three. No individual absolute error increased on either Fourier grid. At c=0 the corrected time gaps missed the measured gaps by .79% and .052%. Both passed the 1% test. Near the fold the position correction divides by a derivative approaching zero, so we tested the extremum directly there.

## What was checked?

Each grid used 22 launches, with 42 local crossings detected. The Fourier grids agreed to within .000042 in scaled position and time and .00013 in scaled determinant. The independent finite-difference replay agreed with the finer Fourier grid within .000044 for scaled positions and times and .00013 for the scaled determinant. It predicted −28.83434 and gave interpolated values about −27.61 and −28.50.

The first audit compared each positive-cosine run with its own reflection and failed. Only a zero-cosine run should pass that test. Checking each nonzero launch against the one with opposite cosine sign resolved the error. The recorded data and accuracy targets were unchanged.

These are **local numerical tests**. They cannot rule out missed crossings, certify the coefficients for the exact equation or determine the winding over the whole ring. The searches cover just the central region of [241](../241-branch/).

Run `python run.py 244` for the Fourier calculations. Use `python -B experiments/244-cusp/check.py --replay --details` for the independent finite-difference computation. Without `--replay` the check uses the stored Fourier measurements.

[Coefficients](coefficients.csv) records physical derivatives and the five contributions to the predicted shift κ. [Folds](folds.csv) gives each launch, the positions of the extrema, scaled heights and local event count. Power p means μ=2⁻ᵖ. The fraction w of the predicted shift is blank away from the fold. [Events](events.csv) gives physical x, t and J, then dimensionless position, time and determinant. Suffixes 0 and 1 mark the leading and corrected predictions. [Controls](controls.csv) compares the forecasts with the measurements.
