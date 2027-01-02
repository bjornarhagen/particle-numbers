# One calibration for all six visible features

Experimental · [Four lines at a time](OPTICAL_CONDITIONING.md) · [Observations and credit](OPTICAL_PREDICTION.md) · [Verifier](optical_joint.py) · [Control](optical_joint_check.py)

Each group of four wavelengths looked compatible with each trial exponent when we allowed a flexible calibration. Could those local agreements contradict one another? **In this sample a single map per star and exponent fits all six positions within 0.25%.** This is an exploratory fit to known positions, with three exact anchors.

| Exponent | Largest absolute error on Vega | Largest absolute error on Sirius |
|---:|---:|---:|
| 1.8 | 0.108919% | 0.199600% |
| 2 | 0.061806% | 0.029508% |
| 2.2 | 0.249894% | 0.158508% |

The largest entry is close to the chosen threshold. A separate calculation encloses the noninteger powers between rationals and checks the bound without rounding to the displayed precision. The maps are explicit witnesses, with no claim of optimality.

## The map

Normalize x = n^(−p) to t = (x−x₃)/(x₈−x₃). Normalize the selected wavelength in the same way to y. Fit the middle anchor n = 5 by setting

    k = t₅(1−y₅)/((1−t₅)y₅)
    predicted y = t/(t+k(1−t)).

This is a fractional-linear map. It fixes 0 and 1 and has no pole on [0,1] since k is positive. Undo the wavelength normalization and compare at 4, 6 and 7. Equivalently the normalized odds y/(1−y) are proportional to t/(1−t). The control bounds the ratio of these odds to those at 5 by bisecting rational brackets for fifth roots.

This deliberately gives the instrument more freedom than a common wavelength scale. It does not establish that such a calibration is appropriate for Hubble. Under [the scale-only test](OPTICAL_PREDICTION.md), the two comparison exponents missed by several percent. The distinction matters whenever we choose which changes a mathematical reading should ignore.

Use `--fits` with either linked input for both scripts. With no input they use generated spectra.
