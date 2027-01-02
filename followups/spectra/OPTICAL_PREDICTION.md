# One red feature predicts five blue features

Experimental · [Ideal ratios](OPTICAL_RATIOS.md) · [Sensitivity](OPTICAL_FLANKS.md) · [Verifier](optical_prediction.py) · [Control](optical_prediction_check.py)

**The fixed rule passed on Vega and Sirius.** In each star we used a single red feature to set the wavelength scale. The ordinary hydrogen model then predicted five other features to within 0.06% of their selected wavelengths. A deliberately small change to the feature finder [caused a failure](OPTICAL_FLANKS.md).

We wanted a comparison with observations that anyone could repeat without the omitted reference tables. This is a new test on stellar absorption spectra. It does not recover the earlier scores or test a mechanism specific to particle numbers.

## What went in

We recorded the windows, scoring rule, labels, comparison exponents and 0.25% target before inspecting the flux. Vega was the primary target. Sirius was the second target. The choice of stars, windows, order and number of features uses prior knowledge of the Balmer series. This is a prediction conditional on those choices.

1. Use good samples from 3700 to 7000 Å. For each candidate wavelength x and flux F, score its depression as 1 − 2F/(L+R). Use the fluxes nearest 0.99x and 1.01x for L and R.
2. Take the highest score in 6300–6800 Å for level 3. In 3810–5150 Å take the five highest scores, skipping any center within 0.8% of a stronger one already selected. Assign 4 to 8 in decreasing wavelength order. Keep all assignments.
3. For each exponent p, predict λₙ = λ₃ (2^(−p)−3^(−p))/(2^(−p)−n^(−p)). Compute the root mean square of predicted/selected − 1 across the five blue features. Also test the largest absolute error for p = 2.

| Star | Samples | RMS at 1.8 | RMS at 2 | RMS at 2.2 | Largest at 2 |
|---|---:|---:|---:|---:|---:|
| Vega | 955 | 3.71385% | 0.02428% | 3.55486% | 0.03760% |
| Sirius | 954 | 3.66952% | 0.03528% | 3.60263% | 0.05216% |

The 0.25% threshold is a design choice. The other two exponents make simple controls. This comparison cannot tell 2 from every nearby exponent, or distinguish different underlying models that predict the same spacings.

## Observations and credit

We used [STScI CALSPEC](https://www.stsci.edu/hst/instrumentation/reference-data-for-calibration-and-tools/astronomical-catalogs/calspec) flux standards from NASA/ESA Hubble Space Telescope observations, retrieved from the Mikulski Archive for Space Telescopes (MAST) at the Space Telescope Science Institute. AURA operates STScI under NASA contract NAS5-26555. The relevant Hubble programs are 9664 for Vega and 12682 for Sirius. See [Bohlin and Gilliland on Vega](https://doi.org/10.1086/420715), [Bohlin on Sirius and Vega](https://doi.org/10.1088/0004-6256/147/6/127) and the [HST flux calibration by Bohlin, Hubeny and Rauch](https://doi.org/10.3847/1538-3881/ab94b4). Both stars share parts of the calibration pipeline.

These composite files include calculated spectra outside the region studied. Both FITS headers identify 1675–10200 Å as the STIS segment. Only this observed segment is used. The data are calibrated, with instrumental corrections and possible line blending. The numbers in this comparison describe the agreement of an extraction rule with a prediction. They are neither line identification certificates nor estimates of the uncertainty of a fundamental constant.

## Repeat the observation

We accessed [alpha_lyr_stis_012.fits](https://archive.stsci.edu/hlsps/reference-atlases/cdbs/current_calspec/alpha_lyr_stis_012.fits) and [sirius_stis_005.fits](https://archive.stsci.edu/hlsps/reference-atlases/cdbs/current_calspec/sirius_stis_005.fits) on 2 January 2027. The programs check the supplied file against the two digests before interpreting a file as one of those versions. The project distributes the code and its own derived comparisons. It does not bundle the spectra. See [MAST data use](https://archive.stsci.edu/publishing/data-use) and [attribution](https://archive.stsci.edu/publishing/data-attributions).

With no arguments both checks use generated input. For either linked file run each program separately with binary standard input, for example from this folder.

```sh
python3 -B optical_prediction.py --fits < alpha_lyr_stis_012.fits
python3 -B optical_prediction_check.py --fits < alpha_lyr_stis_012.fits
```

Use the Sirius filename for the second target. No network request runs inside the programs. The small reader supports just the two pinned binary table layouts. Its control uses a separate header parser, a linear nearest-neighbor scan and exact fractions for the p = 2 prediction.
