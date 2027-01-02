# A prediction across two parts of the spectrum

Experimental · [Derivation](OPTICAL_CLOSURE.md) · [Observations, credit and input files](OPTICAL_PREDICTION.md) · [What survives](OPTICAL_SPLITS.md) · [Verifier](optical_infrared.py) · [Control](optical_infrared_check.py)

**The largest infrared error was 0.108%.** We made four predictions using three visible positions per star. Each passed the 0.25% target. A rival engineered to agree exactly in the visible range misses the joint test in both stars.

## What we fixed before looking in the infrared

We had already examined the visible data. Before examining flux beyond 7000 Å we recorded the infrared window, selection, assignments, tolerance and rival. This was an internal holdout. The existence of the Paschen series and its approximate location are already known.

1. Keep the primary visible choices for 3, 7 and 8 without adjustment. Predict λ for each infrared transition by multiplying the two visible wavelengths λ₃ and λₙ and dividing by λ₃−λₙ.
2. Use good STIS samples in 9150–10200 Å for the two flanks. Rank positions in 9350–10090 Å by the original 1% depression score with the same 0.8% exclusion. Assign the longer of the two selected wavelengths to 7, the shorter to 8. No substitution.
3. Compute predicted/selected − 1 and test if all five readings per star could obey the same level differences with each wavelength moving by at most 0.25%. Compare with copies crossed by ±1/80 of the red wavenumber.

| Star | Error for 7 | Error for 8 | Minimum joint tolerance | Without red reference | Crossed copies |
|---|---:|---:|---:|---:|---:|
| Vega | +0.01676% | −0.03981% | 0.00819% | 0.00819% | 0.52606% |
| Sirius | −0.10776% | −0.03686% | 0.02131% | 0.00963% | 0.54389% |

An error in a point prediction holds the visible inputs fixed. The joint calculation lets every reading move within its own bound, so less movement can suffice. Dropping the red reference tests the remaining difference in a way that tolerates a common frequency offset.

This checks a familiar relation between ordinary energy differences. It illustrates a way to test hidden explanations. We engineered the rival, specified the line assignments and made no independent measurement of calibration error. A different feature finder can [change the assignments](OPTICAL_FLANKS.md). No physical inference about particle numbers follows.

Run each linked Python program with `--fits` and one of the binary inputs from the visible test. With no arguments the programs use generated spectra. The control checks coverage of both flanks and locates the two infrared positions by a separate scan.
