# A calibration invariant can be a poor measurement

Experimental · [Cross ratio](OPTICAL_CALIBRATION.md) · [Observations, credit and file instructions](OPTICAL_PREDICTION.md) · [Verifier](optical_conditioning.py) · [Control](optical_conditioning_check.py)

We already knew the six selected positions when we chose this exploratory test. Keep the same assignments. Try each of the 15 choices of four labels. Use just their cross ratio, so that an unknown fractional-linear change of wavelength drops out.

| Star | Positive exponents inferred from four positions | Four-line tests compatible with 1.8, 2, 2.2 respectively |
|---|---:|---:|
| Vega | 1.55943 to 2.03620 | 15, 15, 15 |
| Sirius | 1.98701 to 2.43734 | 15, 15, 15 |

All point estimates lie inside the search interval [0.1, 6]. For the compatibility counts we allow **each** selected wavelength to vary independently by 0.25%. The resulting 15 intervals for a given star reuse the same six positions. We have not required one consistent adjustment for all 15. The 0.25% allowance tests sensitivity. It is not a measured error bar.

## Why the box calculation works

For a > b > c > d the cross ratio is (a−c)(b−d)/((a−b)(c−d)). Each coordinate separately enters as a ratio of linear functions. With disjoint intervals the denominator stays away from zero, so the extrema occur at corners. Continuity gives all intermediate values. The verifier checks all 16 corners using rational arithmetic on the binary inputs. The control checks the two extremal sign patterns directly. The exponent estimates and comparisons with noninteger powers use floating point.

The strong performance of the red-anchor calculation depends on trusting a common wavelength scale. Allowing a more general calibration keeps exact identifiability but loses much of the numerical leverage in these particular tests.

Use `--fits` with the linked inputs for the observations. The default uses the artificial spectrum.
