# How a narrower window loses a line

Experimental · [Observations, credit and file instructions](OPTICAL_PREDICTION.md) · [Verifier](optical_flanks.py) · [Control](optical_flanks_check.py)

A dip in brightness looks deep or shallow depending on which neighboring samples we take for comparison. We varied that distance on a five-point grid fixed before reading the flux. All other choices stayed fixed, including the requirement to select five blue features even if one looks doubtful.

| Flux samples on either side | Vega RMS | Vega maximum | Sirius RMS | Sirius maximum |
|---:|---:|---:|---:|---:|
| 0.6% | 6.224% | 11.958% | 6.280% | 12.037% |
| 0.8% | 0.024% | 0.038% | 0.035% | 0.052% |
| **1.0%** | **0.024%** | **0.038%** | **0.035%** | **0.052%** |
| 1.2% | 0.034% | 0.055% | 0.035% | 0.052% |
| 1.4% | 0.024% | 0.038% | 0.035% | 0.052% |

**The narrowest setting fails on both stars.** In each case the red anchor stays fixed. The selected set loses the feature near 0.741 times the anchor wavelength and gains a shorter one near 0.584. Four retained blue features now have different assigned labels. That explains the jump in error. We keep the failed ordering. Identifying the substitute physically would require further evidence.

On clean artificial spectra all five settings pass. Adding one sufficiently deep unrelated dip to that artificial spectrum is enough to make all five fail. Agreement across several widths gives a useful diagnostic, with no guarantee that the assigned labels are right.

Run the verifier with `--fits` and either binary input from the linked study for the observed comparison. The control uses only generated spectra.
