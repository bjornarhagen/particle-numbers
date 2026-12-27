# 74 · Does a breathing cloud keep its own count?

After a single disturbance, do distinct states appear that record how many times the cloud has contracted? The count must be recoverable on new launches. A clock, the launch parameters or a smooth loss of charge might also predict progress. Prediction alone need not imply discrete levels.

## Prepare the runs

Use the spherical equations of [17](../17-radial/) with the compact profiles of [16](../16-profiles/). Rotate the initial field by k r²/(b + r²), then leave it alone. Use both signs of k in every setting. Each pair has the same launch charge, energy and field magnitudes and opposite radial currents. The main grid has h = 0.25 and step 0.1. The fine grid halves both. Use radius 320 and the fourth-power absorber of [61](../61-golden/) starting at 240.

| Block | Profiles w | Absolute k | b | Grid | Runs |
| --- | --- | --- | ---: | --- | ---: |
| Fit | 0.984, 0.986, 0.988 | 0.0004, 0.0016 | 100 | Main | 12 |
| New profiles | 0.985, 0.987 | 0.0004, 0.0016 | 100 | Main | 8 |
| Changed shape | 0.984, 0.986, 0.988 | 0.0008 | 64 | Main | 6 |
| Intermediate strength | 0.985, 0.987 | 0.0008 | 100 | Main | 4 |
| Finer grid | 0.985, 0.987 | 0.0008 | 100 | Fine | 4 |

Run to 5,200. Require relative error below 10⁻⁷ in total charge plus absorbed charge. Take 40 snapshots per launch at fixed times 1,100 to 5,000 every 100. Use the field at that instant only. Rotate the complex field so its value at radius 1 is positive real. Measure the real field and both components of the complex field at radii 1, 3, 6, 10, 15, 21, 28 and 37. Separately test the exterior at 48 to 216 in steps of 24. The core is primary. No subtraction of an initial or time-averaged field, event alignment, temporal differences or elapsed time enters this grouping.

## Look for levels without supplying their number

On fit snapshots only, try Euclidean k-means with 2 through 16 groups. Seed the first center farthest from the mean, each additional center farthest from existing centers, then iterate nearest assignments and means. Use the largest mean silhouette, the average of (b − a)/max(a, b) where a is mean distance to one's own group excluding self and b the least mean distance to any other group. Set the score to zero for a singleton. Below 0.60, report no clear levels. Keep the best trial for diagnosis even if it fails. Freeze centers and assign every test snapshot before using the physical event counts. Group numbers have no numerical meaning.

Test the same routine on synthetic records with independent event timing. In each record place seven events at 1,500 through 4,500 every 500, jittering each by up to 220 independently with NumPy seed 74. Interpolate a continuous progress coordinate s between events and the endpoints (1,000 and 5,000), from zero to eight. Count actual events including those at or before the reading. Compare a staircase of one unit per event with smooth decay 8 exp(−s/4) and with an oscillator alone. Include a circular signal of radius 0.03 and phase 2πs in each. Require the staircase to pass with its eight unknown levels. Report any false positive on the smooth controls.

## Only then score against events

Count local maxima of Q12, the charge inside radius 12, after time 1,000 through each snapshot. Use samples every two units, a normalized Hann smoother of half-width 80 and quadratic peak interpolation. Repeat with half-width 48. Report count disagreements and interpeak spacings. If fewer than 95% of the readings agree between detectors, treat the physical verdict as unresolved.

For pairs of snapshots from **different launches**, measure the fraction in the same group when counts are equal, and the fraction in different groups when counts differ. Average these two fractions with equal weights. A constant label or a separate label per launch gives 50%. Repeat using only opposite pushes at the same w, strength, shape, grid and **same time**. These pairs test discrimination where elapsed time, launch energy, charge and unperturbed period are identical. Require at least 90% on both comparisons in every held-out block, with both pair types present, and the separation threshold above. These are descriptive checks on repeated readings, not independent statistical trials.

As a separate, label-assisted test assign each group its most frequent fit count, breaking ties downward. Compare with a nearest fit snapshot in field space, a clock alone and a clock scaled by the predicted event rate. Estimate that rate by a straight line in w fitted only to fit-run inverse mean interpeak spacings. Also test nearest neighbors by actual absorbed charge fraction. Report exact matches and mean absolute count error. For the group, field and clock rules also predict the **continuous** fraction of initial charge absorbed, comparing absolute error to always guessing its fit median. These diagnostics deliberately use extra information. Neither accurate regression nor a favorable conversion of labels into digits suffices for autonomous levels.

Finally restart the positive intermediate-strength main-grid w = 0.985 run from its two field layers at 2,500. Check equality with the original continuation and compare the counts since 1,000 and since restart. This tests whether the state can reveal an externally chosen starting point. The main test uses one shared convention for that point throughout.

Failure would apply to this family, these observables and this grouping algorithm. It would leave open a more sensitive measurement, an explicit clock or a different physical mechanism.
