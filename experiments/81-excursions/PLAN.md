# 81 · Can one dip contain several slips and still count as one?

In [72](../72-slips/) an angular velocity pulse could leave a winding of −3. One launch had three dips of the minimum field magnitude but seven local slips in space and time. Some slips canceled. The strict one-slip rule failed. We test the weaker prediction that **each isolated dip contributes a net change of −1**. These rules are fixed before the new runs.

## Blind launch prediction

Use the length 256 ring, initial field 1, quintic velocity shape, damping 0.16 and solver of 72. At A = 4.3, 4.5, 4.7, 4.9, 5.1 and 5.3 predict three isolated dips, net −1 per dip, no other slips and lasting −3. Require agreement at h = 0.125 and 0.0625 with time step 0.4h, through time 640. The neighboring settings in 72 motivated the interval. Do not restrict the denominator to launches giving three dips.

## Attempts to break it

At 4.5 and 5.1 repeat both grids changing one item at a time.

* Change the rising edge width from 4 to 2 or 8 while keeping its center at zero.
* Replace the quintic at the rise and fall by 3s² − 2s³ for 0 ≤ s ≤ 1 with the same endpoints.
* Keep the original shape but change damping to 0.14 or 0.18.

Center all speeds and match each changed shape to the original root mean square speed at its own strength and spacing. Challenge the same three-dip prediction on all five changes. At 4.5 add the reflected and symmetric controls of 72 on both grids, predicting final +3 and zero respectively. There are 36 launches. The symmetric pulse has two sharp edges. Its local minimum need not record slips at the distant edge.

## Score without merging or deleting events

1. Follow the smallest site magnitude within 12 units of zero. Count dips at 0.25 and rearm at 0.55, including the solver step straddling each threshold. Require all dips to rearm before or at 120 and at least 0.5 time units fully rearmed between dips. Test threshold pairs (0.15, 0.40) and (0.35, 0.65) separately.
2. On each triangulation of space and time sum **all** signed slips inside each dip at bonds with both endpoints in the monitored region. A positive and a negative slip contribute zero together. Report every slip outside these windows separately, even a canceling pair. Treat a near-zero edge or diagonal within 10⁻⁸ as unresolved. Require the running signed sum on both triangulations to equal the recorded winding at every saved step.
3. A passing launch requires three isolated dips, each net −1 (or +1 in reflection), no other slips, and final winding −3 (or +3). Require the same result for both alternate detectors. Require winding unchanged from 120 onward, no new dip to 0.35 and minimum chord magnitude at least 0.7 until 640. Also check the sufficient continuum restart energy bound of 72 separately.
4. Report the **conditional** test for launches with exactly three isolated primary dips as well. Check the net for those three dips, the absence of other slips and the final number separately. Keep the symmetric and reflected controls out of the directed-pulse totals. Tabulate grid disagreements. A stable total need not imply stable intermediate counts.

## A second readout without locating dips

At time 640, sample m = 4, 8 or 16 equally spaced sites beginning at index zero. Estimate the phase gradient at each site from the centered current

```text
jᵢ = Im(conj(uᵢ)(uᵢ₊₁ − uᵢ₋₁)) / (2 h |uᵢ|²).
```

For a smooth nonzero field the integral of the phase gradient divided by 2π gives winding. Test 256 mean(jᵢ)/(2π) against the full final loop on every launch, including controls. Use eight probes as primary and repeat after shifting the array by half the probe spacing. Require raw error below 0.25 turns and correct rounding for both placements. A probe of magnitude below 0.7 is unresolved. This samples the field and its neighbors at one time. It uses an explicit orientation, normalization and rounding convention. It cannot establish an autonomous reader.
