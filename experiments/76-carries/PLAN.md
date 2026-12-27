# 76 · Can the field choose a different base at each step?

In [75](../75-places/) we choose how many values a digit can take. Here a measured event sequence supplies that number. We have seen the trajectories in [61](../61-golden/). We fix these tests before calculating the new forecasts. The comparison is retrospective.

## Two clocks generate a sequence of integers

Use each maximum of central magnitude as a slow event. Between successive maxima count the passages of the central field direction through a chosen ray. If Uⱼ is unwrapped phase in turns at the jth maximum, set

```text
bⱼ = floor(Uⱼ₊₁ + δ) − floor(Uⱼ + δ).
```

A ray at angle zero gives δ = 0. Also try δ = 1/4, turning the reference by a quarter turn. These are signed crossings on the measured, interpolated phase curve. The dense phase must increase in steps smaller than 0.9π, with magnitude above 0.05. Each reading needs a full detector window. Report any dip below 2 × 10⁻⁷, spacing outside 250–700 or radix below two as unresolved. Keep those cases visible.

Use 144 intervals starting at the first peak at or after time 20,000 for each pushed run of 61. Reserve the four preceding intervals for calibration. The primary detector samples every two units and smooths over a half-width of 80. Repeat at half-width 48 and with the coarser samples every eight units and half-width 80. Keep profiles 0.983 and 0.985 as the main challenge on both grids. Test the three other profiles and all changed launches, including both new pushes at time 42,000. The unpushed run of 61 has no resolved breathing signal.

## Forecasts made without seeing the next peak

Let α = Ω/σ, the carrier to breathing frequency ratio calculated independently in 61. At an observed direction with fractional phase f, a step of α turns gives floor(f + α) ray crossings. The leftover fraction becomes the next direction. Compare five predictions.

1. Round α to the nearest integer and repeat it every time.
2. Use the fractional phase at the start, then keep adding α with no further observations.
3. As in 2, but replace α by mean advance over the four calibration intervals.
4. Use α with a fresh direction reading at the start of each interval.
5. Use a fresh direction and the mean measured advance over the previous four intervals. Update using past peaks only.

The last two tests forecast just one step ahead at a time. The smoother uses up to 80 time units after a peak to identify it, shorter than one accepted interval. Measure the correct fraction, the initial run of exact integers, the largest cumulative count error and final total error. Test whether the independent ratio without updates gets at least 90% of the per-step counts right and the total within one passage in every main challenge. Separately require at least 95% per-step accuracy for a useful adaptive forecast. Compare against simple rounding and report the sensitivity to δ. Test a synthetic constant advance and a step change. A near-correct total can hide many wrong individual predictions.

## A mixed-base test

The observed total is the **sum** of the counts. Calling each bⱼ a radix is a separate choice. A digit now takes values zero through bⱼ − 1 and the number of possible strings is the **product** of the radices. Nothing requires the cloud to multiply them.

Divide each 144-interval sequence into six non-overlapping words of 24 places, least significant first. Use the measured radices to encode the integer 10⁴⁰ − 1 if it fits. Decode with both measured and predicted radices. Check exact recovery under measured bases. Report the predicted results including invalid digits and insufficient capacity. Test whether at least five of six words survive forecast 2 in each main challenge. A successful one-step rule still needs the direction readout to decode a new word. No claim of carrying digits physically follows from this arithmetic check.
