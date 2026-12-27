# 66 · Does a short number in another base predict a return?

We have already seen the results of [61](../61-golden/). This is a retrospective test on its saved cloud trajectories. We specify the rules before calculating the new scores. The choice of digit for each trajectory uses only the earlier window described below.

## Look for a short description

A single fractional digit k in base b represents k/b turns. For example 0.1 in base 3 and 0.4 in base 12 are the same third of a turn. Use every integer base from 2 through 36. Work on a circle, so a rounded whole turn is labeled zero.

* Take the ten main trajectories in 61, IDs 0–9, using the primary detector with stride 2 and smoothing half-width 80. Reserve the final 144 intervals for scoring. Estimate the mean step from the total unwrapped rotation during the 36 intervals immediately before them, divided by 36. Use the fractional part.
* In each base choose the nearest digit to the training step, breaking exact ties toward the smaller digit. Select the closest across bases, breaking ties toward the smaller base. Call the reduced fraction p/q. Count a fit when its error in the training step is at most 1°. Show the base-10 comparison separately.
* Predict an angular return within 2° of the starting direction after q, 2q, 3q and 4q cycles. Measure each from the first peak of the reserved window. All these lags fit inside 144. Require all four to pass. Separately compute the root mean square circular phase error at **every** lag from 1 through 144 for the rounded forecast, the unrounded training mean and the Ω/σ prediction from 61.
* Test whether at least half the qualifying trajectories meet all four return tests and whether a strict majority improve their 144-lag error over the unrounded forecast. If there are no qualifying fits, neither prediction is supported. The ten trajectories include two grids per profile and cannot be treated as independent random samples.

## Try to explain a match without cloud physics

For a uniformly chosen rotation step compute the exact fraction of a turn covered by the union of all admissible intervals around the one-digit fractions. Use each base separately and all 35 bases together. Count distinct fractions, accounting for duplicates and wraparound. Repeat the 1° fit test at 0.1° and 2°. This control tests the opportunity for accidental short descriptions. It is not a model of the cloud dynamics.

For two known rotations compare exact re-expression with rounding the input. An exact 137.5° is 55/144 turns. Predict a finite expansion exactly in the bases divisible by six. The golden angle (3−√5)/2 turns is irrational. Round both to 1 through 6 fractional digits in each base, taking the lower integer at half steps. Compute the resulting exact period, the error in one step and the miss after 144 repetitions. Re-encoding an exact fraction must leave its period and every return unchanged. Changing the input by rounding can create new exact returns. Equal numbers of digits in different bases give different angular resolutions.
