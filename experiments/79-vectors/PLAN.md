# 79 · Do physical push histories form parallelograms?

The [69](../69-memory/) readout starts with a sinusoid and returns two coordinates. Do we see a plane and vector addition in the waveforms themselves? We have seen the data. Fix this retrospective test before computing the new geometric quantities.

## Points and vectors

Keep each group of sixteen four-push histories together, with the same grid, spacing and push size. Use all groups in 69. Make each recorded Q12 signal a point by subtracting its own mean over times 10,000 through 15,990 after the last push. The 600 samples are the coordinates. Use root mean square distance, the square root of the mean squared sample difference. Repeat using central magnitude and the window from 4,000 through 9,990. Do not fit a frequency or rotate signals for best agreement.

For each pair of push positions, hold the other two signs fixed. This gives 24 faces of the four-dimensional sign cube. Label negative and positive by 0 and 1, respectively. Predict each physical fourth corner by

```text
X̂11 = X10 + X01 − X00.
```

The prediction uses three separately evolved signals. The field equations do not impose this identity on the fourth. For each face use the two vectors X10 − X00 and X01 − X00. Divide the prediction error by the mean of their lengths. Measure their cosine and the absolute difference from cos(2π r m), where r is the nominal spacing in periods and m the number of positions between the pushes including one endpoint. A zero edge leaves both tests unresolved. A quarter period predicts a right angle for adjacent positions and opposite vectors two positions apart.

## Dimension and controls

Subtract the group mean waveform and take singular values. Report the smallest dimension accounting for 99% of the squared variation and the fraction in the first and first two directions. Compare with exact synthetic full, half and quarter turns. Also add an explicit interaction to one synthetic face to check that the fourth-corner test can fail.

For the physical weak pushes require every face to have relative error below 5% and cosine error below 0.10. Require dimension two for the quarter period, one for the full and half periods. The primary comparison is late Q12 on all available grids. Report whether both alternate probe and window choices agree. Repeat the same thresholds with stronger pushes. No fitting on the fourth point is allowed. The same points occur in many faces. This is a structural test, not 24 independent trials.

As a check on clock dependence, circularly permute all 600 samples together by 11 places. This should leave all Euclidean measurements unchanged. Then shift each history independently by 11 times its zero-based index in lexicographic sign order, with negative before positive. This deliberately disturbs synchronization. It is a data manipulation, not a new physical evolution. The common permutation and the Euclidean distance are mathematical choices. The approximate plane, angles and agreement with separate launches are measurements.
