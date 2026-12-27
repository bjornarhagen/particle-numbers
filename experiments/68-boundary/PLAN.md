# 68 · Which integer can be predicted without seeing the core?

After seeing [59](../59-recheck/) we chose six intervals with appearances, disappearances and crossings. The unmodified fields provide known checks. The modified interiors and the annular forecast are new. Set these rules before running them.

## What is algebra and what is being tested?

Suppose p positive and m negative events can be combined by pooling observations. Regard (p, m) and (p + 1, m + 1) as equivalent. Every class then has integer label p − m, and pooling adds the labels. This is algebra. It does not tell us which physical events can be paired, whether a given equation realizes that rule or whether zero means empty.

Measure a closed path's integer by oriented crossings of the positive real ray in the complex field. No labels for individual objects enter this measurement. For a continuous interpolation with only simple interior zeros and none on the path, the boundary degree equals the sum of their local signs. Predict the surplus N of positive over negative zeros, at least |N| zeros in total and a total of the same parity as N. We will test these predictions against direct interior root finding. A failure with resolved data would challenge the implementation or assumptions. Agreement alone would not discover an integer law of nature.

## Inputs

Use the launches of [59](../59-recheck/PLAN.md) on its shifted main and fine meshes (h = 1/8 or 1/16, time step d = h/2). Each observation square has half-width 5. Its center is the given shift plus 59's offset (0.31 h, 0.17 h). Left winding is positive.

| ID | Right winding | Speeds | Offset b | Start | Center shift |
| --- | --- | --- | ---: | ---: | --- |
| A | −1 | 0.75, 0.75 | 0 | 5.5 | (0, 0) |
| B | −1 | 0.75, 0.75 | 0 | 8 | (0, 0) |
| C | −1 | 0.75, 0.75 | 0 | 10 | (3, 0) |
| D | +1 | 0.97, 0.97 | 0 | 5.5 | (0, 0) |
| E | +1 | 0.97, 0.97 | 0 | 8 | (0, 0) |
| F | +1 | 0.972, 0.968 | 0.25 | 8.5 | (0, 2.5) |

Each window lasts one time unit. Initialize a box of half-width 36 and evolve to each start with 59's code. Every measured point lies within 10 + h along each axis. At most 22 more units and one initial stencil can affect it. At the start consider three interiors. Keep one as found. On the other two add to **both** current and previous layers the same smooth localized disturbance with either sign,

```text
± 1.4 max(0, 1 − (x² + y²)/2.75²)³ [sin(2.3x + 0.4y + 0.3) + i cos(1.9y − 0.6x + 0.7)].
```

Here x, y are measured from the shifted center. No root signs or counts are assigned. These are new initial data at that instant. They need not have the earlier collision as their history.

## Forecast and failure criteria

1. Give the forecast only the two initial layers at points whose maximum absolute coordinate relative to the square center is between 3 and 7 inclusive. Fill all other entries with missing values. Advance with an independent implementation of the nine-point equation. One stencil reaches at most h in each direction, hence this ring suffices through one time unit. Make one forecast per window and grid **before** evolving the three interiors. Require every forecast edge value to be finite and within 10⁻⁹ of its independently evolved counterpart.
2. At the start count positive-ray crossings counterclockwise along the square. Between steps, use both triangulations of the complex values on the sides traced in time as in [54](../54-transport/). Accumulate the signed changes. Compare with the direct crossing count at every step. Flag a chord, including a diagonal, if it approaches zero within 10⁻⁸. Record unresolved cases and comparisons to which they apply. Require agreement for both triangulations whenever resolved. Different numbers of cancelling side crossings need not imply different net changes.
3. Independently evolve each full interior. In every cell use [59's bilinear test](../59-recheck/confirm.cpp) to identify roots and their signs from the Jacobian. Any ambiguous cell makes that interior reading unresolved. Compare the signs, minimum count and parity with the forecast at **every** resolved sample. Report coverage separately for start and strictly future readings.
4. Require at least one nonzero forecast change captured by both grids, so constant-in-time predictions can fail. Look for a strictly future time at which identical annular inputs give different unsigned counts with the same signed count, for the same window and same two interiors on both grids. This would rule out any deterministic prediction of the exact count from those inputs in this test. Keep all failures and ambiguities.

These are predictions for the stated finite-difference rule and the bilinear spatial interpolation. The duration depends on the numerical stencil. Counts alone cannot track an individual root through a collision.
