# 185 · Which side were the disputed probes on?

The exact interval of [176](../176-edge/) excludes the disputed binary64 bisection points of [165](../165-fold/). In particular two numerical implementations disagreed at row 114. Revisit those points directly.

Use the same exact grid launch as 176 and ten exact rational gains from rows 107 through 114 and 121,122 in [the sweep](../165-fold/sweep.csv). The interval proof does not extrapolate to these gains. It supplies the prediction. In the rectangle of 176 expect the row to have a gain and a loss on bond 2,938 if its q is above the critical interval, neither if below. In both cases predict a single gain on 2,939. This predicts the pair on 111 and **no pair** on 114. Test all three strips and the entire remainder of that rectangle. Classify only these points. This cannot establish that there are no other changes between them.

## Field enclosure

Use [176's rounding and energy proof](../176-edge/PLAN.md#discrete-error-budget) at p=256, σ=2⁻²⁵⁶. The launch is exact before the stated rounding. Carry only the field at each gain. The tangent, Newton method and changes in q have no role. Recompute the per-step disk and growth factor ceilings exactly as in 176. Require squared radii ≤16 and cumulative multiplier ≤2¹⁶⁰ through 1,940 steps. Then

    max |Uᵢ−Xᵢ| ≤ 3·2¹⁶⁰ (500 + 1,940 × .75 × 2,000) σ < 2⁻⁷²,

which closes the disk induction. The 128-bit control replaces σ in this same inequality by 2⁻¹²⁸. It should fail the 2⁻⁷² budget. Do not increase precision or weaken a sign target if the 256-bit attempt fails.

## Test timing as well as sign

Require the same three strips and endpoint and derivative signs as in [176](../176-edge/PLAN.md#one-crossing-and-the-count-on-each-side), except at tick 1,848. At that tick require the sign of D to agree with the predicted side. Use the same strict opposite-direction dot product tests. For the regular gain, and for each gain and loss where present, keep an exact dyadic time bracket of width at most 2⁻³⁸ ticks. Bisect an enclosing interval until that target is reached. If the midpoint sign cannot be resolved, use the two quarter points to try to retain the central half instead. If these signs also fail, report an unresolved timing estimate separately.

Where the pair exists, test the duration divided by **q−q★** against 176's limiting value, using its whole q★ enclosure. Predict the ratio in (4,400,4,420) and the two independent time roots in different cells in every such case. At the same points a naive duration of one tick from the two integer labels should overestimate the continuous duration by more than a factor of 1,000. The pair side and duration tests can fail separately.

Save `probes.csv` with gain, predicted side, sign margins, counts, time brackets, slope bounds and flags. Save the per-step budgets in `trace.csv`, the vertices of the three special cells in `nodes.csv` and the remaining counts in `cells.csv`. The fast check may use the stored envelopes and corner values. Full verification independently reconstructs each 256-bit trajectory and every exclusion. It also requires the complete 176 replay to use q★ for the predictions and duration ratios.
