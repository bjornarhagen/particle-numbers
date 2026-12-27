# 144 · Why did two opposite zeros appear together?

In [138](../138-refine/) the finer grids revealed two unplanned zeros around x = 116. Both occurred at the same recorded time. The net winding missed them completely. This test separates three issues. Why can the events come in opposite pairs? How close is the calculation to the boundary where the pair disappears? Can shifting the grid split their times? These forecasts use the measured locations in 138, so the q = 64 baseline is a replication.

## Local symmetry

Use [138's physical launch](../138-refine/PLAN.md#same-launch-different-propagation), γ = .061, the integral normalization with the same background when deleting marks, spatial spacing h = 1/q and the original centered operator α = 0. Retain the length 216 unless explicitly shortened. Positions now have the form (j+s)h, shifted by a fraction s of a grid step.

| Label | Marks | Domain |
|---|---|---|
| A | 0,7,10,12,16,18 | [0,216) |
| B | 10,12,16,18 | [68,164) |
| C | 12,16,18 | [68,164) |

The short ring uses the original physical slot coordinates modulo its own period of 96. For |x−116| ≤ 1 and 42 ≤ t ≤ 43 every backwards cone in the continuum lies in [72,160]. Thus the continuum fields on A and B coincide there. On B the entire initial profile is even about 116. For any t at which a regular zero appears at x ≠ 116 in the window, there must be another at the reflected position with reversed sign. A zero on the axis would have u_x = 0.

In the discrete equation the first fact is no longer guaranteed. Deleting far marks can influence the window through the stencil. But B still has exact reflection symmetry for s = 0 or 1/2, even under bilinear interpolation. For s = 1/4, reflection gives a *different* grid at s = 3/4. C breaks the input symmetry within reach of the window.

## Use a squared coordinate to forecast the missing zeros

Write y = (x−116)². An even smooth field has a one-sided derivative with respect to y at the axis, equal to u_xx/2 there. If the two real vectors u_t and u_xx/2 at an axial zero are independent, a small even perturbation can move its solution smoothly in (t,y) through y = 0. Formally one can extend to negative y using the value and first y derivative at zero. At y > 0 both signs of √y give a zero. At y < 0 there is none. The smooth argument assumes transversality and smooth parameter dependence. It does not identify a continuum parameter with q, an integer grid size.

Use the first-order model for a numerical pair based on the [138 events](../138-refine/events.csv). At q = 64, run R gave y₀ = .0993555335363 and t₀ = 42.7102297591128. The ordinary centered run at d = h/5 gave y₁ = .0226521857441 and t₁ = 42.7931140096811. Use R as a surrogate limit. If the main correction in these variables scales as h², predict

    Y(q) = y₀ + (y₁−y₀)(64/q)²,
    T(q) = t₀ + (t₁−t₀)(64/q)².

This puts the boundary at q ≈ 56.23. A direct fit of separation instead of its square gives X(q) = √y₀ + (√y₁−√y₀)(64/q)². Compare the predicted signs of Y and X and the position errors where the model predicts a real pair. A secondary test changes only d to 2h/5. Attribute all the deviation of the corrected spatial run at q = 64 from R to a leading d² error. Add 3(64/q)² times the difference of that run (y₂ = .10199497, t₂ = 42.7079922602509) from (y₀,t₀) to the forecast (Y,T). This is a tentative extrapolation ignoring higher-order spatial effects.

## Runs and falsification

Use s = 1/2, d = h/5 unless noted. Search all bilinear cells with a root in the closed rectangle |x−116| ≤ 1, 42 ≤ t ≤ 43. Retain coordinates, sign, corners and any unresolved classifications. Use the signed orientation in (time, space) order. Check entire cells including possible opposite pairs. Report any event at a rectangle boundary.

* On B run q = 52,54,55,56,57,58,60,64,72,80. Also use s = 0 at 55,56,57,58. Predict no zeros below 57, then exactly a negative left and positive right zero at a common time, with |t−T| < .02 and |y−Y| < .004. Require time and reflected position discrepancies below 10⁻⁸ for these pairs. Expect the squared model to beat X in total onset decisions, reporting the replicate separately.
* On A take q = 56,57,64. Predict the same signed events and coordinates as B to 10⁻⁸. On C take q = 57,64 and predict none in this window. This deletion proves nothing about the necessity of each pulse separately.
* On B at q = 57,64 compare s = 1/4 with s = 3/4. Predict the same signs, locations reflected with sign reversed and times preserved to 10⁻⁸ **between** grids. Within each grid predict a time difference larger than 10⁻⁹ and smaller than one time step. This stricter prediction tests synchronization in the interpolation, distinct from equal integer counts per tick.
* On B at q = 54,56,58 use d = 2h/5. Predict the pair exactly when the secondary Y is positive, again with errors below .004 and .02 respectively. In particular predict that changing d alone opens a pair at 56.

## A second measurement at the axis

On symmetric grids of B at q = 55,56,57,58 with d = h/5 use the nearest two nonnegative distances from the axis. At integer time layers linearly fit the two complex samples as a+b y. Interpolate a,b linearly in time. In 42.75 ≤ t ≤ 42.9 solve a(t)+b(t)y = 0 for real y allowing **negative** values. Search |y| ≤ .02. Report all solutions. Require one solution for each run. Predict that its y has the sign of Y, with error under .002, and that the absolute sine between the real vectors ∂ₜ(a+by) and b exceeds .05. The negative extrapolation is a diagnostic of this fitted equation. A zero of this fit need not be a zero of a cell linear in x. Test that distinction explicitly.

Use binary64. Save `trials.csv`, `events.csv` and `probes.csv`. The fast checker verifies scoring, geometry and local equations conditional on the saved numerical trajectory. Require a separate `--replay` with independently evaluated steps and root counts. No rounding enclosure, continuum existence of this pair or permanent winding is claimed.
