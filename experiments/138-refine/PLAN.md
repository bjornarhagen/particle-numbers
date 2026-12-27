# 138 · What does the last gain depend on?

[133](../133-mesh/) established an exact grid disagreement. The coarse wave lost a turn and recovered it. The finer one only lost it. Test whether the **leading error in the wave's spatial operator** can move that last gain from one grid to another. Then test a conditional route to a continuum conclusion. The predictions here precede scoring. Earlier grid results motivated the choice of masks, late times and neighborhood.

## Same launch, different propagation

Use the length 216, 27 slots, smooth pulse, speed, integral normalization, unit initial field, initial velocity i s and damping γ = .061 in [133's plan](../133-mesh/PLAN.md#hold-the-launch-fixed). Write the continuum equation as

    u_tt + γ u_t = u_xx + F(u),    F(u) = (1−|u|²)u.

Use the following masks in a common coordinate frame. The original A has been translated back by 17 slots.

| Name | Marked slots |
|---|---|
| A | 0, 7, 10, 12, 16, 18 |
| P | 0, 7, 10 |
| J | 0, 7, 10, 11 |

Take q sites per unit distance at x = (j+1/2)/q and r steps per unit time. Write h = 1/q, d = 1/r. The first method L uses the [centered update](../115-protect/PLAN.md#the-recurrence) and the two initial layers of 133, changing only the spatial operator from Δₕ to

    Dα = Δₕ − α h² Δₕ² /12,
    Δₕ uⱼ = (uⱼ₊₁−2uⱼ+uⱼ₋₁)/h².

Acting on a smooth mode of fixed wavenumber κ its eigenvalue is

    −4 sin²(κh/2) [1 + α sin²(κh/2)/3] / h²
      = −κ² + (1−α) h² κ⁴/12 + O(h⁴ κ⁶).

Thus doubling q and replacing α by 4α−3 matches the leading spatial error. This neither matches high frequencies nor assumes that the pulse is smooth to arbitrarily high order. It is only twice continuously differentiable at its joins. The second method R integrates the first-order system for (u,u_t) by classical fourth-order Runge–Kutta, using the centered seven-point spatial second derivative with coefficients (2,−27,270,−490,270,−27,2)/(180 h²).

## Runs

For A and P run every row of this table. Also run J with R at q = 32 and 64. Run through time 120. Keep failures.

| Method | q | r | α |
|---|---|---|---|
| L | 8,16,32,64 | 5q | 0 and 1 |
| R | 8,16,32,64 | 2q | unused |
| L | 8 | 40 | 1/4,1/2,3/4 |
| L | 16 | 40 | −2,−1,0 |

Record the winding of the spatial polygon at times 42 and 120. Search space-time cells between these times for **all** bilinear zeros, counting both signs. Declare unresolved numerical degeneracies. Check the net change against the two polygon readings. For each zero give the two coordinates by bilinear interpolation. Count a gain as +1. Compute energy at 120 by the sum over grid points, multiplied by h, of

    |v|²/2 + |(uⱼ₊₁−uⱼ)/h|²/2 + (1−|u|²)²/4

using the native velocity for R or the centered time difference for L. Also record the terminal minimum vertex magnitude. In a local window compare fields directly, without aligning their phases. Use the four nearest spatial samples for cubic interpolation to x = 42, 42.5, …, 46 at t = 42, 42.25, …, 47. The maximum magnitude of the difference on these 189 probes measures field disagreement.

## Predictions and controls

1. Reproduce P and translated A from the integral calculations of 133 on C₂ and F (r = 40, q = 8 and 16, α = 0). Require every late event coordinate within 10⁻⁷ and the same signs and counts. For A also check F₂ (r = 80, q = 16, α = 0). If a replication fails, distrust the comparison.
2. For both A and P predict one late loss, no gain and winding −1 at 120 for L with α = 0 at q ≥ 16 and for L with α = 1 and R at **every** q in the first two rows. Expect energy below .88 for all these cases. For the three methods at q = 64 expect the span of the loss times and positions separately to be under .03. For each method expect probe disagreement between q = 32 and 64 to be smaller than between 16 and 32. The hypotheses concern these finite runs only.
3. At r = 40 compare q = 8 with α = 1/4, 1/2, 3/4 against q = 16 with α = −2, −1, 0 respectively. Predict identical signed late sequences within each pair, and a smaller field disagreement than between the two α = 0 runs. Predict that the first matched pair shows a gain and the last does not. A stronger test requires the matched fine run to be the closest in field among the three candidate fine runs. Score every pair even on failure. No fitting after seeing which operator produces a gain.
4. For the R runs at q = 32,64 predict A and P agree on the probes to 10⁻⁸ and J differs from P by over .001 in at least one probe per grid. For every method and grid record A versus P differences to compare the sizes of numerical precursors. The continuum backwards cones in the window reach only [−5,93]. The next marked interval of A starts at 96. J starts a new one at 88. Thus the continuum fields of A and P agree throughout this window by finite propagation, while J has room to differ. Related grid cells may still depend on different marks.

Record `trials.csv`, `events.csv` and `local.csv`. Compute in binary64 and check independently with a rearranged evaluation of both methods under `--replay`. The default checker verifies table consistency, comparisons against archived 133 and the controls conditional on recorded numerical measurements. These runs carry **no rounding enclosure or infinite-time guarantee**.

## The continuum inference to check

Give a proof for the **original** centered scheme, α = 0, with d/h ≤ .8. Use the error energy of [119](../119-launch/PLAN.md) and spatial interpolation to show convergence of the field and its piecewise first derivatives on fixed time intervals. Only continuous third derivatives of the solution should be needed. Test the extra hypotheses one must add for the following deductions.

* On a closed time strip with no boundary zeros and only simple interior zeros, bilinear zeros should eventually agree with continuum zeros in number and sign, with positions converging.
* If continuum energy ever drops below .88, the continuum and all sufficiently fine centered grids should have a common permanent winding. Use the midpoint barrier of [115](../115-protect/PLAN.md). For this length, a profile reaching zero and returning to radius .9 costs at least √2(.9−.9³/3) > 1.04 × .88. Staying below .9 everywhere costs still more.

A grid estimate below .88 cannot establish that premise. State separately what evidence would turn either conditional result into an assertion about this particular launch.
