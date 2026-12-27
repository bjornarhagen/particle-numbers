# 214 · Why short, tall pulses can change the order

**Reaching three turns clockwise costs a peak at least proportional to the inverse RMS tolerance.** Peaks at that rate also suffice for every finite sequence of one-turn changes from 0 to −1. This holds for purely imaginary changes to the initial velocity in [156](../156-persist/), even with an extra half-order penalty on high frequencies in the construction.

For example, compare two possible histories.

| Sequence | Winding after each step |
|---|---|
| − − − + + | −1, −2, **−3**, −2, −1 |
| − − + + − | −1, −2, −1, 0, −1 |

Five spatial zeros can carry these signs in different time order. The first history needs an increasingly tall perturbation as the allowed RMS tends to zero. The lower bound here does not apply to the second.

## What the bound measures

Add i b(x) to the initial velocity. Let A be the peak absolute value of b, η its mean absolute value, and ε its RMS. The [necessity proof](PLAN.md#necessary-cost-without-a-peak-cap) gives positive constants c₀, ε₀ such that

    ε≤ε₀ and Aη≤c₀  imply  W≥−2 whenever winding is defined.

Since η≤ε, the first history under a sufficiently small RMS budget ρ requires A>c₀/ρ. Concentrating all the change into an even smaller fraction of the circle can also make η too small. The argument keeps the factor Aη when differentiating the incoming waves. On the curve where the real field vanishes, the resulting error stays too small to reverse the [ordering restriction](../209-curvature/). This conclusion permits nonisolated zero sets.

## How the construction pays that cost

1. Use a weak smooth change to make the two incoming paths convert imaginary motion into real forcing at slightly different rates. [199](../199-imaginary/) supplies the two adjustable parameters. The sum of their signed conversion integrals is set to ρ.
2. On a much smaller spatial scale, arrange the required alternating spatial signs and cancel the real graph's original curvature. With conversion only ρ, the cancellation calls for a velocity of order 1/ρ. A further small adjustment encodes the exact time rank of each zero.
3. Taper the large velocity very slowly on a logarithmic scale, then compress the entire profile into a short region. The taper controls the half-order penalty by [198](../198-regular/). Compression lowers the RMS.

The [budget and limiting argument](PLAN.md#spend-the-budget-in-order) give A≤6/ρ and normalized half-order norm at most ρ for every sufficiently small ρ. The smallness condition can be chosen independently of the finite walk. The profiles and final widths can depend on it. Time gaps may be arbitrarily short. The construction uses the true event coordinates of the weakly changed background. It gives no frequency cutoff, time resolution or optimal numerical constant.

## What the exact checks found

The [cost bounds](costs.csv) put the squared limiting background norm ratio below .796 and the leading curvature coefficient below 5.442 in absolute value. The planned taper length 2¹⁴ρ⁻⁴ passes the symbolic estimate and all 18 sampled tolerances. Halving it or using 2¹⁴ρ⁻² failed the same sufficient estimate on every sample. Those failures do not prove that shorter tapers cannot work. In the power comparisons, a pass means the tested product tends to zero.

All 2,359 [rank tests](walks.csv) reconstructed the specified order. Reversing the rank correction reversed it, with reversal vacuous in the single-event case. In the synthetic control omitting curvature cancellation, none reached positive winding. Of the requested histories, 1,730 did. For example `++---` became `--++-`. The uncanceled negative quadratic time shift puts large absolute spatial labels first, overwhelming the small rank adjustments. The outer pair has negative orientation, the next pair positive, and so on.

The exact checks concern coefficients and ordering of the limiting profiles. The continuum statement requires the [proof](PLAN.md) and its cited trajectory and tangent checks. Run `python run.py 214` to regenerate and `python -B experiments/214-peak/check.py --details` for independent rational verification.
