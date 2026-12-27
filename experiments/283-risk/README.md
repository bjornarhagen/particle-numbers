# 283 · Two directions leave mistakes even on average

**Randomizing the two directions still leaves a positive error floor.** Draw a normalized pure d orbital uniformly from complex rays in five dimensions. Fix one great circle. Measure all five angular momentum probabilities along each chosen direction. The second direction may use the first results. Ask whether the wave turns twice in magnitude or makes no net turn.

There are constants η>0 and p>0 such that every measurable two-setting strategy has

    Pr(wrong answer and minimum field magnitude on the circle ≥η) ≥ p.

The same uniform lower bound p therefore holds after conditioning on this one gap class. This uses a single distribution of states for all strategies. The conclusion works with exact probabilities. It also covers independent shots on identical copies, since a strategy given exact probabilities could simulate the shots.

We have **no numerical value** for the uniform p or η. In particular, this does not establish a large error rate or address every prescribed minimum magnitude. It is a result for these angular momentum measurements.

## Why isolated counterexamples would have been insufficient

[273](../273-twoaxes/), [278](../278-oblique/) and [279](../279-perpendicular/) gave pairs with opposite answers and identical measurements. An isolated pair could have probability zero. The extra step here is to show that whole neighborhoods of states with either answer lead to overlapping data. Both contribute positive probability density throughout a common box of measurements.

The [proof](PLAN.md) keeps the first list fixed while the second direction varies. It includes the limit of two nearly identical directions, rescaling their differences before any division becomes singular. Compactness first gives one neighborhood of first lists that works across all second choices. A second compactness argument covers the possible first directions. We integrate these bounds using the same uniform state distribution, which gives uniform relative phases and a uniform distribution of first probabilities on their simplex.

## One fully specified example

On the equator, use first +z and then −x. Here are two coefficient vectors in the [270 convention](../270-dipole/PLAN.md#coordinates-and-the-ellipse), before dividing both by √229/5.

    A = (1,          1, 3√6/5, 1, 2i)
    D = ((−3+4i)/5,  1, 3√6/5, 1, (8+6i)/5)

Both give the same two lists in decreasing order of the outcome,

    (25,25,54,25,100)/229,     (109,500,606,500,1949)/3664.

A winds −2 and D winds zero. Their field magnitudes stay above 1/32. The inverse phase derivative bounds at A and D are 7099/450 and 11221/450 respectively in the coordinates of the proof. Both are below 64. Small boxes around these readings give an explicit error mass above 2⁻¹⁸³ at minimum magnitude 1/64 for **this fixed pair**. It is a conservative existence estimate, separate from the uniform result.

## What changes with three settings

For any fixed positive minimum magnitude, an adaptive three-setting procedure can reach arbitrary confidence uniformly over that class with enough independent copies. A choice from [272's finite menu](../272-adaptive/) separates the two answers within some common probability tolerance λ>0. With M copies per setting, measuring all five probabilities at each of the first two and one probability at the third gives a mistake bound of 11/(4Mλ²). We have no explicit λ or practical sample size. The menu has 96,601 candidate directions, of which one is used after the first two lists. No statement about finite shots follows for vanishing gaps.

## Checks

All eight [phase coefficients](stars.csv) and nine [controls](controls.csv) passed both implementations. The coefficients are divided by √6. Replacing the last component of A by real 2 makes the derivative singular as forecast. All 251 nonempty minors of the initial two-setting rotation at t=1/2 are nonzero, while t=1 has 40 vanishing minors. Run `python -B check.py --details` here. These computations test the identities and example. The uniform risk statements require the analytic argument.
