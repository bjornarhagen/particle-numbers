# 96 · Three readings can hide opposite turns

**Two waves with identical launch statistics at every set of three offsets ended with opposite winding.** In [group 21](trials.csv), the phase made one clockwise turn around the first ring and one counterclockwise turn around the second. Both started at zero. All three grids and the shorter time step gave the same final integers.

The [predeclared test](PLAN.md) found **67 differences, 467 ties and 42 failed comparisons** in 576 settings. Each of the nine pairs of starting patterns produced at least one difference. This is a counterexample to predicting winding from the three-point distributions alone in this numerical family. It supplies no general rule for which wave ends higher.

## One example you can check

Number 24 slots from 0 to 23. Give the marked slots the same symmetric pulse. Subtract the mean velocity of the whole ring, then scale to root mean square speed 1.9. Use width 8 and damping .06. These are [pair 0](masks.csv), runs 294–307.

| Pattern | Marked slots | Starts of four consecutive marks | Winding at 320 |
| --- | --- | --- | ---: |
| A | 0, 1, 2, 3, 4, 5, 6, 8, 10, 11, 19, 21 | 0, 1, 2, 3 | −1 |
| B | 0, 1, 2, 3, 4, 6, 7, 8, 9, 11, 17, 22 | 0, 1, 6 | +1 |

Four adjacent marks already expose a difference. The number of starts with three consecutive marks is five in each pattern. The stronger match at **all triples**, including gaps and empty slots, is explained below.

| Measurement | A | B |
| --- | ---: | ---: |
| Each of h = 1/8, 1/16, 1/32 and the shorter step | −1 | +1 |
| Reflect the launch | +1 | −1 |
| Negate the launch velocity | +1 | −1 |
| Put opposite pulses half a ring apart | 0 | 0 |

On the finest grid the winding histories first differed at time 19.625. The last event was at 41.175. On the coarsest grid the first difference was at 16.6. The endpoints were more reliable than the event times.

Keep the same masks, shape, width and damping, and lower the strength to 1.6. Group 20 gives **+1 and 0**. The ordering reverses. Raise it to 2.6 instead and group 23 fails. The middle grid gives (+1, 0) while both other grids and the shorter step give (0, 0). Counting only the middle grid would have accepted a difference here.

## Exactly what matches

Pick a starting position uniformly around a ring. Record the three initial velocities there and at any two prescribed offsets. Repeat over all starts. A and B give **the same joint distribution** of the three readings. This allows arbitrary offsets and repeated positions. If the starting position is given too, the two masks are easy to distinguish.

For N = 2q slots choose one mark from each pair of opposite slots. Write bᵢ for occupancy and xᵢ = 2bᵢ−1. Then xᵢ₊q = −xᵢ. Every odd product of shifted x values averages to zero because shifting the entire product by q reverses its sign. For example, the frequency of three occupied slots at offsets 0, j, k is

    mean(bᵢ bᵢ₊ⱼ bᵢ₊ₖ) = [1 + C(j) + C(k) + C(k−j)] / 8
    C(j) = mean(xᵢ xᵢ₊ⱼ).

The other seven outcomes follow by replacing some of the b values with 1−b. Thus matching every pair count suffices here. For physical velocities, fix the position within the first slot. The two offsets fix the other within-slot positions and the two integer lags. The velocity at each point is a fixed function of its bit and its within-slot position. Averaging over the first position gives the same joint law for nonintegral offsets too. The same reasoning applies to uniformly sampled grid positions with grid offsets.

The [checker](check.py) enumerated the opposite-slot masks for q from 3 to 13, grouping rotations and reflections. There were no distinct pairs with matching pair counts for q below 12 in this construction. There were six pairs on 24 slots and three on 26. We used all nine. The checker verifies all eight binary outcomes at every pair of lags and finds unequal four-point counts in every pair. Consequently any translation-averaged cubic built from a common linear filter of the initial velocities also ties. A fourth-order distinction is available. We have not shown that a particular fourth-order statistic controls the dynamics.

## What held up and what failed

Use the [72 damped wave](../72-slips/PLAN.md), initially u = 1 and uₜ = i times the velocity. Each comparison fixes the slot width (8 or 16), [pulse](../89-homometry/PLAN.md#inputs-and-controls) (asymmetric seventh degree or symmetric quintic), damping (.06 or .16) and strength. The winding counts signed turns of the complex field as position traverses the ring. All endpoint statements stop at time 320.

| Strength | Robust difference | Robust tie | Failed comparison |
| ---: | ---: | ---: | ---: |
| .4 | 0 | 72 | 0 |
| .7 | 0 | 72 | 0 |
| 1.0 | 2 | 70 | 0 |
| 1.3 | 12 | 60 | 0 |
| 1.6 | 14 | 54 | 4 |
| 1.9 | 11 | 49 | 12 |
| 2.2 | 19 | 44 | 9 |
| 2.6 | 9 | 46 | 17 |
| All | 67 | 467 | 42 |

Of the 67 differences, 51 occurred on 24 slots and 16 on 26. There were 42 with asymmetric pulses and 25 with symmetric pulses. Damping .06 gave 61 and damping .16 gave six. All 42 failures occurred at .06. In 33 settings the final pair differed across the three grids. In 29 it changed when the time step was halved at the middle spacing. Twenty failed both tests. No run failed the individual winding, energy, charge or late stability checks.

Negating the velocity reversed the full signed winding history in all 1,152 middle-grid comparisons. Reflecting the continuous launch reversed every final winding. In 111 of those comparisons the net changes did not match tick for tick after reversing the sign. The sampling offset stays at .375h, so this test resamples the reflected wave.

The opposite-pulse control replaces bᵢ times the pulse minus its mean by xᵢ times the pulse, rescaled. Now translation by half a ring negates the velocity. Its effect on the evolving field is complex conjugation. Translation preserves winding while conjugation changes its sign, forcing zero. **All 1,152 controls kept zero winding at every step**, even though 936 registered positive and negative crossings together. Ordinary launches lack that symmetry because the sum at opposite positions varies across a slot.

## Did longer matching neighborhoods delay the difference?

For six pairs the shortest consecutive word with unequal counts had length four. For the other three it had length six. A bond after k updates depends on at most (2k+1)h of the initial ring. If this is shorter than (m−2) times the slot width, it cannot sample m slots. Every shorter local neighborhood occurs equally often in the two launches. The local terms in the winding sum must therefore give equal totals. **Every main-grid comparison passed this early bound.** It follows from the numerical stencil.

We also predicted that a pair matching through five slots would diverge later than one matching through three. Compare at the same ring size and physical settings. Use the first winding difference, even if temporary. If either pair never differed by 320, we cannot order both arrivals. No comparison lacked a resolved trajectory.

| Grid h | Six-slot pair later | Same tick | Earlier | Censored | Later among timed |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1/8 | 126 | 11 | 6 | 497 | 88.1% |
| 1/16 | 134 | 5 | 3 | 498 | 94.4% |
| 1/32 | 138 | 9 | 3 | 490 | 92.0% |

The pooled test cleared the target of 75% with at least 20 timed comparisons per grid. **Most comparisons were censored.** Reused masks and settings make the counts dependent. The 24-slot cases account for most wins. On 26 slots alone the six-slot pair was later in just 14/19, 14/22 and 14/22 timed comparisons. Changing ring size also changes the patterns. This is weak evidence for transfer to another ring. Across the 576 settings, 188 diverged at some point on at least one main grid, including 79 that passed all checks and ended tied.

## Numerical checks and data

All 8,064 launches passed the per-run checks in the [plan](PLAN.md). Paired velocities had identical sorted samples and matched energy. The largest saved Fourier power discrepancy relative to peak power was below 1.2 × 10⁻¹⁵. The maximum half-step energy accounting error was below 8.3 × 10⁻¹⁰ and the maximum absolute charge below 4.5 × 10⁻¹¹. The accounting includes damping and the measured discretization defect.

At each time step the winding agreed with the cumulative signed crossings on both triangulations of the spacetime grid. No edge or diagonal was flagged ambiguous at 10⁻⁸. The last recorded event in any run was at 56.675. From 120 through 320 the smallest [corrected distance](../95-chords/) from zero to a spatial segment exceeded .9066. At 320 the full angle sum and the sparse measurement at eight sites per slot agreed in every run. The sparse check uses the full field to certify that each intervening arc stays in the required half-plane. Agreement on these grids does not prove convergence of all event times or a result at infinite time.

Run `python run.py 96` to reproduce the trajectories or `python -B experiments/96-triples/check.py --details` to audit the saved results. [masks.csv](masks.csv) gives the geometry. [trials.csv](trials.csv) records each launch. Each group in [changes.csv](changes.csv) packs a tick followed by positive and negative counts on each of the two triangulations. [snapshot.csv](snapshot.csv) gives the sparse final phases in units of 10⁻⁸ radians.
