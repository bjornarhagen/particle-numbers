# 125 · Does winding determine the final shape?

**Yes for all 6,203 protected cases tested, up to an overall angle.** Each exact discrete continuation converges to a circle of arrows of equal length. Moving by one site rotates the arrow by exactly the same angle in the limiting shape. The winding determines both the step and the length once the grid is fixed.

| Source | Decisions | Zero winding | Nonzero, extremum test passed | Required second test |
| --- | ---: | ---: | ---: | ---: |
| 115 checkpoint boxes | 58 | 26 | 11 | 21 |
| 119 exact launches | 4 | 3 | 1 | 0 |
| 121 exact launches | 4 | 0 | 4 | 0 |
| 120 individual blocks | 7 | 3 | 4 | 0 |
| 120 assembled cases | 6,130 | 767 | 5,363 | 0 |

The assembled cases count bounds by family, total length and winding. They are dependent decisions, often covering many arrangements. The 115 cases start from specified two-layer boxes. For the other cases the exact launch to the protected box is included via the upstream integer replays. Each decision applies on its own grid. This result does not establish a limit as the mesh changes.

For example, A and B of [119](../119-launch/) shared all six-slot counts. A converges to a single unit vector repeated around the ring. B converges to one full turn in 3,456 equal steps. Its squared radius lies between .9991538405 and .9991538408. The proof leaves the final direction at the first slot unspecified.

## From a protected integer to a limiting wave

The [115 certificate](../115-protect/) prevents every future crossing of zero on a specified **discrete** wave grid. By itself this leaves several questions open. Can the radius retain a permanent dip? Can the phase increments between neighbors settle to different values? Can the entire field keep rotating slowly?

The [proof](PLAN.md) gives sufficient tests for all three questions. When they pass, the field converges to

    u(j) = ρ exp(i(α + 2πm j/n)),
    ρ² = 1 − 4 sin²(πm/n)/h².

Here j is the site, n the number of sites, h their spacing and m the protected signed winding. The total angle change around the ring is 2πm. Every step eventually contributes an equal share. The global angle α settles to some value which the winding does not predict. Convergence is exponential after a possibly long transient on this fixed grid. The proof gives no uniform rate or estimate of the waiting time.

1. Damping and the bounds of 115 force the speed to tend to zero. Thus every possible limit shape solves the stationary equation. A lower bound on how far the polygon stays from zero restricts which solutions can occur.
2. In a stationary solution the signed area of the triangle from the origin to two neighboring sites is constant along the ring. Combining this fact with the equations at the largest and smallest radii can force those radii to agree. A second test bounds how much a local energy expression can vary around the ring. It can rule out a persistent dip even when the first test is inconclusive.
3. A uniform twist has one free direction, its overall angle. All the other perturbations shrink under a sufficiently long fixed sequence of steps near the twist. The changes of overall angle then have a finite absolute sum. This last step rules out indefinite drift.

## Why winding alone is insufficient

The [controls](controls.csv) test three different objections. The first two use explicit formulas.

* Alternating radii 1/5 and 4/5 at 120° steps make a stationary two-turn field on a six-site ring. Each chord stays away from zero. Its spacing h = 5/2 falls outside the theorem.
* At h = 1 a uniform one-turn twist on eight sites has a negative energy curvature. The variation in the [plan](PLAN.md#tests-and-attempted-counterexamples) gives (7√2−11)/2 per unit length. Indeed the squared differences have mean 5(1−cos(π/4)), the radius term gives √2−1 and the cross term gives −2. The characteristic polynomial at 1 for a negative Hessian eigenvalue μ has value d²μ < 0 and a positive leading coefficient. It therefore has a real root above one, including at d = 1/40 and γ = .06. This is a growing **linearized** perturbation.
* The third test gives an exact stationary one-turn field with unequal radii and **acute** bond angles. On 18 sites at h = 1, one vertex radius is below .319 and the opposite radius is above .978. A uniform one-turn twist exists on the same grid. The nonuniform example has energy above 1.2398, well outside the crossing threshold of about 1.1495 used by the certificate.

For this last example we verified a selected numerical candidate on a square of radius 10⁻¹² around its initial coordinates. The interval bounds give a contraction factor below .000086 and a center correction below 1.3 × 10⁻¹⁶. The map therefore takes the whole square into itself and has a fixed point there. The [shooting argument](PLAN.md#tests-and-attempted-counterexamples) explains why this fixed point gives an exact solution and how the coordinate signs force its winding. The independent arithmetic checks passed.

## Reproduction

Run `python run.py 125` at the project root. Run `python -B experiments/125-limits/check.py --details` for the independent arithmetic checks. These assume the upstream certificates, including the full trajectory replays where applicable. Study 115 starts from boxes around pairs of layers. The exact launches and assemblies of [119](../119-launch/), [120](../120-exact/) and [121](../121-decks/) begin at their specified pulses.

In [tests.csv](tests.csv) the flags use rational decisions. The displayed decimal coefficients are rounded for reading. `protected` records the earlier certificate and `converges` records the new result. A zero flag means the test did not certify the claim. `extremum` and `second` report individual tests. Zero winding has a separate proof. `radial_lower` and `radial_upper` bound the **squared** limiting radius when certified. They use sin(x) ≤ x and sin(x) ≥ x−x³/6, respectively, with outward bounds on π. The interval endpoints in [shooting.csv](shooting.csv) are integers in units of 10⁻³². The controls table gives exact rational endpoints, including upper bounds on each row sum in the contraction test.
