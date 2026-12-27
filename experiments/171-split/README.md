# 171 · One pulse loses the turn, two keep it

**The split survived refinement and a change of solver.** Our best numerical evidence points to the placement of pulses inside each occupied block. We predicted that accurately transporting the fast part of the wave would restore the missing turn. It improved the early field estimate and left the winding difference intact.

In [160](../160-binary/) a binary approximation to the [156 harmonic launch](../156-persist/) gave zero turns at time 24 on one grid and −1 on another. Both used the same 72 blocks. Each occupied block contained either one pulse or two half-width pulses. The second calculation also doubled the number of grid points. Here we change the geometry and the resolution separately.

## Holding the launch fixed

Each pulse has the same quintic profile. Stretching two copies to fill fractions λ and 1−λ of a marked block preserves the entire continuum histogram of velocities. It also preserves the initial energy and the amount of impulse per block. λ=0 denotes one whole pulse, λ=1/2 two equal pulses.

C uses the original centered update. D integrates the initial velocity exactly along a characteristic interval and uses a different time and space grid for subsequent updates. Both still approximate the nonlinear equation. The [plan](PLAN.md) gives all seven methods and their predictions.

| Pulse layout | Sites per block | C turns | D turns | Maximum distance between C and D at time 24 |
|---|---:|---:|---:|---:|
| One | 256 | 0 | 0 | .000437 |
| Two equal | 256 | −1 | −1 | .000234 |

Distances here are rounded up on the 576-site comparison grid. Both methods also agreed on the integers at 128 sites per block. Relative to the finest D comparison, errors at times 2 and 24 decreased from 64 to 128 sites per block in all eight comparisons.

Even at eight sites per block all seven methods gave zero on the single pulse. In particular Z removes the explicit fast wave and evolves only the remainder with the centered update. The sum of three early maximum errors fell from .483 for C to .106 for Z and .165 for D. We predicted −1 for both Z and D, and −1 on the finer C and D grids. All those predictions failed.

We also predicted that shifting the rounding threshold used to select the 16 occupied blocks would change at least one single-pulse result. All three shifts retained zero turns under both C and D at both tested resolutions. By contrast, all six unequal splits in eighths of a block gave −1 under both methods at 128 sites per block. This includes both orders of splitting 1/8 versus 7/8. We have not tested arbitrarily small splits.

## Where is the difference in frequency?

For a further test, exchange bands of the initial velocity between the one-pulse and two-pulse runs. The hybrid velocities can have different energy and histograms. Use C and let K be the highest exchanged frequency, in cycles around the ring.

| Frequencies exchanged | Start from one pulse | Start from two pulses |
|---|---:|---:|
| None | 0 | −1 |
| 0 through 2 | 0 | −1 |
| 0 through 36 | −1 | −1 |
| 0 through 72 | −1 | 0 |
| 0 through 144 | −1 | 0 |

These results agreed at 64 and 128 sites per block. Exchanging only the first two harmonics also exchanges their cubic phase statistic. Each original integer stayed the same. Extending the swap to 36 cycles changed one answer. At 72, one cycle per block, both answers switched. This implicates frequencies beyond the two smooth harmonics. It leaves open whether a single band suffices or several bands must interact.

## What the last recorded changes tell us

At the finest resolution the single pulse **did reach −1**. Both solvers last recorded a return from −1 to zero at about time 9.23. For two equal pulses the last recorded transition was from −2 to −1 at about 6.51. The difference involves the loss of a turn, even though the single pulse eventually looks almost constant.

The solvers disagreed on the number of recorded changes at that resolution. C recorded 28 and D recorded 24 for the single pulse. For two pulses they recorded 21 and 19. Opposing transitions inside a single observation interval can cancel. Neither the number of exact zeros nor the continuum winding follows from this grid test. The later readings are at a finite time. The [continuum guarantee for large block counts](../168-scale/) is far from 72.

See the [126 trials](trials.csv), [time samples](samples.csv), [recorded transitions](events.csv) and [28 interventions](interventions.csv). The `eighth` and `quarter` columns give the numerators of the split and rounding fractions. Run `python run.py 171` to regenerate the tables. Run `python experiments/171-split/check.py --details --replay` for independent trajectories and angular counts. Omitting `--replay` audits the scores conditional on the trajectories.
