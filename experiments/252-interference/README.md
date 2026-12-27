# 252 · Interference across gaps

**Even two groups of samples that never interfere directly can have a unique relative phase.** The reason is the known limit on the frequencies in the wave. At enough positions it rules out independent phase changes in the two groups.

Take equally spaced samples around a circle, and suppose the complex wave contains frequencies −d through d. For each point read its intensity. The table gives the smallest sample count that always recovers the wave up to one common phase with the specified extra readings.

| Additional measurements | Minimum number of sites | Example with d=4 |
| --- | --- | ---: |
| Two interference readings per neighboring pair | 4d−1 | 15 |
| The same for all pairs at most L steps apart, counting either way | max(2d+1, 4d−2L+1) | 13 at L=2, 9 at L=4 |
| Directed angular current at each point | 4d+1 | 17 |

The [proof and lower examples](PLAN.md) apply to one arbitrary trace. The instruments assume identical preparations, known intensities and orientations, and exact readings. For a pair with values f and g we use |f+g|² and |f+i g|². Each alone can fail. A real sum cannot distinguish a wave from its complex conjugate. A quarter turn alone can miss sign changes in a real wave.

## How the phase crosses a gap

At a zero there is no phase to pass along. For example, with seven points and d=2, let points 0 and 2 be zero and all the others be nonzero. Point 1 has no direct interference with another nonzero point if only neighbors are measured.

Suppose two candidate waves f and g fit all the readings. With h one step around the circle, form

    W(θ) = f(θ)g(θ+h) − g(θ)f(θ+h).

At each site W vanishes. With neighboring nonzero values, interference forces the two ratios g/f to agree. At a zero both fields vanish. But W has degree at most three in this example, because its two extreme frequencies cancel. Seven zeros force it to vanish everywhere. Moving the grid a little avoids every zero of f. All seven shifted ratios now agree and the frequency limit gives the same relation everywhere.

For longer reach L, separating the samples into groups takes longer runs of zeros. Two successive missing points force a double zero of W. These extra zeros explain the lower sample counts in the table.

## Tests

The [driver](interference.py) and [independent checker](check.py) agree on [28 counts](thresholds.csv), [800 ambiguity tests](witnesses.csv) and [eight Fourier controls](controls.csv). Both count predictions passed.

| Degree | Sites with neighbor readings | Possible nonempty supports | Disconnected |
| ---: | ---: | ---: | ---: |
| 2 | 7 | 99 | 70 |
| 3 | 11 | 1,486 | 1,419 |
| 4 | 15 | 22,819 | 22,698 |

Here a support is the set of nonzero sites. Each pattern counts once. The counts give no probability for a random wave. At the threshold, every disconnected support passes the polynomial test. The `sufficient` column counts all supports where the number of zeros with multiplicity alone settles the question. A connected support can already be settled by the pair readings. The `unresolved` column counts disconnected cases where the multiplicity test alone falls short.

The ambiguity tests checked every smaller sample count through degree eight. The `pairs` column counts the pairs tested. In the two-run construction `separating` counts pairs that detect the change if the reach increases by one. For current, real fields can have equal intensities at all the sampled angles with zero current everywhere. In a separate test with 625 pairs of small complex integers, dropping either interference reading left 61 groups of identical readings hiding different products. Keeping both left none.

## What can be recovered on a sphere?

In the [ideal model of 247](../247-phaseviews/), use d=n−1 for shell n≥2. Choose a radius where every radial factor is nonzero. The sample counts above on each of 2n−1 great circles suffice when no three planes share an axis. Fewer planes can fail even with full traces. All meridians together can fail, as can the six special planes in shell three.

For current the sample count also holds for arbitrary distinct angles. If a guarantee must cover **every** placement, one fewer site per circle can fail even on any finite number of circles. A common set of auxiliary planes supplies the bad sample positions. This leaves open whether joint designs can save samples by choosing the angles carefully.

For normalized states each fixed sufficient design also admits a linear bound on the phase-adjusted error in terms of the reading error. The [argument with rank-two matrices](PLAN.md#stability-at-fixed-dimension) gives existence. It supplies no numerical error budget. The constant can depend on the planes, sampling, radius and dimension.

Run `python run.py 252` to generate the data. Use `python -B experiments/252-interference/check.py --details` to check the saved tables.
