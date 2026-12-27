# 160 · Which observation can distinguish the binary turns?

**For every sufficiently large N divisible by 36 and every positive M, three binary masks agree on all word histograms up to width M+1 but give three different continuum turns.** With the parameters from 153 the turns −1, +1 and 0 occur at time 3/2. With those from 156 they are permanent after a sufficiently late time. This uses the verified smooth certificates and the [uniform transfer proof](PLAN.md). The binary launches have new gains and physical slot widths. The statement does not identify the winding for the original launches on 27 slots.

We want to compare three marked rings that look the same to every short register. The [plan](PLAN.md) separates three questions. Which information do the words hide? Can a longer measurement recover it? Under what conditions does that difference actually predict the wave's winding?

## Same words, different large-scale velocities

Start with the two harmonics v = A sin θ + B sin 2θ where θ = 2πx/L. In the construction from [153](../153-odd/) use (A,B,G) = (5,2,63) and L = 2π. In the construction from [156](../156-persist/) use (2,1,27) and L = 8π. Here G is a raw multiplier, distinct from the root mean square velocity.

Cut the ring into N blocks. Each block contains M consecutive slots. Mark either all or none of them. The three arrangements are

* **Forward** uses cumulative rounding of the target occupied fraction 2/9 + 2v/G.
* **Reflected** reads those same slots in reverse.
* **Symmetric** repeats a pattern with blocks 0 and 4 occupied in every nine.

All three mark exactly 2N/9 blocks, and occupied blocks never touch. Every window through width M+1 fits inside at most two blocks. The counts of 11, 10, 01 and 00 at the block level are the same. At each offset inside a block those pairs determine every slot of the window. Thus even a complete histogram of words through that width is identical. This covers every retention factor and any number of registers whose entire shared input fits inside the window. Reflection also preserves the two-point autocorrelation at **every** lag.

## One same-site measurement

Center the bits by subtracting 2/9. At one site sum the most recent half ring to get H, and the most recent quarter ring to get J. Scale each by G/(2n) where n = NM slots. Repeat at every site and average H²J.

Why use two sums? The half-ring sum changes sign halfway around the ring. Even its whole distribution is symmetric about zero. Its third moment is exactly zero. The quarter-ring sum tells us which part of that longer interval we just saw. After reflection it becomes the other part, H−J, up to a common permutation of sites. Hence mean H²J changes sign under reflection. Shuffling the two readings independently would also give zero in expectation.

For the forward launch the limit of mean H²J is **−A²B/(8π³)**. The half-ring integral removes the second harmonic. Squaring it produces another second harmonic which can pair with the one still present in the quarter-ring integral. This explains the three-frequency product A²B. Reflection reverses its sign. The symmetric control has zero at both widths when N is divisible by 36.

The [readout bounds](PLAN.md#a-limited-readout-using-the-same-site-twice) separate the three values for N divisible by 36 and at least 2304, at every M. Inserting a small decay with retention 1−1/n² preserves the separation. For fixed retention 1/2, with weights normalized to sum to one over an infinite history, the mixed cubic difference between any two of these masks is at most 6 × 2^(−M−1). It can be tiny even when the other measurement has a robust sign. This last bound concerns the size of one statistic. It says nothing about the distinguishability of all possible exact readings.

## How the continuum comparison works

Put the smooth quintic slot pulse of [138](../138-refine/) in every marked slot. Its area divided by the slot width is 1/2. The initial velocity is iG(bit × pulse − 1/9). The three arrangements have the same distribution of velocities, the same energy and zero mean velocity.

The actual velocity is far from v pointwise. What becomes small is its integrated difference from v over intervals. At block boundaries the cumulative rounding error is below one block. Inside a block the integral can change by only a bounded multiple of its width. For the symmetric mask compare with zero instead, since every nine-block period balances exactly.

For any fixed time T the wave formula integrates the velocity over intervals. The nonlinear term adds a further integral whose size is controlled by the current field error. Iterating this estimate gives a field difference of order 1/N, with a constant depending on T. At a nonvanishing final profile this transfers the exact winding to all sufficiently fine block arrangements. Reflection gives its negative. The symmetric comparison stays at 1. The error bound is independent of M.

Energy requires a second argument. The fast part of the velocity and slope survives at first. Differentiating the wave formula shows that its extra energy at time T is its initial excess times exp(−γT), up to an error of order 1/N. The [proof](PLAN.md#why-the-extra-kinetic-energy-does-not-persist) controls the cross terms using the primitive of the velocity error. Given a strict protective energy gap, choose one late enough time T for the decaying term to fit inside half the gap. Only then increase N to control the remainder. No uniform convergence on the infinite time interval is required.

This order of choices matters. Increasing M by itself need not produce the smooth winding. Once N is large enough for the theorem, M can grow without limit. The common word width M+1 then covers at least a fixed fraction 1/N of each ring. The bound of 2304 concerns the readout only. It gives no numerical threshold for the continuum winding.

## Finite comparisons

All 48 forward register measurements had negative sign, including the eight below the forecast range of N ≥ 144. The reflected signs reversed exactly and the symmetric results were zero. For one slot per block at N = 2304 the two forward values were about −.201568 and −.016120. The limiting predictions are about −.201572 and −.016126.

The [grid tests](trials.csv) used eight sites per slot. Every smooth harmonic gave −1. At 576 blocks all four forward cases gave −1, their reflections +1 and their symmetric controls 0. All 12 binary field errors decreased from 72 to 576 blocks. On the forward launches at 576 the energy predictions were within 1 percent for 153 and .01 percent for 156. All six binary terminal energies for 156 at this size were below .939.

| Smooth source | N | M | Forward turns | Forward field error | Measured energy | Energy estimate |
|---|---:|---:|---:|---:|---:|---:|
| 153 | 72 | 1 | −1 | 1.61168 | 857.088 | 850.623 |
| 153 | 576 | 1 | −1 | .18079 | 857.923 | 850.623 |
| 156 | 72 | 1 | 0 | 1.96332 | .01300 | .76949 |
| 156 | 72 | 2 | −1 | .13239 | .78275 | .76949 |
| 156 | 144 | 1 | −1 | .03451 | .77114 | .76949 |
| 156 | 576 | 1 | −1 | .00216 | .76955 | .76949 |

The 72-block result for 156 gives a counterexample to treating the sign of the mixed measurement as a universal winding predictor on these grids. The forward sign was negative, yet with one slot per block the grid recorded zero turns at time 24. With two slots it recorded −1 on the same block pattern. The pulse layout and mesh both changed. This comparison alone cannot say which change caused the difference.

The first calculation measured the reflected displacement against the forward smooth field. We kept this comparison in `displacement` and added `aligned` for the intended comparison with the reflected smooth field. At N = 576, M = 1 for 156, these distances are 1.93151 and .002158. The second agrees with the forward error as reflection requires. Regeneration preserved every previous value. The independent replay checked both comparisons for all 64 launches.

Run `python run.py 160` to regenerate the [block masks](masks.csv), [register measurements](estimates.csv) and [grid trials](trials.csv). The fixed-half hexadecimal numerator has denominator 729 n 2^(5n/4). Run `python experiments/160-binary/check.py --details --replay` to check both the integer calculations and the wave histories. Omitting `--replay` checks the scores conditional on the trajectories.
