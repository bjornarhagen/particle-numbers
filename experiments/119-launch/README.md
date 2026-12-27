# 119 · From launch to permanent winding

**The same seven-slot contrast gives two different permanent answers.** Two pairs of 27-slot rings first separated at the same tick and by the same amount. Fewer than five time units later their responses diverged. One pair ended one turn apart. The other ended tied.

This is a computer-assisted result for the exact [discrete wave equation](../72-slips/ring.cpp) at one specified step size. It follows four selected launches through **719 zeros** of the interpolated field, then excludes any further change of winding. The earlier [103](../103-neighborhoods/) numerical results suggested the cases and the expected timings.

## A controlled comparison

Use six marks in each ring. Each mark launches the same smooth pulse. The pulse width is 8, the spatial step 1/16, the time step 1/40, the damping .06 and the speed scale 2.2. The [plan](PLAN.md) gives the centering, normalization and exact two starting layers. In the table, a positive zero adds one turn to the winding and a negative zero removes one.

| Ring | Marked slots | 103 pair | Positive | Negative | Last tick with a zero | Permanent winding |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| A | 0 1 6 10 12 19 | 16 X | 86 | 86 | 1,688 | 0 |
| B | 0 6 7 12 16 25 | 16 Y | 85 | 84 | 1,652 | +1 |
| C | 0 2 5 12 20 23 | 19 Y | 95 | 95 | 1,873 | 0 |
| D | 0 2 5 9 12 21 | 19 X | 94 | 94 | 1,606 | 0 |

Read every cyclic block of seven bits. Let H be the histogram of the resulting words. Within each pair all ordered pair counts agree at every separation, as do all word counts through width six. At seven we have

    H(A) − H(B) = H(C) − H(D) ≠ 0.

Only eight words contribute. The bits at positions 0, 4 and 6 vary and all other bits are zero. Words with an odd number of ones gain a copy and those with an even number lose one. This is exactly the contrast from [104](../104-detectors/). At width eight the two differences disagree.

The winding contrasts A−B and C−D both first reached +1 at tick 967, time 24.175. They first disagreed at tick 1,157, time 28.925, with values 0 and −1. Their permanent values are **−1 and 0**. Both timings, all eight signed totals and all four last ticks agree with the earlier floating-point observations.

Any predictor that sums a common real function over seven consecutive slots must give equal contrasts. Its four errors must therefore have a signed sum of magnitude one. At least one absolute error is **at least 1/4**. This argument also covers shorter sums and a common intercept. It leaves open nonlinear use of the entire histogram and rounding a final real sum.

## How the certificate works

1. **Bound the accumulated error.** Follow each launch for 6,000 steps, to time 150, with an integer reference calculation. Begin at 1,536 fractional bits and finish at 336. The [energy estimate](PLAN.md#enclose-the-exact-trajectory) bounds the effect of each rounding error, including rounding the initial speed. The worst pointwise error bound over the four calculations is at most 2⁻³²². The required bound was 2⁻⁸⁰.
2. **Count the intervening zeros.** Join successive polygons by bilinear patches. A separating direction excludes the origin. Otherwise the oriented boundary and the sign of the Jacobian can certify a unique zero. Subdivide when needed. Of 82,944,000 cells, 5,813 passed the first coarse filter. Every one was resolved, with at most two subdivisions in depth. The signed totals agree with winding measured directly on the last polygons.
3. **Exclude later changes.** Round the last two layers to multiples of 2⁻⁴⁰. A radius of 2⁻⁴⁰ around each rounded complex value contains the exact state. Both [115 tests](../115-protect/) pass for all four boxes. The largest direct energy estimate is below .197, against barriers above .936. No subsequent step of the exact recurrence can change the winding.

The [controls](controls.csv) show why the first step matters. All four fixed 128-bit calculations lost the required accuracy guarantee at tick 220 or 252. This only shows that this error bound became inconclusive. Every job had a nonzero rounding residual on the first step, even starting from the rounded pair. Spatial reflection reversed the winding and preserved the terminal test.

This result applies to the chosen grid and the specified interpolation. It does not establish convergence as the mesh changes, or the winding of a continuum solution. The cases were selected to test a mechanism and give no estimate of its frequency.

## Reproduce and audit

From the repository root, use `python run.py 119` to regenerate the five tables in a fresh build directory. The [trials](trials.csv) give the terminal bounds. The other records store the [per-step bounds](envelope.csv), [candidate cells](patches.csv), [last two layers](states.csv) and [controls](controls.csv).

```sh
python -B experiments/119-launch/check.py --details
python -B experiments/119-launch/check.py --replay --details
```

The first command checks the geometry, propagates the bound conditional on the recorded amplitude ceilings, checks all saved candidate cells, replays the low-precision controls and audits the terminal boxes. **Full verification requires the second command.** It independently reconstructs the rounded trajectories with the full cubic numerator, checking the ceilings, chord bounds, completeness of the candidate lists and final arrays. Both checks passed on all four launches.
