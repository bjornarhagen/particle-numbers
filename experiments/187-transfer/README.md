# 187 · Which initial frequencies change the answer?

**Changing frequencies 3 through 36 changed one of the two final windings. Exchanging the two strongest pulse frequencies, even with four neighbors around each, changed neither.** The effect survived both grids and both numerical methods. Time 24 is a finite checkpoint. We have no continuum or permanent-winding certificate for these launches.

[171](../171-split/) used the same 72 blocks in two different ways. X places one pulse in each marked block. Y splits each into two equal pulses. Their windings at time 24 were 0 and −1 respectively. This study asked how that difference reached the lowest frequencies and whether exchanging parts of the launch spectrum would exchange the windings.

## Interventions

Each [swap](interventions.csv) exchanged the indicated Fourier components of the two initial velocities. Frequencies are cycles around the entire ring. Both signs are included. Each changed launch then evolved under its own full nonlinear equation. These are the results in all four tests, with q=64 and 128 sites per block and methods C (centered) and D (characteristic). Numbers for the size of the change are approximate root mean square values at q=128 with D.

| Exchanged frequencies | Change in each launch | X after swap | Y after swap |
|---|---:|---:|---:|
| 0–2 | 0.00043 | 0 | −1 |
| 3–36 | 0.513 | −1 | −1 |
| 37–72 | 2.924 | −1 | −1 |
| 0–36 | 0.513 | −1 | −1 |
| 0–72 | 2.969 | −1 | 0 |
| 72 alone | 2.256 | 0 | −1 |
| 144 alone | 2.255 | 0 | −1 |
| Both 70–74 and 142–146 | 3.590 | 0 | −1 |

The other eight swaps also left both integers unchanged, including the shifted controls at 65–69 and 137–141. Every final polygon had minimum chord radius above .949. All cumulative forecasts held. **The forecasts for 72 alone and for the two windows together failed.** Preserving the pair's total initial energy still permits each launch's own energy to change.

There really are strong peaks at 72 in X and 144 in Y. A half-period translation complements the single pulse in an occupied block, so its nonzero even harmonics vanish. The doubled pulse has no odd harmonics. The marked blocks add in phase at the two selected frequencies. In [launch.csv](launch.csv), divide the RMS of a single-frequency band by √2 to obtain the normalized magnitude at one sign of the frequency. Each expected peak exceeded 1.59 and its counterpart was below 10⁻¹⁶. Their prominence gave a poor prediction of which swap would matter.

## Tracing the final difference along the two original paths

Project the field difference X−Y at time 24 onto frequencies −2 through 2. Over .99998 of the squared difference lies there in all four [comparisons](balances.csv). A linear wave with constant spatial coefficients cannot move a difference into these frequencies from higher ones. Here the two paths determine spatially varying coefficients. The [plan](PLAN.md) gives an exact difference equation that lets us trace a contribution from each launch band.

For each contribution take its real inner product with the observed projected difference and divide by the squared norm of that difference. This is a **signed fraction**. A negative contribution points partly against the result. Contributions can cancel. They are neither energy fractions nor predictions for what will happen if a band is removed.

| Launch band or source statistic | C 64 | C 128 | D 64 | D 128 |
|---|---:|---:|---:|---:|
| Signed total above 2 | .999320 | .999319 | .999318 | .999319 |
| 19–36 | .5954 | .5946 | .5941 | .5943 |
| 37–69 | .3985 | .3964 | .3951 | .3955 |
| 72 | .0678 | .0666 | .0659 | .0661 |
| 144 | −.0256 | −.0243 | −.0237 | −.0239 |
| Four neighbors of 72 | .0376 | .0372 | .0369 | .0370 |
| Four neighbors of 144 | −.0147 | −.0142 | −.0139 | −.0140 |
| Absolute source fraction before time 4 | .00184 | .00186 | .00187 | .00187 |

The first row combines several rows below it and additional bands. These values isolate contributions **given the same two full histories**. The mean coefficients guiding each contribution already depend on those histories. New physical launches change those coefficients. The attribution to 72 exceeds that to 144 in magnitude as predicted. Both reciprocal swaps left the turns intact.

**The early transfer forecast failed.** We expected over half the absolute weight before time 4. Even .002 was too high. The [source table](contributions.csv) groups applications by intervals beginning at times 0, 1, 2, 4, 6, 8, 10, 13 and 18, numbered 0 to 8. The separate homogeneous response has index −1. Excluding it, the absolute weights sum to about 1.33–1.35. In signed terms, the final interval alone contributes .947–.950.

## Why late weight need not mean a late decision

One channel multiplies the conjugate difference by the varying part of B=−XY, with X,Y read at the reaction sites. Its signed total over all times is about .993. This suggested a follow-up after scoring. For Z=X−Y,

    B conjugate(Z) = |Y|² X − |X|² Y.

Once both magnitudes approach one, this term approaches Z. A large late contribution could help maintain an existing difference. The source table uses B minus its spatial mean and applies a propagator to each impulse, so the identity alone cannot establish how much this explains.

Even the separation into channels is a choice. For any real c one can add c|Z|² to A and subtract cZ² from B in the difference equation. The changes cancel when acting on the full Z. Their effect on the separate launch bands need not cancel within each band. Testing how much the attribution changes under this rearrangement remains open here.

## Verification

Use `python run.py 187` from the project root. Then run `python experiments/187-transfer/check.py --replay --details`. The [driver](transfer.py) propagates source contributions forward. The [checker](check.py) uses ten real output measurements propagated backward by the adjoint. It also reconstructs the launch and both dynamics independently, and counts winding by positive imaginary ray crossings. Full replay passed. Without `--replay` the checker audits the tables conditional on the trajectories.

The maximum error from summing all ten bands on the physical grid stayed below 3·10⁻¹² on every layer. The final projection error stayed below 4·10⁻¹¹. The small arithmetic errors support the decomposition of the tested grid histories. They do not bound their distance from a continuum solution.
