# When two extra settings make the scale less sensitive to errors

Experimental · [Six settings](RING_SIX_READINGS.md) · [Verifier](ring_paired_readings.py) · [Control](ring_paired_readings_check.py)

In the eight-name construction the real coordinates a and h are differences of source probabilities within the X₁,X₂ and X₃,X₄ pairs. Together with p and q they carry the split real and complex arithmetic. The six-setting design recovers them exactly, but a small error in each measured timing coefficient can cause a much larger error in h.

Take N = 1000, exact known total, exact rates and retention, and a common absolute error bound δ on each normalized coefficient L. The following are worst-case factors multiplying δ, rounded to two decimals. We allow the errors to have arbitrary signs.

| Retention | Coordinate | Six settings | Eight settings |
| --- | --- | ---: | ---: |
| 1 | a | 70.27 | 8.26 |
| 1 | h | 272.25 | 32.01 |
| 0.1 | a | 274.14 | 82.63 |
| 0.1 | h | 1,062.11 | 320.14 |

For six settings the verifier solves for each target row in the span of the six rows and the known total. The factor is the sum of the absolute values of its six coefficients, achieved in the stated error model by aligning the signs. The total carries no error. This concerns the unconstrained linear estimate before using probability bounds.

For eight, keep the original six and add [Z][R X₂][Z] and [Z][R X₄][Z]. Subtract the X₁ reading from the X₂ reading, and likewise X₃ from X₄. Each subtraction cancels everything except one desired coordinate times a known gain. Divide by that gain. For h at full retention the gain is approximately 0.06247, so the error is at most 2δ divided by 0.06247 to this precision. Two readings suffice if h is the only target.

The control compares all eight possible choices of the common outside particle in this subtraction. Z has the largest absolute gain for both coordinates. Choosing the unit E instead makes a disappear and raises the full-retention h error factor to about 246,785. The retention dependence of the paired differences is exactly linear because the quadratic terms cancel.

**The price is two more experimental settings.** The calculation does not assume a distribution of errors or estimate how many runs give δ. In particular, coefficients obtained from early-time derivatives can have very different sampling errors. This comparison alone cannot establish a reduction in launches.
