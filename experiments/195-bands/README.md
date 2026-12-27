# 195 · A finite frequency bound for preserving the crossing

**At RMS velocity error at most 2⁻³², all changes of degree up to 3,026,202,370,874,950,192 preserve the single negative crossing.** Degree is the largest absolute Fourier index of the velocity change on the ring of [156](../156-persist/). The change may be complex and need not preserve symmetry. The winding starts at zero and becomes −1 permanently.

The enormous number reflects an **extraordinarily small error**, about 2.33·10⁻¹⁰ in RMS. The proof estimates how many launch frequencies could possibly concentrate an error that small into a large enough velocity at the two places supplying the crossing. No simulation at these frequencies is involved.

This number is a sufficient range from one inequality. Increasing the bound by one loses that inequality. We have no evidence that the first additional zero occurs near that degree. The result does not exclude extra crossings with just a few harmonics at larger errors.

## Why the two places matter

Start with the field value bounds in [189](../189-perturb/). These use RMS alone. Every possible zero lies in one small rectangle near the original crossing of [183](../183-slips/). At least one must occur because the endpoint windings differ.

The next question is whether the wave can cross twice there. The derivatives of the field retain direct contributions from the initial velocity at x+t and x−t. A change in either can steepen or reverse the curve at its crossing. A uniform bound on their combined size keeps the local derivative matrix close enough to the original one that two zeros are impossible. The [proof](PLAN.md) applies this to the average derivative between any two candidate points.

If a velocity change has M active Fourier coefficients, its peak is at most √M times its RMS. A full band from −K to K has 2K+1 coefficients. At the two incoming points the phases of a full band cannot line up equally well at once. Summing their geometric series improves the bound on the required pair of samples.

## How much the estimates change

| RMS bound | Sufficient degree from peak alone | Sufficient degree from both samples |
|---|---:|---:|
| 2⁻²⁹ | 22,717,527,736,773,367 | 45,435,055,473,546,735 |
| 2⁻³² | 1,513,101,185,437,475,096 | 3,026,202,370,874,950,192 |
| 2⁻³⁶ | 389,405,859,655,347,458,097 | 778,811,719,310,694,916,195 |

At 2⁻³² the sufficient cap on the RMS of the two incoming samples exceeds .405. Dropping their damping in the estimate reduces the guaranteed degree by a factor above eleven. The [stress tests](controls.csv) also show that two isolated modes at indices ±5 can defy the geometric cancellation estimate for a contiguous list of the same size. The direct bound using the number of active modes still works for arbitrary choices of frequencies.

The [full table](thresholds.csv) includes the failed 2⁻²⁸ energy check from 189 and passing degree tests for p=29 through 44. At smaller RMS the sufficient degree grows roughly like the inverse square of the error, because the concentration factor grows like a square root. The arbitrarily small RMS constructions in [192](../192-ripples/) require increasingly narrow pulses. This bound quantifies one obstacle to replacing them by a fixed number of Fourier components.

## Verification

Use full replays of [156](../156-persist/), [183](../183-slips/) and [189](../189-perturb/) first. Then run `python run.py 195` and `python experiments/195-bands/check.py --details`. Independent rational calculations verified each passing cutoff and the failure of the next integer under its own test.
