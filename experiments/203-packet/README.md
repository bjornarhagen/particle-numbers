# 203 · Three separate changes with two launch frequencies

**The winding goes 0 → −1 → −2 → −1 and stays at −1.** The middle excursion lasts more than .046875 units of time. This explicit continuum example uses the same two frequencies as [156](../156-persist/), where only a single crossing occurs.

Start on a ring of length 8π at the constant complex field 1. The model is the damped nonlinear wave

    u_tt + ½ u_t = u_xx + (1−|u|²)u.

Here θ=x/4 and the initial velocity is

    i [2 sin θ + (5/4) sin(2θ) + (1/4) cos θ].

The [first crossing study](../183-slips/) used i[2 sin θ + sin(2θ)]. Their velocity difference has root mean square 1/4, far above the tiny error tested in [195](../195-bands/).

## When does the integer change?

Each open window contains exactly one transverse zero of the entire field. There are no other zeros. The winding is undefined at a crossing.

| Event time | Change | Winding after | Verified at time |
|---|---:|---:|---:|
| 3.8125 to 3.90625 | −1 | −1 | 4 |
| 4.046875 to 4.125 | −1 | −2 | 4.125 |
| 4.171875 to 4.25 | +1 | −1 | 4.5 |

At time 13 the [energy bound](terminal.csv) is below .93309. A zero would cost more than .939, and damping can only lower the energy. Thus the final winding persists forever. The negative first harmonic also dominates, with more than .217 left after subtracting the other amplitudes and the error allowance.

The launch and windows were chosen after a [numerical search](PLAN.md#selection-with-no-certified-data-from-the-pilot). The version without the cosine had a jump of −2 in the exploratory calculation, followed by a return of +1. The cosine breaks the reflection symmetry that can tie the times of two events. That possible explanation for the split needs its own test. The proof here concerns the specific displayed launch.

## From possible zeros to an exact count

The [reference](steps.csv) uses 208 time steps with integer Fourier and time coefficients. The final error measure Y is below 9 × 10⁻¹⁴. The [full calculation](PLAN.md#build-a-rigorous-trajectory) includes the high frequencies and higher powers of time produced by the nonlinear force when checking its effect on the true solution.

We examined 15,374 [rectangles](boxes.csv) in time and angle, including subdivisions. Of the final rectangles, 7,925 exclude the origin and 196 certify the required orientation if a zero occurs there. None remain undecided. The latter rectangles can overlap or contain no zero. They do not directly count crossings.

To get the count, we certified the winding on [four polygonal curves](polygons.csv), including a comparison with the true field between vertices. At time 4.125 the closest segment still had distance above .00174 from the origin. Conjugating the field reversed every winding, while conjugating and reversing space together restored the original signs. The latter transformation corresponds to reversing the cosine term of the launch.

All possible zeros in a given window have the same strict orientation. Their signed count equals the difference of windings between the adjacent intervals without zeros. That difference is one in magnitude in every case. So each window contains exactly one crossing. This also explains why the gap after the second crossing exceeds 4.171875−4.125, despite the wider timing uncertainty within each window.

## Verification

Run `python run.py 203` to regenerate. Then `python -B experiments/203-packet/check.py --replay --details` independently verifies the coefficient recurrence, full residual, energy and derivative estimates, all rectangle decisions and the polygon signs. Without `--replay` the check relies on the stored residuals and rectangle summaries.
