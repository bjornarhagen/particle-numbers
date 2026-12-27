# 81 · Five, seven or nine slips gave the same three turns

**All 32 new directed launches had three separate dips in amplitude. Every dip changed winding by −1.** The microscopic changes could cancel in pairs. The final field retained −3 in every case. Reflecting the launch gave +3. A symmetric pulse with two sharp edges finished at zero.

The [earlier test](../72-slips/) required one slip per dip. That failed even when the final tally looked right. Here we [predicted three dips and three net changes](PLAN.md) before running the new strengths. We kept every run in the comparison.

## A plateau we could not break within this range

The initial field points in one direction everywhere around a ring. At launch we give it a position-dependent angular velocity. One side of that velocity profile rises sharply, the other falls gradually. The field then evolves with damping and no more pushes.

A **dip** begins when the smallest field magnitude near the sharp edge reaches 0.25 or lower. It ends on reaching 0.55 again. A **slip** is a signed zero of the interpolated field in space and time. It can change the number of turns around the ring. Each row below gives the number of slips in each successive dip, counting both signs. The two grids agreed.

| Directed launches | Number of grid runs | Slips per dip | Signed change per dip |
| --- | ---: | --- | --- |
| Six new strengths from 4.3 to 5.3 | 12 | 3, 3, 1 | −1, −1, −1 |
| Double the rise width at 4.5 or 5.1 | 4 | 1, 3, 1 | −1, −1, −1 |
| Halve the rise width at 5.1 | 2 | 3, 3, 3 | −1, −1, −1 |
| Other changes to width, shape or damping | 14 | 3, 3, 1 | −1, −1, −1 |

For example, three slips consisting of two negative and one positive contribute −1. The two triangulations of every patch agreed on the totals. All three amplitude threshold pairs identified the same three net changes. No slips occurred outside the dip windows in the 32 directed runs.

We asked two questions. Would these launches produce exactly three isolated dips? If there were three, would each contribute a net −1 and would the result persist? Both tests passed 32 out of 32. They used the same records because all launches gave three dips.

**Always guessing −3 would have predicted every directed final reading.** It could not have predicted the internal sequence. The new runs test the stability of one plateau. They provide no test of how well the ring selects among different nonzero counts.

The two reflected launches reversed every net change. The two symmetric launches exposed a limitation of looking at just one edge. The primary detector saw two local dips with net −1 each. Six slips outside the monitored region gave a combined +2, leaving zero overall. The higher threshold also included a third local dip with no net change.

## Does the rule work for other counts?

After seeing the plateau, we applied the same tests to all 48 original directed runs on the two main grids of [72](../72-slips/). Here the target was the observed number of primary dips, with at least one required. **22 of 40 runs with dips passed**, covering counts one through five. Eight runs had no dips. The grids agreed on every pass or failure.

| Damping | Strengths passing on both grids | Corresponding dip counts |
| ---: | --- | --- |
| 0.08 | 1.8, 2.4, 3.6, 4.2 | 1, 2, 4, 5 |
| 0.16 | 1.8, 3.0, 3.6, 4.2, 4.8, 5.4, 6.0 | 1, 2, 2, 3, 3, 3, 4 |

Simply comparing the final magnitude of the count with the number of primary dips would have accepted 24 of 40. At strength 8.4 with damping 0.16 the primary rule gave five dips and winding −5. The higher detector threshold gave six. There are also direct counterexamples.

* At strength 2.4 and damping 0.16 the second of two dips contributed zero. The ring retained −1.
* At 4.8 and damping 0.08 six local dips each contributed −1. A positive slip elsewhere changed the total to −5.
* At 7.2 and damping 0.16 five dips gave −4. The last dip contributed zero.

These are retrospective checks. The field sometimes keeps the net tally of its local events. There is no general one-dip rule.

## Can a few measurements read the result?

We took the final field at time 640 and sampled eight equally spaced sites and their nearest neighbors. The local current divided by squared magnitude estimates the phase gradient. Multiply the mean gradient by the circumference and divide by 2π to estimate winding. We tested the original placement and one shifted by half a probe spacing. Rounding recovered every integer. The largest raw error was below **0.000048 turns** on the new launches.

As a further check we tried every possible starting grid site for arrays of 4, 8 and 16 probes. The worst error was below 0.000049 turns here and below 0.00087 in the 48 earlier runs. Equally spaced samples can miss an uneven concentration of phase change. These errors apply to the measured late fields. The normalization, placement and rounding were choices we supplied.

## Why these turns can persist

The [continuum restart bound](../72-slips/) applies to every new final state. Interpolating the field and its centered velocity linearly between neighboring sites gave energy at most 0.719. Any continuous ring with a zero costs at least √2(0.9 − 0.9³/3), about 0.929, for this length and energy convention. A continuous evolution starting from that interpolation with nonincreasing energy cannot develop a zero. Its winding therefore cannot change. This guarantee starts at the specified restart. We simulated the discrete runs through time 640.

## Reproduce

Run `python run.py 81` to regenerate [launches and current readings](trials.csv), [dip histories](history.csv), [signed events](events.csv) and [final states](final.csv). The [driver](excursions.py) uses the kernel of 72 with grid spacings 0.125 and 0.0625. It matches the root mean square initial speed for the modified widths and cubic shape. We retained the reflected control of 72. Its shifted sampling grid gave a relative launch energy difference below 4 × 10⁻¹¹.

Run `python experiments/81-excursions/check.py --details` to inspect each launch and the earlier controls. The [checker](check.py) independently counts the signs, checks the energy ledger, integrates the final energy on every edge and verifies the sparse readings. The largest absolute energy accounting error was below 6.2 × 10⁻¹¹ in the new data.
