# 123 · How long can a distant mark stay invisible to winding?

**The winding comparisons stay equal for more than twice the time guaranteed by the grid alone.** This is an exact comparison of signed integers at the sampled time layers. Small differences between the fields are allowed. For all six comparisons the [chosen bound](PLAN.md) covered 76–79% of the wait for the first actual difference. The remaining wait is unexplained by this test.

| Study and contrast | Shared word width | Grid guarantee through | Extended guarantee through | Last passing time | First difference | Sign of first difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 119 A−B | 6 | 8 | 18.9 | 18.9 | 24.175 | +1 |
| 119 C−D | 6 | 8 | 18.9 | 18.9 | 24.175 | +1 |
| 119 (A−B)−(C−D) | 7 | 9.6 | 22.325 | 22.65 | 28.925 | +1 |
| 121 A−B | 8 | 11.2 | 26.475 | 26.6 | 34.325 | +1 |
| 121 C−D | 8 | 11.2 | 26.475 | 26.6 | 34.325 | +1 |
| 121 (A−B)−(C−D) | 9 | 12.8 | 30.35 | 30.35 | 39.775 | −1 |

The labels A through D refer to different rings in [119](../119-launch/) and [121](../121-decks/). In the two rows comparing **differences**, the result says that two pairwise gaps must be equal. The individual gaps can already be nonzero. Every observed first difference came at the tick proposed from [103](../103-neighborhoods/). No bound passed at a tick of actual disagreement.

## Why the discrete speed limit can be pessimistic

A change can move by one grid site per time step. For this mesh that is a speed of 2.5. After enough steps there is a path from a distant mark to a local reading. Existence of that path says little about the size of its effect.

The [proof](PLAN.md) compares two launches that agree near a bond. It splits the initial difference into contributions from the left and right. To bound the contribution from one side, multiply the field difference by a factor that grows on every step towards the bond. For example, the primary calculation multiplies by 5/3 per grid site. A bound on this weighted field gives a much smaller bound on the true field near the bond. The tradeoff is that the weighted field itself can grow faster in time.

The change of spatial operator matters. In the [synthetic control](controls.csv) we took the exact next step from a pulse decreasing by half per site and used a weight increasing by a factor of two. If we omit the change of operator, the ratio of the energy increase to the sum of the two energies is about .242 while the proposed limit would be below .063. The correct calculation bounds its corresponding ratio of .26745 by .287.

## Why a small field difference can give an exact integer result

Match every spatial bond on one side with a bond on the other side whose surrounding binary window is identical. There is such a matching whenever the two collections of rings contain the same counts of words of that width. We can use a different matching at each position within a slot.

Each paired edge contributes an angle to the winding sum. The closer the edge passes to zero, the more sensitive its angle can be. The saved **chord** bounds control this sensitivity, including points between sites. If the endpoints move by less than the chord bound, the edge cannot pass through zero during this comparison. We then add upper bounds for all the angle discrepancies. When their sum is strictly below one full turn, the two winding sums must be equal. We only need a bound on the field difference to establish that integer equality.

For example the seven-slot comparison passes through tick 893, time 22.325. The chord lower bound drops from .00291 to about .000052 at the next tick. This breaks the guarantee. At tick 895 a larger chord bound allows the proof again. We report both the uninterrupted interval and the last passing tick because one successful test cannot fill a gap at a different time.

## Which parts of the bound helped?

* Of the eleven ratios tested, the designated 5/3 gave the longest uninterrupted guarantee in all six comparisons. Nine ratios met every target. Both extremes, 9/8 and 5, missed all six. Taking the ratio to 8 violates the conditions on the weighted energy.
* Replacing the sign-sensitive force estimate with a triangle inequality lost 65–100 ticks, or 1.625–2.5 time units. Replacing the smooth pulse edge by a constant height lost 20–34 ticks. Using the closest possible distance for every bond lost 6–20 ticks. Each simplification was tested separately.
* The gap between the end of the uninterrupted proof and the first difference ranges from 5.275 to 9.425 time units. The bound uses a common amplitude ceiling and a common chord lower bound across the compared rings. It also discards damping in the growth estimate. It does not determine an exact propagation speed or the cause of the first slip.

This comparison holds for the specified exact recurrence. It uses the amplitude and chord enclosures from [119](../119-launch/) and [121](../121-decks/). Both source studies passed their independent integer replays. The comparison does not transfer to a different grid or a continuum limit without more work.

## Reproduction

Run `python run.py 123` from the project root. Run `python -B experiments/123-reach/check.py --details` to check the stored comparisons against the source tables. The [test table](tests.csv) uses ticks of 1/40. A prefix includes the independent stencil guarantee. The [bound table](bounds.csv) records the primary ratio at every tick. In row i > 0 the amplitude cap applies to the update from i−1 to i. The chord lower bound applies to the resulting layer i. The growth coefficients and energy products use units of 2⁻⁸⁰. The chord unit is 2⁻⁴⁰ and the squared-amplitude unit is 2⁻¹⁶.
