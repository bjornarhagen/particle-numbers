# 191 · The replay was right by one tick

**At the disputed gain the exact winding is −1 at tick 2,921.** The positive crossing is in bond 628 in the step ending there. It is the final crossing through tick 6,000, and protection then preserves −1 forever. We predicted the [182](../182-saddle/) driver would win. It placed that crossing one tick late. Its independent floating-point replay got the integer right.

The comparison uses the same 27-slot launch as 182. Only the amplitude of the pulse in slot 1 is multiplied by q. We kept the calibration fixed, including the exact rational middle gain

    q₀ = 423503255033 / 549755813888.

The [13 comparisons](comparison.csv) cover every tick from 1,688 through 6,000. All twelve launches at q₀±10⁻ᵖ, p=5,…,10, match the original driver throughout. Tick 2,921 at q₀ is the only mismatch. All 13 energy enclosures at tick 6,000 agree with the driver to within .001 and have upper bounds below .423. All lower gains settle to −2. The middle and upper gains settle to −1.

## The last separation can come from either direction

Each row compares the two gains at distance 10⁻ᵖ on either side of q₀. We start looking for differences at tick 1,688. “Final split” is the tick immediately after their last agreement. Each such step contains exactly one event across the two launches. All [six clocks](pairs.csv) agree with 182.

| p | First difference | Returns to agreement | Final split | Launch that changed | Bond |
| ---: | ---: | ---: | ---: | --- | ---: |
| 5 | 1,946 | 2 | 2,065 | Upper gains a turn | 616 |
| 6 | 1,950 | 1 | 2,171 | Upper gains a turn | 616 |
| 7 | 2,199 | 1 | 2,360 | Lower loses a turn | 620 |
| 8 | 2,203 | 1 | 2,411 | Lower loses a turn | 622 |
| 9 | 2,423 | 1 | 2,564 | Upper gains a turn | 624 |
| 10 | 2,582 | 1 | 2,724 | Lower loses a turn | 626 |

The simple pattern “both −2, then −2 and −1 forever” holds only for p=6 and 9 at the final split. For p=5 both change again at tick 2,090 while preserving their difference. For p=7,8,10 the split occurs when the lower launch loses a turn.

## An interval of width 10⁻¹⁰

The two ends of [q₀−10⁻¹⁰, q₀] have different permanent windings. For every fixed time from tick 6,000 on, even between ticks, some gain in this interval gives a zero at that time. The gain can depend on time. A continuous path between the two winding classes must meet zero.

The [181 argument](../181-basin/) also applies on this short interval. Its endpoint neighborhood comparison uses an energy allowance of .01. Even the planned upper bound .55 gives .55+.01<.75. This protects the neighboring winding and forces convergence to a twist with limiting energy below .37, hence eventual entry below .55. The measured margins are stronger still.

Follow each endpoint's open set of settling gains inward until first leaving it. Each inner boundary has energy above .75 at every tick. For any n≥1, stepping back toward the corresponding endpoint by 2⁻⁽²¹⁶⁴⁰⁺⁴ⁿ⁾ gives a gain with energy above .74 through tick 6,000+n that eventually settles to the endpoint's twist, up to phase. We cannot infer that the two boundaries coincide or that the final winding is monotone in q.

## Scope and verification

Every 128-bit [control](controls.csv) fell below the requested 80 safe bits at tick 214. With 1,536 bits the [trials](trials.csv) retained 322 safe bits through tick 6,000. All signed cells were resolved. Reversing the terminal polygon always reversed its winding.

Run `python run.py 191` in the project root, then `python -B experiments/191-midpoint/check.py --details --replay` for the independent integer replay from launch. Without `--replay` the checker uses stored enclosures. The [plan](PLAN.md) concerns this discrete recurrence and its interpolated polygons. It does not certify other gains from the search in 182, the mechanism tested in [190](../190-return/), or a continuum transition.
