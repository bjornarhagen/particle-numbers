# 53 · Did the circles miss a faint turn?

**At elapsed time 120, every closed path inside the tested core had zero winding in all twelve spontaneous copies.** Inside the same radius all four prepared controls still had a path with one turn. This conclusion applies to the trilinearly interpolated field v on each grid. The ball has radius 8 around the brightest eligible site.

The [isolation test](../52-isolation/) used a minimum amplitude on selected circles. That detector could miss a faint or off-axis turn. We made a different [prediction](PLAN.md) after seeing those measurements and before regenerating the fields. A vortex must have a zero somewhere inside a surface spanning a loop with nonzero winding. Can we exclude zero throughout the entire ball?

## Results

We repeated all 16 releases, using the same three spontaneous snapshots and the prepared control. Each had two grid spacings and two cuts. We centered the tests on the brightest site with at least 12 units of clearance from the absorber. The regenerated peak positions, powers and total charges matched the records from 52.

| Ball radius | Spontaneous copies excluding zero | Lower bound on amplitude, all spontaneous copies | Prepared copies excluding zero | Prepared copies with a winding square |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 12/12 | 0.2132634 | 4/4 | 0/4 |
| 6 | 12/12 | 0.0740246 | 0/4 | 4/4 |
| 8 | 12/12 | 0.0129603 | 0/4 | 4/4 |

Radius 8 was the primary test. Size matters even for a known winding. In the prepared control the brightest point is away from the axis. A probe confined to the inner four units around that peak misses the turn. At radius 8, each main-grid control had 11 winding squares and each finer control had 17. Neighboring squares can intersect the same strand.

## How to test every path without drawing it

Think of the two components of v as an arrow. Within a grid cube, trilinear interpolation is a weighted average of the eight corner arrows with nonnegative weights summing to one. If all eight point into a common open half-plane, no such average can be zero. We can use a different half-plane in each cube.

We tested every cube touching the closed ball, including tangencies. For radius 8 this meant 2,752 cubes at spacing 1 or 8,552 at spacing 2/3. Once zero is excluded in all of them, the field has a well-defined direction throughout the ball. Every closed path inside can shrink continuously to a point without encountering a zero. Its winding is therefore zero.

For the converse test, walk around a square grid face inside the ball. If every successive pair of arrows turns strictly in the same direction through less than half a revolution, linear interpolation along the edges gives one complete turn. Four such steps must add to a nonzero whole multiple of 2π with magnitude less than 4π. This certifies a zero inside the square. A cube that fails the half-plane test alone is inconclusive.

## Rounding and independent checks

Multiply both components by 10⁷ and round to integers. Allow an independent error of one scaled unit in each component. For a cube let (u, v) be the sum of its eight saved pairs (a, b). A sufficient margin in scaled units is

```text
m = min over corners (u a + v b) − |u| − |v|
```

If m > 0, the amplitude throughout the cube is at least m divided by the length of (u, v) and by 10⁷. The [independent checker](check.py) rounds down using integer square roots. For consecutive pairs (a, b) and (c, d), it uses the sign of a d − b c only if the magnitude exceeds |a| + |b| + |c| + |d| + 2. Both tests tolerate the specified rounding of the stored samples. They do not bound errors in the differential equation solver.

Run `python run.py 53` to regenerate [the bounds](bounds.csv) and [108,880 stored vertices](samples.csv). Each sample row gives the case ID, the first two offsets in grid cells, the lowest third offset and pairs of scaled components in order of increasing third offset. The checker rebuilds coverage from vertices inside each ball, tests positive and negative synthetic turns and checks the endpoints against 52.

**Limits.** These are three selected spontaneous events with four related copies each. A turn could have moved outside the ball, unraveled, or been lost in the isolation procedure. We cannot identify which from a final snapshot. These measurements give no general ban on spontaneous winding, and they do not prove that a specific core kept its identity throughout the release.
