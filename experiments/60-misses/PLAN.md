# 60 · Can two opposite turns pass without meeting?

The intended misses in [55](../55-collisions/) and [59](../59-recheck/) failed. An offset b of 18 at speed 0.75 still gave an approach inside radius 1, just after the first 14 time units. Test larger launch speeds on the same geometry. This is a new prospective test after those failures.

* Keep the preparation, evolution and detectors of 59. Use +1 on the left and −1 on the right. Launch at equal speeds of either 0.90 or 0.97. Test offsets b = 6, 12 and 18 at both speeds. Repeat each on grids h=1/8 and 1/16 with dt=h/2. End at 14 on both grids. L=48 leaves four units beyond the numerical domain of dependence of the observation square before accounting for the subcell shift and initialization.
* Predict **at least one** of the six settings gives a measured pass on both grids. Require a resolved pair of opposite signs at every solver step through time 14. Any ambiguity fails that test. Require separation above 2 throughout and a minimum at an interior sample at least 0.5 below **both** the launch and final separations. Require the first times of closest approach to agree within 0.25 and the minimum separations to agree within 0.25.
* Record whether the positive root passes from negative to positive x and the negative root in the reverse direction. This additional check distinguishes crossing the original midline from turning back. Do not infer continuity across a gap in detection or a permanent escape from a finite interval.

Retain every trajectory, even if no case meets the criterion.
