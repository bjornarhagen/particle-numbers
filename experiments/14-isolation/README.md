# 14 · Can each peak stay concentrated on its own?

**Both peaks stayed concentrated for 60 time units after we separated them.** Freely propagating copies of the same rotating field spread much farther. The larger peak also passed an energy test in the main trials. The smaller peak's long-term fate remains open.

## What we measured

At time 40 we copied one peak at a time into an otherwise empty box. We let each copy evolve in two ways. The coupled run kept the original two-field equations. The free run evolved the copied v field as a linear wave with the same small-amplitude restoring force. Each pair started with exactly the same two layers of v, including the same power and signed charge at every cell.

At time 100 we searched the whole box for the **12-unit cube holding the most signed charge**. This lets the peak travel and avoids choosing a brightness cutoff or a tracking rule. The percentages below refer to the charge of each isolated copy at release. They cover the eight main disturbances.

| Peak copied | At time 40, both runs | At time 100, coupled | At time 100, free |
| --- | ---: | ---: | ---: |
| Smaller | 81–86% | 50–66% | 7–8% |
| Larger | 69–71% | 63–64% | 6–7% |

This difference held for all 30 paired comparisons, including the alternate cuts and grid checks. With an 18-unit cube the coupled copies had at least 69% of their charge nearby at time 100. The free copies had less than 24%. A separate measure of spread, the effective volume occupied by power, was over 12 times larger in every free run than in its coupled partner.

The copies came from overlapping windows of the original cloud. They are separate experiments, so adding their charges would have no physical meaning. We removed the surroundings as well as the companion. The free comparison removes the entire nonlinear interaction, including the term proportional to |v|²v. These tests cannot assign the effect to one individual term.

## The energy test

The linear vacuum equation is v_tt = Δv − v. At each cell, the following inequality follows by bounding the imaginary part by the magnitude and squaring the difference between the two magnitudes.

```text
|Im(conj(v) v_t)| ≤ |v| |v_t| ≤ (|v|² + |v_t|²)/2
```

The remaining gradient energy is nonnegative. A collection of free waves carrying the whole charge Q therefore needs energy E ≥ |Q| in these model units. In the [coupled system](../04-core/) the interaction can lower the energy. An isolated copy with E below |Q| cannot disperse entirely into dilute free waves at the same charge and energy. This is a one-sided argument. An energy above the bound allows several outcomes, including a concentrated remnant that radiates excess energy.

In the main trials, the initial **whole-box E/Q was 0.989–0.997 for the larger copies and 1.022–1.047 for the smaller ones**. Energy and charge use the same centered time derivative. Summing over a reflecting grid gives the same charge as the adjacent-layer definition, which we verify. We compare energy after making the cut. The two evolution laws assign different energies to the same starting data.

The cutoff matters. For disturbance 5, shortening the taper to end at radius 12 raised the larger copy's E/Q from about 0.996 to 1.002. Its concentration at time 100 changed by less than one percentage point. Numerical energy is approximate and the walls reflect waves. Even an energy below the bound gives no guarantee of a permanent shape, a fixed number of peaks or complete independence.

## Reproduce

Run `python run.py 14` from the root. [isolate.py](isolate.py) and [linear.cpp](linear.cpp) perform the comparison. Run `python verify.py` to check the tables. Each build checks the free solver against a direct NumPy update and compares the cube search with exhaustive sums on small synthetic grids.

1. Recreate the undisturbed [13 release](../13-response/) through time 40. Use the two original half-peak centroids. For each one, translate both time layers by an integer number of cells to put that centroid within half a cell of the box center in each direction.
2. Multiply v and u − 1 by the same window on both layers. It is 1 inside radius 8, falls to 0 over half a cosine and vanishes beyond radius 14. The charge per cell is multiplied by the square of the window. Beyond the window the fields are in vacuum. [starts.csv](starts.csv) records source positions and the resulting expected charge.
3. Use walls at ±45, spacing 0.75 and time step 0.25. For disturbance 1, separately move the walls to ±60, change the spacing and time step to 0.5 and 0.2, or halve just the time step. For disturbances 1 and 5, also end the window at radii 12 and 16. On the main cut for disturbance 1, the coupled 12-unit cube shares at time 100 changed by less than 0.4 percentage points across the three numerical checks.
4. [history.csv](history.csv) records times 40, 60, 80 and 100. The largest relative energy changes were below 0.086% in the coupled runs and 0.127% in the free runs. The two charge measures matched the expected value to relative tolerance 10⁻⁹. The effective volume is h³ (ΣP)²/ΣP² for P = |v|². Sliding sums along each axis give the maximum charge in any grid-aligned cube of side 12 or 18. The two maxima may occur in different places.

Each build saves `alone-*.npz` for the main cuts of disturbances 1 and 5. Every two time units the `power` array integrates |v|² along z and `max12` records the largest fraction of charge in a 12-unit cube. The cube measurements use all three spatial dimensions.
