# 15 · What stays behind when the waves can escape?

**Every smaller peak we isolated kept a moving core for the next 1,000 time units.** During the first 500 units the box lost 13.4–19.6% of the initial signed charge. During the next 500 it lost only 0.64–1.01%. Both percentages use the starting charge as their denominator. Loss slowed sharply. It was still measurable at the end.

We repeated [14](../14-isolation/) with an absorbing layer around a box that follows the concentration. Each of the eight initial disturbances supplied a smaller and a larger peak. The two copies evolve separately. Here Q measures internal rotation, and one unit of time has the same meaning as in 14. The copies start at time 40.

## What the cores did

| After 1,000 time units | Smaller copies | Larger copies |
| --- | ---: | ---: |
| Distance traveled from the start | 182–203 | 134–162 |
| Charge anywhere in the moving box | 82.2–112.5 | 211.3–231.8 |
| Starting charge still within radius 12 | 76–85% | 79–83% |
| Starting charge in the best 12-unit cube | 58–69% | 60–63% |
| Energy absorbed by friction as a share of starting energy | 15–22% | 18–22% |

The distance is the displacement between endpoints. The sphere follows the centroid weighted by |v|⁴. The cube can sit anywhere in the box. We use the same denominators even after charge has left. The sampled radius-12 readings can oscillate as the core changes size.

For disturbances 1 and 5, we continued both peaks for 2,000 time units. At the end the smaller copies held 80.3% and 84.4% of the initial charge inside radius 12. In the four paired free-wave controls, by time 440 even the best 12-unit cube held less than **0.15%** of the initial charge. At that time the corresponding coupled runs had 61–67% there.

### Can we tell what kept them together?

We see a remnant in every trial. This alone gives no lifetime beyond the run. Energy and charge leave together, the cores move, and the outer layer can reflect part of a wave. [16](../16-profiles/) searches for possible steady states. [18](../18-motion/) compares those shapes with the moving fields and includes momentum in the energy test.

## A moving box

Start with both time layers and the extraction window of 14. Use its source cube at ±45 even for the wider receiving box. For a cell whose largest absolute coordinate is d, set friction γ to zero through d = 24. Outside, use 0.8 times [(d − 24)/(45 − 24)]². The last cell still sees a reflecting ghost cell. This approximates an open boundary over a finite time.

Every 20 time units we measure the fields. If the centroid is at least 2.25 from the box center along any axis, translate both layers by the nearest integer number of cells on each axis. Fill the newly exposed region with vacuum. This keeps the interior grid samples intact and does not change velocities into a moving frame. We add back the cumulative offsets when reporting positions. At every sample the centroid was more than 18 units from the absorber. At each translation we measure the change in Q and the half-step energy H separately. Their cumulative net changes from moving the boundary stayed below 0.01% of the corresponding initial totals.

Repeat disturbance 1 with walls at ±57 and damping from 33, with half the original damping, with half the time step, and with spacing 0.5 and step 0.2 instead of 0.75 and 0.25. Each change shifted the radius-12 charge at time 1,040 by less than 0.6% relative to the main run. We also changed the extraction cutoff from 14 to 12 and 16 for disturbances 1 and 5. All retained cores. Timing and exact charge depend on the preparation.

## How much went into the absorber?

The [solver](sponge.cpp) uses the reflecting stencil from [05](../05-coupled/) with local friction γ times a centered velocity. Write b, a, c for the previous, current and next field values, including both components of u and v. At one step, sum over cells with volume h³. In these formulas the dot and norm act on real components.

```text
Q(a,b) = Σ h³ Im(conj(b_v) a_v)/dt
charge absorbed = Σ h³ γ Im(conj(a_v) (c_v − b_v))/2
work absorbed   = Σ h³ γ |c − b|²/(4 dt)
```

The signed charge absorbed equals Q(a,b) − Q(c,a) because neighboring currents cancel, as in [13](../13-response/). Work is nonnegative. The ordinary energy E in the tables uses the centered velocity (c − b)/(2 dt). For a separate numerical check we use the following adjacent-layer expression H. Write D(a) = (1 − |a_u|², |a_v|²), C = [[1, −g], [−g, 16]]/4 and Δ for the difference across a spatial bond.

```text
H(a,b) = Σ h³ [ |a − b|²/(2 dt²) + a_v · b_v/2 + D(a)ᵀ C D(b) ]
         + (h/2) Σ_bonds Δa · Δb
R_j = |c_j − a_j|² − |a_j − b_j|²  for j = u, v
defect = Σ h³ D(a)ᵀ C (−R_u, R_v)
H(c,a) − H(a,b) + work absorbed = defect
```

This follows by multiplying the update equation by (c − b)/2 and summing by parts. For example, the difference in |v|² from b to c equals 2a_v · (c_v − b_v) + R_v. The R terms account for the nonlinear finite-step error. For a free wave omit u and C. The defect then vanishes. The two charge and H balances include the signed sums removed when the box moves. The largest cumulative defect was below 0.1% of starting E. The remaining balance errors were below 10⁻⁹ of their initial totals. The energy test for binding uses E.

Run `python run.py 15` for all 36 releases. The build checks constant damping against 05, verifies translations and writes [starts.csv](starts.csv), [history.csv](history.csv) and moving projections for the paired controls. `omega12` is the adjacent-layer charge inside radius 12 divided by the integrated power there. It includes the effects of travel and time discretization. `rms12` is the root mean square radius weighted by power inside that sphere. Run `python verify.py` for the saved-data checks.
