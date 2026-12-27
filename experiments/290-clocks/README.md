# 290 · The center crosses earlier, and the profile pushes back

**The earlier crossing explains most of the change in all 14 speed comparisons.** At the finer resolutions the change in the field profile at fixed time works in the opposite direction. On both grids with spacing 1/64 the timing term was about 106.85% of the measured change. The profile term removed about 6.85%.

For example, on the nine-point grid with spacing 1/64 we compared speeds .9614565 and .9618565. The center crossed zero about .001689 time units earlier at the higher speed. The y contrast also changed sign earlier, by only .000108. The center crossed **after** this second clock at the lower speed and **before** it at the higher speed. That reverses the y sign at the event. The local winding changes from +2 to 0.

## What we got wrong

We predicted a positive fixed-time contribution. Only the coarse 1/16 grid gave that sign, about +1.1% at both speed spans. The other six grids gave negative contributions on both spans. The shift of the y-contrast zero itself reversed direction with refinement. These 12 misses also broke both all-grid sign forecasts. All 14 pairs resolved a fixed-time difference above the planned margins, ruling out a pure timing explanation at those scales.

Of 139 [checks](controls.csv), 125 passed and the 14 sign forecasts above failed in both calculations. The two finest stencils agreed on sign, and the difference between the speed spans was small on every grid.

## How we separated the two effects

Take two speeds at equal distances below and above a fitted transition in [287](../287-passage/). The contrast b(t) is the real field one lattice step along y minus the real field at the center, divided by the squared spacing. At a center sign crossing this is precisely the B used to find the degree in [281](../281-centre/). Between samples we use straight lines.

1. Read each launch at its own center time. Subtract the slower launch's contrast from the faster launch's contrast to get the total change Δ.
2. Read each launch at **both** times. Within each launch subtract the later reading from the earlier one. Their average is the timing contribution D.
3. At each common time subtract the low-speed profile from the high-speed one. The average is the fixed-time contribution S.

The [identity](PLAN.md) Δ=D+S is exact. Each term can have either sign. The comparison reuses the measured fields without changing the equation, and only the original center crossings determine degrees. Reading one launch at another's time is a diagnostic.

The [table](clocks.csv) gives exact ratios for the saved binary64 samples. LL and HH are the original readings. In LH and HL the first letter selects the launch and the second selects the time. YL and YH are the times when the y contrast itself passes through zero. The last two columns measure each profile at the midpoint of those times. Run `python -B check.py --details` here to reconstruct all [decisions](controls.csv) from 287. The test cannot bound numerical error relative to the exact differential equation.
