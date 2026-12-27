# 08 · How long does one turn survive an uneven disturbance?

**A longer observation changed the answer.** At Q = 375 every pattern stayed connected through time 240. All three split by 321. At Q = 425 all three stayed connected and kept their turn through 600.

[Experiment 07](../07-binding/) disturbed two opposite sides equally. We removed that symmetry here. We changed both components of v and the direction of u using smooth random waves in all three dimensions. A single integer turn was present at the start. Q is the total internal rotation. Each row below uses the same three spatial disturbances, in the same order.

## When did each pattern split?

A split starts at the first of three consecutive samples with more than one bright region at **both** 25% and 50% of the current peak of |v|². A dash means we saw no such split by the end of that run. We saved a frame every 3 model time units.

| Q | Disturbance 1 | Disturbance 2 | Disturbance 3 | Observed through |
| ---: | ---: | ---: | ---: | --- |
| 300 | 150 | 177 | 189 | 240 |
| 325 | 171 | 204 | 216 | 240 |
| 350 | 204 | 243 | 255 | 600 |
| 375 | 261 | 321 | 318 | 600 |
| 400 | 459 | — | 558 | 600 |
| 425 | — | — | — | 600 |
| 450 | — | — | — | 240 |
| 475 | — | — | — | 240 |
| 500 | — | — | — | 600 for the first, 240 for the other two |

The initial sweep ended at 240. Stretching near the apparent transition prompted longer runs. At Q = 400 the second pattern was still connected at 600, but the elongation of its bright region reached 0.316. The three Q = 425 runs stayed below 0.050. All three kept over 95% of Q within 12 units of the moving center, with one turn on all three probes at every sample.

This places a change in behavior near Q = 400–425 for these disturbances and observation times. Three examples give little information about the probability of survival. Another disturbance or a longer wait might move that range.

## What the checks tell us

- For the first disturbance at Q = 400, the split started at 459 on the main grid, 411 on a finer grid and 462 in a larger box. The outcome repeated. The exact timing is sensitive to resolution.
- At Q = 300 the corresponding split time was 150 on both grids, in the wider box and with a shorter time step. Halving the disturbance delayed it to 174. At Q = 500 all these controls kept one turn and one connected region through time 240.
- The walls reflect waves. Over these times radiation can return. We use the first sustained split because the later positions of the lobes and any reconnections can depend strongly on the walls.

## What moves with the pattern?

We use all cells, weighted by |v|⁴. The weighted mean gives the center and the plane of least spread gives the orientation. A bright lobe that separates remains in that calculation. With covariance eigenvalues a ≤ b ≤ c, the plane normal belongs to a. We orient it continuously starting at +z. The gap (b−a)/c measures how well defined the plane is. The elongation (c−b)/(c+b) measures how unequal the two in-plane spreads are.

[tracker.py](tracker.py) samples the two components of v on moving circles of radii 4, 5 and 6 using trilinear interpolation. We count signed turns as in 07 at 128 and 64 points, including the closing step. The counts must agree, each angular step must be below π/2 in magnitude and the amplitude must stay at least 0.01. If the gap falls below 0.05 or the circle leaves the grid we also leave the measurement blank. A blank does not establish a lost turn. In particular, once a pattern splits, a plane through both lobes can be poorly defined.

We also keep the original fixed circle at radius 5. The moving and fixed charge measurements use spheres of radius 12. We omit the moving share if that sphere extends outside the box. The tracker checks include a tilted, translated ring with known turns −1, 0 and 1.

## Reproduce

Run `python run.py 8` from the root. Set `WORKERS=1` for one release at a time. Use `python verify.py` for saved-data checks.

1. [disturb.py](disturb.py) calls the [07 profile search](../07-binding/binding.py) at g = 4.5. [starts.csv](starts.csv) records the 15 preparations. The main spacing is 0.5 with walls at ±24. Controls use 0.375 or walls at ±32.
2. Seeds 1, 2 and 3 each specify three sums of 12 sine waves. Directions come from normalized independent Gaussian triples, wave numbers are uniform from 0.2 to 0.8 and phases are uniform on a full turn. Each sum is scaled by √(2/12) and tapered by max(1−r²/16², 0)³. The same physical waves are sampled on each grid.
3. Rotate u locally by ε times the first sum in radians. Add the other two sums to the components of v with a common scale chosen to make the perturbation's spatial L² norm ε times that of v. We use ε = 0.05 and 0.025 for the half-strength controls. This is a norm over the whole field. The pointwise change can exceed 5%. Set the initial angular speed to Q/∫|v|² after the change. Energies can differ between trials.
4. Release with the undamped 3D solver of [05](../05-coupled/) and the time step of 07, 0.4 times the spacing, halved for a control. [trials.csv](trials.csv) records the fields' measurements, including the signed charge from adjacent time layers and the centered energy every 60 units. The build also saves top-down projections of |v|² integrated along z in `projection-Q-seed.npz`, indexed by frame, x, y.
