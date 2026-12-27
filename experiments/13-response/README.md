# 13 · Can we move one peak without moving the other?

**Mostly, over the time we tested.** We nudged one peak upward in one copy of the cloud and downward in another. The targeted peak responded much more than its companion in all eight disturbances. A smaller response reached the companion, particularly when we nudged the larger peak.

The two concentrations started about 17–19 units apart at time 40. Left alone, they moved 28–32 units apart by time 100. At each peak the average internal direction kept rotating, making roughly 8–9 revolutions over this interval.

## How much did they move?

For each target we used half the difference in vertical position between the two opposite nudges at time 100. This cancels the motion common to both runs. A difference of six units between the copies gives a response of three units. The table shows the range across the eight main trials in model units.

| Target | Response of the target | Response of the other peak |
| --- | ---: | ---: |
| Smaller | 2.916–3.834 | 0.006–0.019 |
| Larger | 1.992–2.289 | 0.076–0.114 |

In each trial the companion's response was under 6% of the target's. Measuring the center of signed charge inside the unperturbed peak's moving sphere gave smaller displacements with the same ordering. The result also held for disturbance 1 on a finer grid and in a wider box.

The two targets have different sizes and the nudges add different amounts of energy. This comparison measures where the response appears. It cannot establish a direction of influence that applies to other disturbances or to other types of kick.

## How much internal rotation stayed nearby?

Without a nudge, the signed charge inside a moving sphere of radius 8 at time 100 was **69–79%** of its time-40 value for the smaller peak and **96–102%** for the larger one. These are ratios of two readings. The spheres can gain rotation from their surroundings. The smaller peak steadily lost concentration over much of this interval.

We also measured current across a fixed dividing plane halfway between the original centers. In the undisturbed branches the sum of crossings in both directions was 3.6–5.8% of the whole cloud's Q. The net change of charge on either side was below 1.1% of Q. Waves outside the peaks and repeated crossings count too. This calculation cannot identify which peak a given amount of charge came from.

For a bond pointing from the smaller peak's side i toward the other side j, we accumulate the signed outward amount

```text
F = h dt [Im(v_i) Re(v_j) − Re(v_i) Im(v_j)].
```

This follows by inserting the undamped [05 update](../05-coupled/coupled.cpp) into the adjacent-layer charge in [10](../10-cloud/). Terms parallel to v contribute zero. Interior bonds cancel in pairs. [exchange.py](exchange.py) sums positive and negative contributions separately before each step, with no flux through the reflecting walls. The net flux must agree with the change in the half-box charge. The gross amounts depend on the grid faces used to approximate the oblique plane.

## Reproduce

Run `python run.py 13` from the root. The reference uses the [offset start](../11-phase/) at Q = 500 and g = 4.5. The main cube has walls at ±45, spacing 0.75 and time step 0.25. For disturbance 1 we repeat with walls at ±60, and separately with spacing 0.5 and time step 0.2. A smaller cube at ±30 repeats the original geometry through time 80. The other runs stop at 100. Reflections can influence the results.

1. At time 40, label the two largest half-peak components by the charge within radius 8 of their power centroids. Keep these labels even if the brightness ranking changes. Save the state and make five branches per cloud, one unchanged and four nudged.
2. For a nudge, rotate v on both stored time layers by θ = ∓0.12 (z − z₀) W(r). The distance r and height z₀ refer to the target's initial centroid. W is 1 through radius 4, follows half a cosine down to 0 at radius 8 and stays 0 beyond it. This preserves power and adjacent-layer charge in every cell at the instant of the nudge. It changes spatial gradients and raises the total energy by about 0.12–0.27%. [kicks.csv](kicks.csv) records the initial checks and endpoint energies.
3. [track.py](track.py) follows the centroid weighted by |v|⁴ on each side of the fixed plane. An exploratory local peak tracker jumped by up to 6.1 units when the larger peak changed shape. The whole-side centroid moved less than 1.1 units between samples. The radius-8 spheres stayed disjoint and inside the box. They can cross the fixed plane slightly. The tracking rule would be unsuitable if the peaks traded sides.
4. [tracks.csv](tracks.csv) records the centers, charges and mean v within radius 6 every two time units. We add the principal changes in the angle of the mean to estimate temporal cycles. No sampled angle step exceeded 2.1 radians in the main undisturbed runs. This assumes no missed revolutions. The columns `field_change` and `power_change` give relative L² field and L¹ power differences inside the unperturbed radius-6 sphere. The column `z_charge` uses the unperturbed radius-8 sphere for both nudges.
5. [balance.csv](balance.csv) contains the undisturbed current and half-box balance in units of charge. All 55 branches conserved total charge within 10⁻⁹ relative error at the samples. The relative change in centered energy between time 40 after the intervention and the last sample was under 0.01%.

Each build saves side views for disturbances 1 and 5, integrating power along y. Run `python verify.py` to check the saved results and synthetic tracking and current tests. [Experiment 14](../14-isolation/) tests whether each part can remain concentrated without its companion.
