# 19 · Does the direction of the current still matter in 3D?

**Yes. Two uneven clouds can start with the same brightness, total charge and energy, then develop very different centers.** With inward current a diffuse cloud gathered into a pulsing core. With outward current the center faded. The distinction survived all ten diffuse comparisons. A compact cloud stayed concentrated with either current.

[17](../17-radial/) imposed spherical symmetry. Here we let all four real components of the two fields evolve on a 3D grid. The visible power |v|² initially hides the difference between each pair. The internal direction changes with distance in opposite ways.

## Where the charge went

The table gives signed charge inside a sphere of radius 12 at time 1,600. It uses the original box and a phase change bounded by 0.08 radians. Each diffuse range covers three uneven starts. The compact rows use the first disturbance only.

| Starting shape | Total Q at launch | Inward | Outward |
| --- | ---: | ---: | ---: |
| Diffuse | 70 | 52.84–53.60 | 2.47–2.83 |
| Diffuse | 80 | 65.04–68.61 | 2.97–3.22 |
| Compact | 70 | 65.47 | 65.98 |
| Compact | 80 | 77.52 | 77.63 |

The result holds over an interval and away from the center. Across **all** diffuse pairs, at every sample from time 1,200 through 1,600 the inward cloud held over 60% of the starting charge inside radius 12. The outward one held under 8%. Even the best cube of side 12 anywhere in the box held under 2% in the outward runs, versus over 29% in the inward runs.

For the first diffuse Q = 80 pair we separately halved the phase change, halved the time step, reduced the grid spacing and moved the absorbing boundary farther away. Every pair still separated. The small amount left near the center depends on the boundary. Widening the box changed the final outward reading inside radius 12 from 3.10 to 0.35 and inside radius 30 from 28.27 to 7.85. The original box allowed a substantial return. These runs cannot establish eventual dispersal or permanent survival.

## How to reverse the current

1. Interpolate the [steady solutions](../16-profiles/) to the cube. Use the angular step correction from [17](../17-radial/). Taper the deviation from vacuum between radii 50 and 58.
2. Generate two independent patterns of smooth waves with the [disturbance generator](../08-disturbances/disturb.py), tapered to zero at radius 16. Change the amplitude of v by at most 2.5% and rotate the direction of u locally by up to 0.012 radians. Use identical disturbances in each pair.
3. Give v a phase of k r²/(100 + r²). The charge current is −|v|² times the phase gradient, so positive k points inward. Set u at rest and prescribe v_t = iΩv, choosing Ω from the requested total Q divided by integrated power. Both clouds still rotate in the same direction in time.
4. Initialize the previous layer with the undamped acceleration. Evolve with the [absorber from 15](../15-escape/) in a fixed box. The main runs use walls at ±60, spacing 1, step 0.25 and quadratic friction rising from zero at 40 to 0.6 at 60 along the outermost coordinate. The larger box moves these distances to 72 and 52. The finer grid has spacing 0.75.

Reversing k leaves the initial power, centered energy E and total adjacent-layer charge Q unchanged to the precision of the tables. In the absorbing layer the first centered velocity includes the same factor 1/(1 + γ dt/2) in both runs. The initial adjacent-layer charge inside radius 12 differs by less than 0.004 and the auxiliary energy H by less than 0.00005. At time 20 the inward reading already exceeds its partner by over 0.2 in all twelve pairs. The two diffuse controls with k = 0 also developed concentrations. The disturbed, interpolated profiles need not be stationary on this grid.

Run `python run.py 19` to regenerate [starts.csv](starts.csv), [history.csv](history.csv) and eight projections of |v|² integrated along z. The radius columns are centered at the origin. `max12` gives the best cube as a fraction of launch charge. `python verify.py` checks all 26 launches, the charge and energy balances and the late concentration measurements.
