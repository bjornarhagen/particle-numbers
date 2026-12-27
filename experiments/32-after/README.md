# 32 · Does early expansion predict lasting loss from the core?

**In 136 spherical runs, early expansion and later loss from the core agreed.** In all 80 expanding runs the charge inside radius 30 was below 0.14% of the launch charge at every sample over the final 20,000 time units. In the other 56 runs it stayed above 99.8% over that interval.

In [28](../28-shaping/) we tested for a first excursion. Here we continue through time 80,000 with a distant absorber. The field depends only on radius. We can therefore follow it longer on a finer spatial grid than in [34](../34-open/), where the same comparison includes 3D distortions.

| Phase | Size 0.85 | Size 1.05 |
| --- | --- | --- |
| Standard, r²/(100 + r²) | Return, concentrated | Expand, spread |
| Proportional to r² | Expand, spread | Expand, spread |
| Optimal at the minimum | Expand, spread | Expand, spread |
| Standard with its leading slow response canceled | No excursion recorded, concentrated | No excursion recorded, concentrated |

Both signs gave these classifications on all eight grid and charge settings. There are also eight no-flow controls. Size compares with the predicted threshold for the standard phase. The exact extra energy at each size is the same for all four patterns on a given starting state.

## Follow one launch

On the main grid, 0.25 above the minimum and at size 0.85, the standard outward push returned at time 695. Its equal-energy quadratic counterpart passed the expansion mark at 460. The central amplitude fell below half its value at the minimum at 760. The charge inside radius 30 first fell below 10% of its starting total at 1,605. Reversing the quadratic push delayed the three readings to 805, 1,105 and 1,945. Across all expanding cases the 10% crossing ranged from 1,440 to 4,925.

The absorber had removed 65.17–65.93 charge units from the spreading solutions by the end. Some charge remained outside radius 30. The late measurements cannot rule out a future return or establish permanent stability for the concentrated cases.

## Method

Use the stationary solve from [20](../20-fold/) and the compact solution above the minimum from [21](../21-barrier/). The main grid has spacing 0.25, outer radius 320 and time step 0.1. Use excess charge 1/4, 1/16, 1/64 and 1/256. Repeat the middle two offsets with outer radius 448 and separately with spacing 0.125 and time step 0.05. Set the damping to zero through three quarters of the radius, then raise it quadratically to 0.6 at the edge.

For the optimal phase g in 28 write φ = rV and b for the part of r ∂V/∂w perpendicular to φ. Multiplying L(φg) = b by φ and using Lφ = 0 leaves a difference of neighboring fluxes. Summing from the outside gives

```text
gᵢ₊₁ − gᵢ = h² Σⱼ₍ⱼ>ᵢ₎ φⱼ bⱼ / (φᵢ φᵢ₊₁).
```

Remove its projection from the standard phase to cancel the leading velocity. For a launch profile with ψ = rV at the chosen excess, match the finite extra energy (8π/h) Σ ψᵢ ψᵢ₊₁ sin²(k Δgᵢ/2) for each phase. Compute charge with the adjacent layers of [17](../17-radial/). Total charge plus charge removed at the absorber stayed within 2 × 10⁻¹¹ of the target.

Read every five time units. Use the central-amplitude excursion test in [24](../24-release/) and record the extrema inside radii 12 and 30 between times 60,000 and 80,000. The [summary](trials.csv) includes the extrema over all those readings. The [history](history.csv) keeps every 500 units, every 50 through 4,000 and all recorded exit, half-amplitude and spread times. This shorter record checks the bounds without reproducing every extremum.

Run `python run.py 32` to regenerate both tables and `python verify.py` to check the matches, event samples, charge balance and late ranges.
