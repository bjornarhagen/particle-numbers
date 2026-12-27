# 91 · Can a starting angle steer two clouds?

In [88](../88-beats/) the two center motions looked very unequal. For example, at separation 48, target 97 and right phase +π/2, the centers moved about +0.019 and −0.116 in one nominal beat. A simple stress estimate gave +0.051 and −0.045. Including momentum in the overlapping tails gave about +0.020 and −0.115. This example suggested the following test. We will use new rates, change the separation, remove the initial momentum and try to predict repeated motion.

## Prediction from the initial fields

Use the real and complex fields F = (u, Re v, Im v) and axial coordinates of [65](../65-coupling/). Each stationary cloud rotates internally with no translation. Add both v profiles, and add their u deviations from vacuum. Start the right direction at angle δ relative to the left. Use the time layers of [71](../71-tails/) with step d = 0.4h.

The initial centered velocity is g. Measure each half's initial axial momentum

```text
Pᵢ = −∫ᵢ g · ∂z F dV.
```

Use centered differences with reflecting ghosts. The cross terms of g and the other cloud's gradient need not cancel. A nonzero total momentum is part of the launch even when each cloud by itself would be stationary.

**Intervention.** Repeat the ±π/2 launches with each initial half momentum set to zero. Add a velocity aᵢ χ ∂z F on side i, where χ = max(0,1 − r²/144)² and r is distance to its launch center. Set aᵢ = Pᵢ / ∫ᵢ χ |∂z F|² dV. This leaves all starting fields and the midplane velocity unchanged. Check the canceled half momenta to 10⁻¹⁰ and the relative change in each half charge to 0.2%. The velocity change can excite other motions.

Treat the stationary tails as a weak interference pattern. To leading order in v near vacuum, the axial momentum flux into the left half is the area integral of

```text
½ (|∂ρ v|² + |v|² − |∂z v|² − |∂t v|²).
```

Retain the cross term of the two rotating profiles Vₗ and Vᵣ. Drop the separate self stresses, changes of shape and separation, higher powers and the smaller u tails. Our predicted force on the left is A cos(Δt − δ), where

```text
A = ∫ [(1 − wₗwᵣ)VₗVᵣ + ∂ρVₗ ∂ρVᵣ − ∂zVₗ ∂zVᵣ] 2πρ dρ
Ω(w) = 2 asin(wd/2)/d
Δ = Ω(wₗ) − Ω(wᵣ)
T = 2π/|Δ|.
```

Evaluate the static profiles at the midplane with centered derivatives and cell-area weights. For inertial masses use each isolated rest energy Eᵢ from [16](../16-profiles/) at radial spacing 1/16 and radius 128. Predict displacement by integrating momentum divided by Eᵢ. Use sₗ = +1, sᵣ = −1.

```text
Impulse into left = A [sin(Δt − δ) + sin δ]/Δ
Δzᵢ(t) = {Pᵢt + sᵢ A [cos δ − cos(Δt − δ) + Δt sin δ]/Δ²} / Eᵢ
Δzᵢ(jT) = j T [Pᵢ + sᵢ (A/Δ) sin δ] / Eᵢ.
```

This identifies an important difference between displacement and momentum. After one nominal beat the predicted stress impulse has returned to zero while the displacement can be nonzero.

## Launches

Use the same damping, cell geometry and solver as 88. Angles below are right minus left. A standard box has radius 48 and axial half-width 80. The wide box has radius 72 and half-width 104.

* On h = 1/2 and 1/3 start wₗ = 0.984, wᵣ = 0.976, 0.978 or 0.980, at full separations 40, 48 and 56. For each rate and separation use both ±π/2 offsets, with and without the momentum intervention. Evolve the four individual profiles separately at the corresponding positions for each separation.
* With wᵣ = 0.978 also use ±π/4, 0 and π without intervention at every separation. At separation 48 reflect the +π/2 cases by exchanging the rates and using −π/2, with and without intervention. The earlier short 0.978 phase-offset tests in 71 are precedent. Use 0.976 and 0.980 for the primary new comparisons.
* Aim for eight nominal beats, extended to sixteen at separation 48 and wᵣ = 0.978 except for the reflection check. For each beat allow 2π/|wₗ − wᵣ| rounded **up** to the next multiple of 24. The common left single uses the longest duration needed at its separation.
* Repeat the four ±π/2 tests with wᵣ = 0.978 at separation 48 and both single controls on both grids in the wide box, for sixteen nominal beats. Also repeat those six settings at **each** separation on h = 1/4 in the standard box for two nominal beats. Total 154 physical launches.

## Measurements and failure rules

1. **Accounting.** Use the discrete half-charge, work and energy checks of 88. Also check both axial momenta after every saved interval using the discrete momentum stress at the midplane and walls, damping and the residual of the potential chain rule. Require absolute errors below 10⁻⁷. Report these corrections separately, since exact accounting alone cannot establish physical accuracy.
2. **Where are the centers?** Every 24 time units use the axial centroids with |v|⁴ weights over the two undamped halves. Require each peak power > 0.04, both centroids at least 10 from the midplane on their own sides, and midpoint power less than 1% of the weaker peak. Read both phases at the launch centers every 1.2 units as in 88, requiring magnitudes above 0.05 and positive increments below 0.9π. A failed test ends resolved comparisons. Keep losses and missing beats in denominators. Interpolate linearly at common times.
3. **Primary forecast.** At time T subtract each launch centroid. Compare the odd part of the two motions under δ → −δ, half their difference. For both 0.976 and 0.980 at separation 48 require both displacement signs correct and both absolute errors below max(0.001, 25% of the absolute prediction), with and without momentum removal on both grids. Require integrated midplane stress over the first beat to match the predicted impulse within 25% RMS relative to the predicted curve, using the same odd part and the 24-unit samples. Test separation 40 and 56 separately. Compare the two-term displacement against stress alone and launch momentum alone using the same measured centroids. Include the individual displacements and even part to expose large shared drift.
4. **Other angles and resolution.** At 0.978 test the two odd ±π/4 motions against the same displacement rule at T. At 0 and π report residuals against zero. Require reflection of the two +π/2 trajectories at 48 to exchange the measured displacements with signs reversed within 0.001 through the first beat. Compare the two finer spacings and the enlarged box with the standard h = 1/3 data at each setting's own T, using the same 0.001 or 25% tolerance relative to the standard h = 1/3 reading.
5. **Extrapolation.** With no refit predict j times the initial displacement forecast at jT. Require the same two-core error criterion through j = 8, and separately through 16 where extended. Report the first failure and any loss of the two peaks. A fixed separation in the force calculation becomes suspect when the clouds approach or move apart.
6. **Count drift.** Independently retest the exploratory correction from 88 on all unreflected ±π/2 settings. Compare differences of center advances from launch. At the first upward crossing of difference j let Kⱼ be the left count. Use the corresponding separate single runs at the same separation and on the same grid to predict Kⱼ = Kⱼ isolated + j (K₁ paired − K₁ isolated). Require absolute errors below 0.25 turn on every beat 2 through 8. Report the extended horizons and compare with j K₁ paired. Single controls are time-matched auxiliary data, so this uses additional simulations. The test does not establish phase locking.
