# 91 · A starting angle steers two clouds

**Two clouds prepared without translation still carried axial momentum together.** Their faint outer fields overlapped. Canceling the momentum on each side changed the two center displacements just as predicted. At separation 48 all eight new first-beat tests passed. Repeating the same prediction over many beats worked best at the largest separation.

For example, with rotation rates 0.984 and 0.976, one center moved about four times as far as the other. The intervention made the two displacements nearly equal in size. The numbers below give the part of the motion that reverses when we switch the right starting angle from +π/2 to −π/2. We take half the difference of the two readings. Positive displacement means motion to the right.

| Right rate | Launch | Predicted left, right | Measured left, right | Impulse error |
| ---: | --- | ---: | ---: | ---: |
| 0.976 | Original | +0.0432, −0.1799 | +0.0425, −0.1795 | 4.74% |
| 0.976 | Momentum canceled | +0.0921, −0.0840 | +0.0921, −0.0831 | 4.76% |
| 0.980 | Original | +0.3195, −0.6790 | +0.3145, −0.6758 | 4.41% |
| 0.980 | Momentum canceled | +0.4755, −0.4556 | +0.4708, −0.4517 | 4.47% |

These are the four primary comparisons at spacing 1/3. Four more used spacing 1/2. The [plan](PLAN.md) required both displacement signs, absolute errors below the larger of 0.001 and 25% of the prediction, and less than 25% relative RMS error in the impulse curve. Across all eight comparisons the largest component error was 4.85% and the largest impulse error was 10.51%. No observed displacement or timing entered these forecasts.

## How the angle enters twice

We followed [88](../88-beats/) and used the axially symmetric fields F = (u, Re v, Im v). Individually the [steady clouds](../16-profiles/) rotate in an internal plane and stay in place. Add the fields and their velocities. Each side has centered starting momentum

```text
Pᵢ = −∫ᵢ F_t · ∂z F dV.
```

This product contains terms from the two different clouds. At a quarter turn of relative phase, both sides can carry momentum in the **same** direction. Reversing the angle reverses that contribution.

There is also a force across the midplane. As in [71](../71-tails/), approximate v by the sum of two stationary shapes rotating at different rates. In the small outer fields the leading force into the left half is the midplane integral of

```text
½ (|∂ρ v|² + |v|² − |∂z v|² − |∂t v|²).
```

Here ρ is distance from the axis. Keep the cross term. It gives A cos(Δt − δ), where δ is the starting right angle, Δ the difference of the two time-step corrected rates, and A is computed from the two static profiles. The force on the right has the opposite sign. Integrate once to get impulse, the change in momentum. Integrate again, dividing by each cloud's rest energy Eᵢ, to estimate displacement. At the nominal beat time T = 2π/|Δ| this gives

```text
Δz_left  = T (P_left  + A sin δ / Δ) / E_left
Δz_right = T (P_right − A sin δ / Δ) / E_right.
```

The predicted impulse returns to zero at T. The clouds moved while momentum was changing. In the first row of the table the measured phase-sensitive impulse peaked at 0.01563 and was about 0.000003 at T = 783.72.

**Do we need both terms?** On the original primary launches the RMS displacement error across both sides and both grids was 0.00610. Keeping only the force gave 0.14672. Keeping only the initial momentum gave 0.32902.

To remove Pᵢ we changed the velocity within radius 12 along the local axial gradient, weighted smoothly to zero at that radius. The initial shapes and midplane velocity stayed fixed. The residual centered momenta were below 10⁻¹⁰ and the largest fractional change in initial half charge was below 0.0000047. This intervention can excite other motions too. The position measurement is the centroid weighted by |v|⁴ in each undamped half. Converting the momentum of a whole half to the speed of that centroid is an approximation.

## Which parts survive?

The two main grids included the additional right rate 0.978, for which [71](../71-tails/) had already studied early currents. This gives twelve ±π/2 comparisons at each separation, counting both grids and both launch methods. Each comparison needs both angle signs. We used the **same** force and initial momentum to predict j times the displacement at time jT.

| Separation | First displacement | First impulse | Both at T | Both angle signs still measurable at 8T | Displacement passes through 8T |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 40 | 10/12 | 8/12 | 8/12 | 0/12 | 0/12 |
| 48 | 12/12 | 12/12 | 12/12 | 8/12 | 8/12 |
| 56 | 12/12 | 12/12 | 12/12 | 12/12 | 12/12 |

At separation 40, rate 0.980 broke the impulse forecast on both grids with both preparations. At h = 1/3, the original launch gave (+2.544, −3.712), against (+1.918, −3.459). The impulse error reached 40.4%. The displacement forecast already failed at the first beat. After cancellation it first failed at beat two. At separation 48 this same rate first failed at beat five or six. At 0.978 and separation 48 the first failure came between beats 11 and 15 across the standard and wide boxes. None of these extended comparisons passed through beat 16.

Some trajectories stopped meeting the measurement conditions before the end. We stopped counting when a fixed launch-center reading became too small or its phase step failed, or when either peak, position or midplane power failed the [separation tests](PLAN.md). We kept those cases in the denominators. Thirty-two of the 154 launches lost eligibility. Moving away from a fixed probe can be sufficient. We cannot infer a merger or disappearance from that cutoff.

The half difference also removes motion common to the two starts. Here are individual first-beat examples from h = 1/3.

| Separation, right rate, original launch | +π/2 shifts | −π/2 shifts | Half sum |
| --- | ---: | ---: | ---: |
| 48, 0.976 | +0.0439, −0.1802 | −0.0410, +0.1788 | +0.0015, −0.0007 |
| 48, 0.980 | +0.3432, −0.7013 | −0.2857, +0.6503 | +0.0288, −0.0255 |
| 40, 0.980 | +3.7010, −4.5104 | −1.3879, +2.9146 | +1.1566, −0.7979 |

All six ±π/4 displacement comparisons at 0.978 passed at T. At separation 40 their impulse errors were 28.9% and 29.5%, above the quarter-turn impulse tolerance. For δ = 0 or π the nominal displacement is zero. At h = 1/3 and separation 48, the first readings were (+0.00588, −0.00574) and (+0.00501, −0.00081). These small shifts built up to more than one unit on the left by beat 16. The model assumes the original separation and shapes throughout.

## Did the turn-count correction from 88 survive?

In [88](../88-beats/) we noticed **after** the runs that one timing correction passed all 20 long comparisons at separation 48. This time we tested it in advance, using single-cloud controls at matching locations. At the first upward crossing of a difference of j turns let Kⱼ denote the measured left count. The forecast uses future readings from the separate controls, plus only the first paired beat.

```text
Kⱼ predicted = Kⱼ isolated + j (K₁ paired − K₁ isolated)
```

Every beat from 2 through 8 had to agree within 0.25 turn. Here the two angle signs count as separate runs. The 0.978 wide-box extension used the same separation of 48.

| Separation | Paired runs with all inputs through beat 8 | Passes with correction | Passes using j K₁ alone |
| ---: | ---: | ---: | ---: |
| 40 | 6/24 | 1/24 | 0/24 |
| 48 | 20/24 | 6/24 | 0/24 |
| 56 | 24/24 | 10/24 | 0/24 |
| 48, wide box | 8/8 | 2/8 | 1/8 |

**The earlier perfect result did not generalize.** All six passes at 48 in the standard box used the finer main grid. None of the sixteen extended runs in the two boxes passed through beat 16. The additional h = 1/4 runs tested only beat two. Ten of twelve corrected counts passed there.

Box size mattered. In the original +π/2 launch at 0.978 and h = 1/3, damping in the left half had absorbed 0.14843 charge by time 7,992, versus 0.00030 in the larger box. The maximum uncorrected count error through beat eight dropped from 19.70 to 0.256 turn. The corrected error changed from 0.343 to 0.365 turn. The clock is sensitive to small changes in rotation over many turns. These comparisons cannot assign all drift to the boundary or establish phase locking.

## Numerical checks

* Reflection exchanged the two measured displacements and reversed their signs through the first beat to within 1.1 × 10⁻¹¹. The six h = 1/4 comparisons at 0.978 differed from h = 1/3 by at most 0.0051 in either first displacement. The two wide-box comparisons at h = 1/3 differed from the standard box by at most 0.00052. These changes passed the planned tolerances.
* The [solver](momentum.cpp) adds momentum accounting to the [charge and energy step of 65](../65-coupling/flux.cpp). The centered launch momenta differ from the backward half-step readings in the history. For the latter we multiply each time increment by minus the centered spatial gradient of its later layer and integrate. Taking a time difference gives the midplane and outer-wall stresses, damping and a residual because the centered gradient of the potential differs from its derivative times the centered gradient of the field.
* Over the first beat in the primary comparisons, the phase-sensitive integrated residual reached 5.72% of predicted impulse in RMS on h = 1/2 and at most 2.61% on h = 1/3. The damping term was below 0.21% and the wall term below 10⁻⁸ of predicted impulse. Across all saved times, absolute errors in the discrete momentum ledgers were below 1.1 × 10⁻¹¹. Charge and energy accounting errors were below 1.1 × 10⁻¹⁰. Ledger closure checks the numerical identity. It cannot validate the approximations in the forecast.

Run `python run.py 91` for [launches.csv](launches.csv), [history.csv](history.csv) and [cycles.csv](cycles.csv). The [driver](recoil.py) runs 120 paired and 34 single launches. The `angle` column uses quarter turns. The `separation` column gives the full distance. History times are 24 units apart. Add `wall_l` to `pl`, subtract `stress`, `damp_l` and `chain_l` for the left balance. For the right, add `stress` to `pr` and subtract `wall_r`, `damp_r` and `chain_r`. In the cycle table `nominal` is the time used for displacement. The observed count uses a separate interpolation at the first measured crossing. Blank readings were unavailable. Trials 84 and 108 recorded an extra upward crossing of one target.

Run `python experiments/91-recoil/check.py --details` for the [independent checks](check.py). They reconstruct the static stress from the difference between two opposite-phase fields, the momentum intervention from complex profiles, the displacement and turn counts from the recorded brackets, and the forecast errors.
