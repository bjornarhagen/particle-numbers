# 69 · Can the same cloud read different sums?

This extends the pulse design in [67](../67-drive/). We know the free vibration frequency and the linear addition rule. Before running the following pulse histories we fix the calibration, decoding and tests here.

## One calibration, sixteen unseen histories

Use the spherical cloud at w = 0.988. On each grid apply **one** positive reference push of size 0.0001. Use no four-push history for calibration. Choose the angular frequency σ on that grid from the linear calculation of [37](../37-spectrum/). Fit the charge inside radius 12 from 4,000 up to 10,000 after the single push to a constant plus Re(C exp(iσt)). Retain the complex coefficient C, including its phase. The primary comparison is this charge signal. Save the central magnitude as a second observable.

For each four-push train, set t=0 immediately after the last push. Fit the same function over 10,000 ≤ t < 16,000. Divide its complex coefficient by C and by the ratio of push size to reference size. This gives a reading Z in units of one weak push. The decoder knows the grid, spacing, push strength and timing reference. It receives no pulse signs. Use only the late signal to read out the word. Keep all sixteen possible ordered words of four signs s₀ through s₃, including net zero.

## Why timing might change the answer

Let P = 2π/σ on the main grid and D be the time between pushes. In a linear response, a push j contributes sⱼ exp[i(3−j)σD] when referred to the last push. Sum those four contributions using each grid’s actual σ and the scheduled D. Record this complex prediction separately from the ideal targets.

| Nominal D | Ideal reading | Classes to decode |
| --- | --- | --- |
| P | s₀ + s₁ + s₂ + s₃ | −4, −2, 0, 2, 4 |
| P/2 | −s₀ + s₁ − s₂ + s₃ | −4, −2, 0, 2, 4 |
| P/4 | (s₃ − s₁) + i(s₂ − s₀) | Real and imaginary parts independently −2, 0 or 2 |

Choose the nearest class to Z in the complex plane. Treat a tie within 10⁻⁹ in distance as unresolved. We predict correct decoding and distance below 0.20 from the ideal target for **every weak word**. Test whether the simple sum alone can predict the other two schedules by comparing histories with the same sum.

What can we read without a clock? Separately decode using only |Z|, comparing with the magnitudes of all candidate classes and retaining ties. Report the fraction uniquely identifiable and whether the correct class is among those tied. Also rotate the measured coefficient alone by half a turn to challenge the sign readout with a shifted phase reference. In this decoding rule two opposite nonzero classes have exactly equal target magnitudes. This does not exclude small nonlinear changes in signal size.

## Controls and limits

* Use the solver, profile, damping layer and phase push of 67. Main h=0.25 and dt=0.1, fine h=0.125 and dt=0.05. The outer radius is 320. Round each nominal spacing to the nearest main time step once. Use that same physical spacing on both grids. Sample every 10 time units through 16,000 after the final push. Save the time series. Check charge balance including absorption and maximum charge jump at a kick, each below 10⁻⁷ of the launch charge.
* Run every word on the main grid for all three spacings with weak pushes 0.0001. For full and quarter periods also test strong pushes 0.03. Repeat **all** four full- and quarter-period groups on the finer grid. Including the two calibrations this gives 146 trajectories.
* Challenge the same accuracy test with strong pushes and the same calibration. Compare the largest spread between histories with identical ideal targets. To control for imperfect spacing, subtract each word’s actual complex prediction before comparing the residuals. A pairwise difference above 0.25 after subtraction is a candidate effect of history. Require the same two histories to exceed the threshold on both grids for a repeatable finding. Report weak results as a baseline. Compare observed errors with a direct single-frequency waveform prediction so a good fitted coefficient cannot hide a large residual.
* A successful readout concerns the chosen observable over a finite window. It cannot show that the entire field is equivalent for two histories, that the phase is a conserved integer or that the cloud selected these timing rules on its own.
