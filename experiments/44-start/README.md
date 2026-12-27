# 44 · Where did the extra charge come from?

**The initial vibration left a separate pulse in the measurements.** Including the predicted change in mean shape, rotation rate and second harmonic brought the measured charge rate within 1.4% of the prediction in all 18 repeats. Under the linear launch of [42](../42-decay/), the same comparison missed by 6–153%. This supports a launch transient as the cause of most of the excess. We changed all three corrections together.

We kept the same grid, target charge, nominal amplitude, two directions of displacement, absorber and time windows. All these clouds first radiate at the third harmonic. The corrections use only the background and **nonpropagating** harmonics. We supply no outgoing third harmonic at launch.

## One test with three predictions

Double the nominal vibration amplitude from 0.0004 to 0.0008. If the outgoing amplitude scales as the cube of the vibration, the charge per unit time should multiply by 2⁶ = 64. Dividing by the amount of action stored in the vibration removes two powers of amplitude. The fractional amplitude drop over a short interval should multiply by 2⁴ = 16.

| Main-grid w | Charge rate factor in 42 | Charge rate factor here | Fractional amplitude drop factor here |
| ---: | ---: | ---: | ---: |
| 0.9893 | 35.89 | 64.38 | 16.14 |
| 0.9895 | 52.82 | 64.56 | 16.10 |
| 0.98955 | 55.50 | 64.53 | 16.15 |

Each factor compares averages over two opposite starting phases. The third prediction concerns the **absolute** rate. We reuse the coefficient F and action J₂ computed in 42. The charge rate divided by F times the mean of A⁶ was 0.9981–1.0139 over all 18 launches. The measured slopes of A⁻⁴ agree with 6F/J₂ within 2.42%. The most accurate of these two tests is the direct absorber measurement. The center slopes were already within 1.76% in 42 and did not uniformly improve.

At w = 0.9893 and amplitude 0.0004 the predicted charge rate is only 4.92 × 10⁻¹⁸. Over 96,000 time units this amounts to 4.73 × 10⁻¹³, smaller than the error in the global charge balance. We integrate the damping term locally. The absolute precision of such small rates remains uncertain despite consistent amplitude scaling. We use a finer grid at w = 0.9895 and 0.98955 and a larger radius at 0.9895, all at the larger amplitude.

## Prepare the vibration through second order

Use A for the requested central amplitude. Inside the rotating frame the first-order mode of [40](../40-emission/) is x cos β in u and y cos β + i z sin β in v, with β = σt + initial phase. Here x, y and z denote the actual mode fields before multiplication by r. Add the following terms multiplied by A².

```text
u     mᵤ + a cos(2β)
v     mᵥ + b cos(2β) + i c sin(2β)
```

Expand the cubic force at the steady fields U,V. Let Cᵤ,Cᵥ be its coefficients of cos²β, Sᵤ,Sᵥ those of sin²β and T the imaginary coefficient of cos β sin β. They depend only on the first-order fields.

```text
Cᵤ = −3Ux² − g(Uy² + 2Vxy)        Sᵤ = −gUz²
Cᵥ = −g(Vx² + 2Uxy) − 48Vy²       Sᵥ = −16Vz²
T  = −(2gUx + 32Vy)z
```

Solve the [linear system of 37](../37-spectrum/) at twice the breathing frequency with source (Cᵤ − Sᵤ, Cᵥ − Sᵥ, T)/2. Solve the static amplitude equations with (C + S)/2 for the mean m at fixed w. Take the mean phase change to be zero.

Let θ be the steady angle per step, d the time step, Ω = sin θ/d and ψ = σd. The average second-order change of the adjacent-layer charge at fixed w has coefficient

```text
Q₂ = 4πh Σ r² [ Ω {2V mᵥ + (y²+z²) cos ψ / 2} + cos θ sin ψ yz / d ].
```

Cancel it by changing w by D A², where D = −Q₂/Q′(w). Add D times the derivative of the steady profile to m. The angular frequency then shifts by D A² / √(1 − (wd/2)²). At w = 0.9895 on the main grid the coefficient of this shift is 5.8867. An independent estimate J₂ dσ/dQ from differencing nearby profiles gives 5.8867 as well. This consistency check uses the same small-amplitude approximation.

Finally, correct the older layer to match the charge as in 40. Before that last adjustment the charge error is below 6% of the original linear launch error for every matched case. After evolution, the measured amplitude differs from the requested one by at most 0.013%, compared with up to 3.02% in 42.

## Reproduction

Run `python run.py 44` for the [computed corrections](corrections.csv), [launches](trials.csv) and [measurements](windows.csv). The last two tables have the same format as 42. The analysis uses the same four windows and slope definitions. `python verify.py` checks the full centered equation through second order using positive and negative amplitudes, compares charge and frequency derivatives by finite differences and checks all 18 matched outcomes. [45](../45-weak/) tries the same preparation on the much weaker lines measured in [41](../41-wavelength/).
