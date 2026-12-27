# 42 · Can we predict how fast a cloud stops breathing?

**Doubling the initial vibration multiplied the fractional amplitude loss by about 4 when the second harmonic escaped and about 16 when the third escaped.** The first traveling harmonic sets the power of amplitude in a simple loss law. Its calculated strength also predicts the rate without fitting a decay constant.

These are small changes measured over 96,000 time units between the first and last observation centers. The largest fractional drop is 0.077%. We have measured local rates, far short of following a vibration through a full decay time.

## Predictions first, then 40 launches

[40](../40-emission/) first gave us a way to compute a complex outgoing coefficient C from a steady sphere. Looking back at its two overlapping time intervals centered at 30,000 and 55,000, the law below predicted the slopes of all 12 second-harmonic runs within 0.04%. For the third harmonic, four larger launches agreed within 2.1%. The smaller launches gave inconsistent estimates.

Here we computed [13 predictions](predictions.csv) before evolving the fields. We retained w = 0.988 and 0.9895, added five frequencies, used larger displacements and switched to four separate measurement windows. At each w, we compare the observed slope of A⁻² for n = 2 or A⁻⁴ for n = 3 with its own grid's prediction. A denotes the amplitude of oscillation in the central |v|.

| w | First traveling n | Predicted slope on main grid | Launches on all grids | Largest slope error | Largest charge rate error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.983 | 2 | 0.0086791 | 4 | 0.024% | 0.044% |
| 0.986 | 2 | 0.0112268 | 6 | 0.038% | 0.015% |
| 0.987 | 2 | 0.0148190 | 4 | 0.063% | 0.035% |
| 0.988 | 2 | 0.0244973 | 8 | 0.114% | 0.082% |
| 0.9893 | 3 | 31.8328 | 4 | 1.10% | 154% |
| 0.9895 | 3 | 74.4646 | 8 | 1.76% | 38% |
| 0.98955 | 3 | 93.2145 | 6 | 1.66% | 28% |

Errors in the table are rounded up. The large difference in slope values across the two groups is partly a change of units, since we raise the amplitude to different powers. For a direct comparison, the main-grid launches of size 0.0008 lost an average of 752 parts per million at w = 0.988 and 0.752 parts per million at 0.9895.

**The third harmonic exposes a problem with measuring the outward flux.** We separately track signed charge removed by the outer absorber. For n = 2 its rate agrees within 0.082% across all 22 cases. For n = 3 it is 1.06–2.53 times the expected rate, with the worst excess at the smaller launch. The excess fades over the measurement period. [44](../44-start/) tests whether the initial conditions emit an extra transient pulse.

## Where the exponents come from

A breathing mode with amplitude A stores an amount of oscillation proportional to A². We call it action J. For a harmonic oscillator this is the energy of the vibration divided by its angular frequency. Write J ≈ J₂ A². A harmonic at the rotation frequency plus n times the breathing frequency carries away n units of this action per unit charge. Its amplitude in r v is |C| Aⁿ. The outgoing charge rate is proportional to its squared amplitude.

With spatial spacing h and wave number k, put F = 4π sin(kh) |C|² / h. If this one line dominates and there is negligible reflection,

```text
dJ/dt ≈ −n F A^(2n)
d[A^(−2(n−1))]/dt ≈ n(n−1) F / J₂.
```

Since J is proportional to A², the fractional amplitude loss per unit time is approximately n F A^(2n−2)/(2 J₂). Doubling A gives the factors 4 and 16. The corresponding charge rate factors are 16 and 64. These formulas require n > 1 for the inverse-power slope and assume that charge, mode shape and rates change slowly.

A related inverse-square-root decay of a perturbed one-dimensional Q-ball was discussed by [Ciurla, Dorey, Romańczukiewicz and Shnir, section 3.5](https://arxiv.org/pdf/2405.06591#page=11). Here the test concerns the coefficients and change in power in our coupled three-dimensional equations with spherical symmetry.

### Why the factor n on this grid?

Consider a smooth periodic family indexed by the initial breathing phase β. Let q be the three real radial fields r(u−1), r Re(v), r Im(v) at site j and time step m. Angle brackets denote an average over β. In the undamped region the centered update of [17](../17-radial/) gives the discrete balance

```text
I(j,m+½) =   ⟨q(j,m+1) · ∂β q(j,m)⟩ / d
P(j+½,m) = − ⟨q(j+1,m) · ∂β q(j,m)⟩ / h
Δₜ I / d + Δᵣ P / h = 0.
```

Here d is the time step. Take the dot product of the update with ∂βq. The local potential contributes the phase average of a full derivative, which vanishes. Integrating by parts in β on the older time layer and inner spatial neighbor gives the two differences shown. An outgoing wave proportional to exp(i[nβ + ft − kr]) contributes n times its charge flux to 4πP. A reflected wave subtracts its flux. This argument avoids assuming exact conservation of nonlinear continuum energy by the time integrator.

The balance for an entire periodic family is exact. To use it for each launch we approximate the core by one slowly changing vibration. Write its real mode components as x cos β, y cos β + i z sin β in rotating axes, with the radial factor included and central amplitude normalized to 1. Set θ = 2 asin(wd/2) and ψ = σd, where σ is the breathing frequency. Averaging the leading oscillation gives

```text
J₂ = (2πh/d) Σ [ sin ψ {x² + cos θ (y² + z²)} + 2 sin θ cos ψ yz ].
```

We use the mode and C of 40, including its small frequency shift for inverse iteration. At w = 0.988, changing this numerical shift from +10⁻⁶ to −10⁻⁶ moves the predicted slope by about 0.025%. Differences at that scale can reflect the solver.

## Reproduction and checks

Run `python run.py 42`. The [launches](trials.csv) use the main, wider and finer grids of 40. The main grid uses amplitudes 0.0004 and 0.0008 in both directions of initial displacement. The other grids repeat selected frequencies at 0.0008. All end at time 160,000.

* [Windows](windows.csv) span 32,000 time units each from 32,000 onward. We sample every ten units and apply a sine-to-the-eighth weight. Find the strongest nonzero Fourier peak of |v| and refine it at the center and separately at radius 4. The fractional drops at the two locations agree to 0.02% relative in all 40 cases.
* Fit a straight line by least squares through the four inverse powers at the window midpoints. For the doubling test, average the two directions' fractional drops between the first and last windows, then divide the larger launch's mean drop by the smaller's. The factors are 3.9989–3.9997 for n = 2 and 16.31–16.39 for n = 3.
* Fit another line through the four weighted means of the cumulative absorbed charge. Divide by F times the mean of A^(2n) in those windows. This compares against the direct damping integral. The smaller third-harmonic changes can be below the sampled global charge imbalance. Subtracting two total charges would be unreliable here.

`python verify.py` tests the local action identity, an explicit outgoing wave with a reflection, a synthetic fading vibration, the earlier measurements of 40 and all 40 new releases. It recalculates the predictions on shorter grids in upper and lower frequency components, with an explicit average over phase.
