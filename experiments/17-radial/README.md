# 17 · Can reversing a tiny flow change the outcome?

**Yes for the diffuse spheres.** Start two copies at the same charge Q and energy. Give one a small inward current and the other the opposite current. One develops a pulsing core. The other spreads out. Starting on the compact branch instead, both copies stay close to their original shape.

[16](../16-profiles/) found two steady shapes at the same Q. Here we let both evolve, still requiring spherical symmetry. The current changes how the internal direction varies with radius. The brightness of each pair starts identical. The amount of internal rotation stays positive in both copies.

## The timing test

Before comparing the trajectories we can calculate how rapidly a tiny difference should grow. In an exponential instability with rate λ the difference grows by a factor exp(λt). Starting 100 times closer should delay a given separation by log(100)/λ. The rate comes from the equations at the steady profile. The delay comes from two pairs of nonlinear runs.

| Q | Predicted λ | Measured λ | Predicted delay | Measured delay |
| ---: | ---: | ---: | ---: | ---: |
| 68 | 0.0078187 | 0.0078260 | 589.0 | 588.7 |
| 70 | 0.0084299 | 0.0084387 | 546.3 | 546.0 |
| 75 | 0.0081090 | 0.0081149 | 567.9 | 567.5 |
| 80 | 0.0074090 | 0.0074136 | 621.6 | 621.1 |
| 90 | 0.0060816 | 0.0060851 | 757.2 | 756.7 |

We found one real growing radial mode on each diffuse profile and none on the compact profiles. The mode calculation tests exponential growth in a restricted class of perturbations. It leaves out changes in the direction of u and departures from spherical symmetry. [19](../19-currents/) tests the current reversal directly in 3D.

For the measured separation D we take half the difference of the central amplitudes |v| and divide by the starting amplitude. We measure the first crossing of D = 0.1, interpolating log D between samples ten time units apart. The decimal places describe this interpolation. The measured λ is the slope of log D over its first rise from 0.001 to 0.01 in the weaker pair. Shifting both endpoints by a factor of two in either direction kept the error below 0.4% in every comparison.

## What remains after 40,000 time units?

At Q = 80 the diffuse sphere started with 43.74 units inside radius 12. During the final 10,000 time units of the weaker inward run that amount ranged from 62.9 to 73.9. It still oscillated. Inside radius 30 there were 75.2–75.7 units. The outward run had less than 0.8 there over the same interval. Across all eight diffuse comparisons, including grid checks, the late share inside radius 30 was above 85% for the inward runs and below 1.5% for the outward runs.

The outer layer absorbs waves imperfectly. For the outward Q = 80 run, widening the box changed the final reading inside radius 30 from 0.003 to 0.50. Small late readings can include returning waves. The contrast in concentration persisted. In the compact runs, the charge inside radius 12 varied from its starting value by less than 0.2 units through time 4,000. Even Q = 68 survived that test, below the energy crossing of [16](../16-profiles/).

Related simulations in [a different two-field model](https://link.springer.com/article/10.1140/epjc/s10052-019-6638-2) also found that an unstable rotating solution can spread or form another localized state. Our measurements concern these equations, initial data and finite times.

## Paired initial conditions

Use [16](../16-profiles/) with h = 0.25 and outer radius 320. The [radial solver](radial.cpp) evolves r(u − 1) and rv with centered differences. The transformed fields vanish at both ends. The step dt is 0.1. A steady discrete rotation advances by θ per step. The stationary solver parameter w and adjacent-layer angular rate Ω obey

```text
w = 2 sin(θ/2)/dt       Ω = sin(θ)/dt = w √(1 − w² dt²/4).
```

We adjust the target of the profile solver until Ω times the integrated |v|² matches Q to within 10⁻⁹. Then we multiply v by exp(i k r²/(100 + r²)), prescribe v_t = iΩv and start u at rest. Positive k gives inward current because the charge flux is −|v|² times the phase gradient. The two magnitudes of k are 0.01 and 0.0001 radians. A Taylor step initializes the previous layer. Reflection of the phase leaves gradient energy unchanged. The extra term in the initial adjacent-layer charge sums to zero by cancellation across neighboring cells. Local adjacent-layer readings can differ.

A quadratic friction ramp from radius 240 to the edge reaches 0.6. It acts only during evolution. The energy in [starts.csv](starts.csv) uses the prescribed velocities. The tail in the damping region is tiny. [history.csv](history.csv) records the charge removed by friction using the balance in [15](../15-escape/). We repeat Q = 80 with dt halved, with h and dt both halved, and with the outer radius increased to 448 and damping starting at 336. Each profile also runs without a kick to time 1,000. Its central amplitude changed by less than 10⁻⁷.

## Deriving the growth rate

In the frame rotating by θ per step, write the perturbations as a change in u and real and imaginary changes in v, each proportional to exp(λt). Work with the three radial fields multiplied by r. Let M be minus the Jacobian of the two stationary equations in [16](../16-profiles/). Let e insert a phase-sized vector into the second amplitude component. For steady fields F and V define

```text
L = −∂²/∂r² + 1 − g(1 − F²) + 16V² − w²
X = 4 sinh²(λ dt/2)/dt²
K = 2 sin(θ) sinh(λ dt)/dt²
c = cos(θ).
```

Shifting the v perturbation one step forward or backward multiplies it by exp(±λ dt) and rotates it by ±θ. Adding the two contributions gives diagonal term cX and off-diagonal terms ±K. Eliminating the imaginary part at λ > 0 gives the symmetric amplitude matrix

```text
M + diag(X, cX) + K² e (L + cX)⁻¹ eᵀ.
```

L has a strictly positive zero mode rV. Its other eigenvalues are positive. For example, writing a test vector as rV times a new vector reduces the quadratic form to weighted squared differences of that vector. As λ tends to zero, the last term tends to 4Ω²/c times the projector onto the direction (0,rV). For every eigenvalue m of L the variable factor X(1 + dt² X/4)/(m + cX) is nondecreasing. The diagonal term increases strictly for these steps, where c > 0. Thus each negative direction at zero crosses once as λ increases.

[modes.py](modes.py) counts negative directions by block elimination, keeping the phase block with a negative sign and subtracting its dimension for λ > 0. Bisection locates the crossing. The prediction uses the undamped equations. The numerical checks include direct eigenvalue counts on small matrices and eigenvalues of two small rotating time updates.

Run `python run.py 17` to regenerate the tables and the four Q = 80 replays of the weaker kick. Each replay saves charge per unit radius out to radius 100 every ten time units through 4,000. Run `python verify.py` to recompute the timing comparisons from [modes.csv](modes.csv) and [history.csv](history.csv).
