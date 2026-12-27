# 90 · Can changing only phase switch the amplification?

[87](../87-ladders/) found strong growth when the disturbance had almost the same wavenumber as the stripe along one axis and a small mismatch across it. Take the longitudinal match to be exact and change the transverse wavenumber β independently. Test two disturbances with identical launch frequencies, directions and energy.

## Predictions from an envelope approximation

The instability of standing waves has a substantial literature, including [Laine-Pearson and Bridges](https://epubs.siam.org/doi/10.1137/S0036139903423753). Transverse effects occur in other models too, including [counterpropagating light waves](https://opg.optica.org/josab/abstract.cfm?uri=josab-9-7-1047). These give context. The following coefficients are a formal calculation for our equation and normalization. No claim of priority or theorem about long-time behavior. [Pierce and Wayne](https://arxiv.org/abs/patt-sol/9411002) illustrate why coupling can change under longitudinal modulation. Our envelopes vary only in the transverse direction.

```
h_tt = Δh − 2h − 3h² − h³
h(0) = 0,   h_t(0) = √2 A cos x + η A f
f_even = 2 cos x cos(βy),    f_odd = 2 sin x sin(βy)
τ = A²t,   Y = A y,   c = β/A,   ω = √3,   D = 1/(2ω)
```

Start with h/A equal to (a exp(ix)+b exp(−ix)) exp(−iωt) plus its conjugate. At second order the steady part is −3(|a|²+|b|²)−2 Re(a b* exp(2ix)). The coefficient of exp(−2iωt) is (a² exp(2ix)+b² exp(−2ix))/2 + 3ab/5. These are the driven terms. Free transients needed at launch are omitted from the leading resonant approximation. Collecting the resonant terms at third order gives

```
i a_τ + D a_YY + D (12|a|² + 14.4|b|²) a = 0
```

and its counterpart with a,b exchanged. The standing wave starts with a=b=i/√24. Remove its common phase. A relative perturbation U+iV of transverse wavenumber c obeys

```
U' = D c² V,      V' = D (s − c²) U.
```

The even launch perturbs both amplitudes together, s=2.2 and initial (U,V)=(1,0) after normalization. The odd launch perturbs their phases oppositely, s=−0.2 and initial (0,1). Predict gain √(U²+V²). Only the even branch has exponential growth, at rate γ(c)=c√(2.2−c²)/√12 in slow time for 0<c<√2.2. The predicted maximum rate is at c=√1.1. This approximates an infinitesimal perturbation on a weak stripe.

## Linearized scan

Use the exact linearization about the numerically evolving unperturbed stripe, as in 87, at A=0.05, 0.10, 0.20, 0.30. Test c from 0.25 to 1.90 in steps of 0.05 plus √1.1, √2.2 and 10/9. For each parity compare the predicted gain with the square root of mean quadratic power of the unit response over the preceding slow unit at τ=8,16,24. Use the same sample times for each. Quadratic power means the spatial mean of z_t²+|∇z|²+2z² for the disturbance z.

* At A=0.05 predict all three readings within 10% of the envelope gain, using 1 as a floor on the denominator, for c≤1.35 or c≥1.60. Report the edge region separately. At 24 predict gain above 4 for the even probes at c≤1.35, below 2 for the even probes at c≥1.60, and below 2 for every odd probe.
* Estimate a growth rate by log(gain at 24 / gain at 16) divided by 8. At A=0.05 predict the largest even rate occurs within 0.075 of √1.1. Test all forecasts on the main and refined grids. Report changes at larger A without treating the envelope as exact.

## Full nonlinear tests

Use periodic rectangles of sides 2π and 2π/β, except for the wide control. Continue through τ=64, up to t=25,600. Keep mean initial energy density A²(1+η²)/2 at fixed A and η. Total energy scales with area.

1. At A=0.10, 0.20, 0.30 use both parities, c=0.5, 1 and 1.7, and η=10⁻⁶, 0.001, 0.01 and 0.05. Also use an unseeded control at c=1. At A=0.05 use both parities at c=1 and odd at c=0.5, all at η=0.001 and 0.01.
2. At A=0.10, 0.20, 0.30 test two challenges with η=0.01. At c=1 mix √(1−d²) times the odd probe with d times the even probe, d=0.01. At c=1.7 double the transverse side, using √(1−d²) times the even probe plus d times the even probe with half β. This admits an unstable wavelength excluded by the original period.
3. At A=0.30 test f=√2 cos(−x+βy) at β=1/3, η=10⁻⁶, 0.01 and 0.05. These are the (α,β)=(−1,1/3) disturbances from 45 and 117 in 87. Check all three window gains through t=384 against both prior boxes to 0.01% of the prior gain or 0.0001 absolute, whichever is larger.

## What counts as a transition

Sample every 0.25 model time. Bin by endpoints τ=j/8 rounded to the nearest 0.25 in t. Exclude each left endpoint and include each right endpoint. For decisions take the square root of mean power in eight consecutive bins (one slow unit), weighting by sample count. Divide by A. Let H1 and H2 denote the first and second transverse harmonics, and T all transverse harmonics together. In the wide control the first harmonic is at β/2. Also measure the distance R to the unperturbed stripe in the same norm, including **all** harmonics and both field and velocity. Keep complex carrier readings and the unperturbed reference at bin endpoints, using the real longitudinal cosine coefficient of h_t+iωh normalized to 1 at launch.

* Tiny seeds. Compare H1/η to the numerical linearization at τ=8,16,24. Predict errors below 3% with denominator floor 1.
* Phase switch. At c=1, η=0.001 and 0.01, predict even H1 reaches 0.30 and odd T stays below 0.10. At c=1.7 and η=0.01 predict both stay below 0.10 in T. For the mixed and wide challenges predict H1 reaches 0.30. A=0.30 is a stress test for these predictions.
* Secondary growth. The odd launch is invariant under x→−x followed by a transverse half-period shift. That excludes an even-in-x response in the first transverse harmonic. It allows one in the second. At c=0.5 predict that for the odd launch H2 reaches 0.10 before H1 for η=0.001 and 0.01. The second harmonic starts at order η² if generated by quadratic mixing.
* Logarithmic delay. For c=1 even, compare the first H1 crossing of 0.10 between η=0.01 and 0.001. Predict a delay of ln(10)/γ(1) at the smaller seed. For c=0.5 odd predict **twice** this delay for H2 at 0.10. Require both within 20% at A=0.05, 0.10 and 0.20 on both grids. Count a missing crossing as failure. Report A=0.30 separately.
* After T first reaches 0.30, record the first subsequent T≤0.10 and the first later T≥0.30. Also record whether R falls to 0.10 after the first excursion. Compare carrier phases at the first low T, taking a difference within 0.10 radians as aligned when both carrier magnitudes exceed 0.25. A decline in transverse motion alone says nothing definite about a return of the initial pattern. These later outcomes are exploratory.

## Additional phase forecast before launch

For the even disturbance a=b. With ψ=a√24/i, X=√0.55 Y and s=0.55 D τ, the formal envelope equation becomes iψ_s+ψ_XX+2|ψ|²ψ=0. At c=1 its fundamental wavenumber is 2/√2.2. Only the first harmonic lies in the unstable band. [Grinevich and Santini, equations 9–11](https://arxiv.org/pdf/1708.04535#page=6) describe a periodic nonlinear Schrödinger solution with this kind of excursion. The background gains a phase 4φ with φ=arccos(1/√2.2). This is an asymptotic comparison with that solution. Neither the exact launched wave nor its finite return time is covered by the formula.

Test the first low T defined above at c=1 even, A=0.05 and 0.10, η=0.001 and 0.01, on both grids. Predict **2.95952 ± 0.20 radians** for the unsigned distance on the phase circle. Count missing returns or unresolved phases as failures. Also test the sign separately. Our reading Z uses h_t+iωh, proportional at leading order to the **conjugate** of the slow amplitude times exp(iωt). Thus arg(Z times the conjugate of the unperturbed reading) should be −4φ modulo 2π, or **+2.95952** on the principal branch. Use the saved real and imaginary parts to distinguish it from the opposite sign. Require the positive target to be closer on the circle, with ties unresolved. The unsigned phase alone cannot distinguish them.

## Controls

Use exact linear propagation, local force kicks and fourth-order symmetric composition. The main grid projects onto physical wavenumber ≤4 at step 1/16. The refined grid uses ≤6 at step 1/32. Check both for all cases. Add a time-only refinement with cutoff 4 and step 1/32 for all linearized scans and for A=0.10 and 0.20, c=0.5 and 1, η=0.01, both pure parities. This gives 188 full runs.

Flag changes above 5% in linearized gains with denominator floor 1. Flag full-field H1, H2, T or R changes above 0.02 through τ=24 and report later disagreements separately. Flag relative energy drift above 10⁻⁴ at recorded bin endpoints and symmetry-forbidden norm above 10⁻⁵ A for either pure parity. Retain failures and limit claims to the measured times and resolutions.
