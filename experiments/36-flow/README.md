# 36 · Which way does a ripple move in a flowing field?

**We followed one crest to the right while the packet around it moved left.** In 20 time units the crest moved from x = −9.622 to −9.047. The center of its packet moved from −6.280 to −6.851. The two directions held at every one-unit step. The other packet from the same release traveled rapidly to the right.

The flowing field is the rotating medium of [25](../25-speeds/) viewed in a moving frame. Its long-wave sound speed at rest is 0.85253. Here it flows to the right at 0.86767. A small, symmetric change in angle split into two packets. We call them **with** and **against** according to their direction in the medium's rest frame. Their laboratory velocities can both be positive.

| Laboratory wavelength | Against, predicted crest speed | Against, measured crest speed | Against, predicted packet speed | Against, measured packet speed | With, measured packet speed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | +0.05627 | +0.05689 | +0.05249 | +0.05298 | +0.98700 |
| 16 | +0.05063 | +0.05124 | +0.03568 | +0.03612 | +0.98694 |
| 8 | +0.02864 | +0.02918 | −0.02882 | −0.02855 | +0.98671 |
| 4 | −0.05054 | −0.05021 | −0.24350 | −0.24361 | +0.98579 |

The predictions use a single frequency in the continuum. The measurements use a packet with a range of frequencies on a grid with spacing 0.0625 and step 0.025. Crest speed in the table means the phase velocity of the carrier, measured **relative to the local background rotation**. The opening example tracks an individual crest near the center of the wavelength-8 packet from time 220 to 240. Its speed can differ slightly from the carrier value.

## What flows?

Set u = 0 in [04](../04-core/), use one space dimension and turn off damping. This leaves an exact equation for v. Take coupling 4.5 and rest frequency w = 0.9.

```text
v_tt − v_xx = (3.5 − 16|v|²)v
v = B exp(iΩt − iKx)       Ω² = w² + K²       B² = (3.5 + w²)/16
β = K/Ω                    γ = Ω/w             C = 32 B² = 8.62
```

The charge density `Im(v* v_t)` is ΩB² and its current `−Im(v* v_x)` is KB². Here `*` denotes complex conjugation. Their ratio gives the flow speed β. The same β makes the background spatially uniform in coordinates t′ = γ(t − βx), x′ = γ(x − βt). Our periodic interval has length 768. A positive count m of background turns means K = 2πm/768 and winding −m. The opening table uses m = 192, so K = π/2.

These are dimensionless speeds in a field model. The continuum signal bound stays at **1** because the highest derivatives are unchanged. The domain-of-dependence argument in [25](../25-speeds/) applies. A smooth Gaussian pulse with tails and a time filter cannot time a sharp front.

## Why the speeds change sign separately

Factor out the background phase and write the remaining field as B + a + ib. To first order the equations have spatial and time derivatives of the opposite component, with an additional restoring term C a on the real component. For waves proportional to exp(i kx − i νt), the diagonal entries are P + C and P and the off-diagonal entries are ±2iD. The determinant gives

```text
P = k² − ν²          D = Ων − Kk
P(P + C) − 4D² = 0.
```

For positive k we keep the two roots inside −k < ν < k. The against root has D < 0. The with root has D > 0. Phase speed is ν/k and group speed is dν/dk. In rest coordinates k′ = γ(k − βν) and ν′ = γ(ν − βk), so P is unchanged and D = wν′. On transforming back, **both** phase and group speeds obey the same addition rule, with the appropriate rest-frame speed u′ in each case.

```text
laboratory speed = (β + u′)/(1 + βu′)
long-wave limit of u′ = ±√[C/(C + 4w²)].
```

For a finite laboratory wavelength one must first find the rest wavelength. At wavelength 8 in the table, k = 0.78540 and k′ = 1.54058 for the against branch. Its rest group speed is −0.87462. Adding the flow gives −0.02882. Substituting the long-wave sound speed would give +0.05816 and the wrong direction.

There is a reason the crest turns first as the flow increases. For the resting medium put d = k′² − ν′² > 0. The magnitude p of the phase speed and the magnitude g of the group speed obey

```text
k′² = d(d + C + 4w²)/(4w²)
p²  = (d + C)/(d + C + 4w²)
g   = (2d + C)/[(2d + C + 4w²)p].
```

The first two equations show that p rises with k′. Hence g = p + k′ dp/dk′ exceeds p. The derivative of ln g with respect to d is positive because (2d + C)(2d + C + 4w²) < 4(d + C)(d + C + 4w²). Both speeds tend to 1. On the against branch, k = γ(k′ − β|ν′|) increases with k′ since 1 − βg > 0. So for **any fixed flow faster than the long-wave sound speed and slower than 1**, shortening the wavelength first lets the packet travel upstream and then lets the crests follow. There is exactly one interval with opposite directions in this linear continuum model.

At m = 192 the interval is **5.62074 < wavelength < 9.85878** approximately. The shorter endpoint follows by setting ν = 0, giving k² = 4K² − C. The longer endpoint solves dν/dk = 0. On the periodic interval only wavelengths that fit a whole number of repeats are available.

## How cleanly can we see a reversal?

At wavelength 8 the continuum formula places zero crest speed at 185.74 background turns and zero group speed at 198.41 turns, treating K as continuous. We tested the neighboring integer counts on three grids. These are the measured signed speeds on the 0.0625 grid.

| Turns | Crest speed against the flow | Packet speed against the flow |
| ---: | ---: | ---: |
| 185 | −0.00293 | −0.06063 |
| 186 | +0.00171 | −0.05601 |
| 198 | +0.05601 | −0.00156 |
| 199 | +0.06041 | +0.00289 |

At wavelength 32 the continuum thresholds are only 0.80 turns apart, at 179.83 and 180.64. With exactly 180 turns the coarsest grid gives the wrong packet direction.

| Spacing | Time step | Predicted group speed on grid | Predicted with pulse bandwidth | Measured packet speed |
| ---: | ---: | ---: | ---: | ---: |
| 0.25 | 0.1 | +0.006707 | +0.006574 | +0.006574 |
| 0.125 | 0.05 | −0.000663 | −0.000791 | −0.000791 |
| 0.125 | 0.025 | −0.000663 | −0.000791 | −0.000791 |
| 0.0625 | 0.025 | −0.002432 | −0.002559 | −0.002559 |
| 0.03125 | 0.0125 | −0.002870 | −0.002996 | −0.002996 |

Halving the time step alone at spacing 0.125 had little effect. The continuum group speed is −0.0030155 at the carrier and about −0.0031418 averaged over the launch spectrum. Removing the leading squared-spacing error using (4 × finest − next finest)/3 gives −0.0031422. The close agreement of the finest measurement with the single-frequency value is partly a cancellation between grid and bandwidth effects.

## Numerical details

* [dispersion.csv](dispersion.csv) gives both continuum branches at four wavelengths and all 265 integer counts from 0 through 264. [packets.csv](packets.csv) gives two rows for each of 61 nonlinear releases. Each launch adds ε cos(kx) exp(−x²/(2σ²)) to the background angle, usually with ε = 10⁻⁵ and σ = 24. The centered initial velocity is the background rotation applied to this perturbed field. The launch uses no predicted ripple speed.
* Use centered differences and leapfrog in fixed axes. For spacing h and step Δt, define q = Kh. Choose the angle step θ so that [2 sin(θ/2)/Δt]² = w² + [2 sin(q/2)/h]². This makes the unperturbed wave exact on the grid. The centered rotation rate is sin θ/Δt. A Taylor step sets the previous layer. The sampled relative error in the adjacent-layer charge stayed below 10⁻¹¹.
* In the determinant above, replace P and D by the following expressions from shifting neighboring time and space layers in the rotating frame. Solve on each side of D = 0 up to P = 0, then differentiate implicitly. For `band_group` average grid group speeds over positive Fourier modes with weights exp(−σ²(k_mode − k)²). This approximates the launch power. It neglects variation in the splitting amplitudes across the band.

```text
P = cos q [2 sin(kh/2)/h]² − cos θ [2 sin(νΔt/2)/Δt]²
D = sin θ sin(νΔt)/Δt² − sin q sin(kh)/h²
```

* Remove the exact background phase and sample the imaginary component divided by B every 0.5 time units through time 256. The release also excites two higher frequencies. A symmetric low-pass filter uses 65 samples over ±16, with a sinc cutoff at angular frequency 2.4 and a Kaiser window of parameter 9. At the carrier wave number take the filtered complex Fourier coefficient z once per time unit. Fit zₙ₊₂ = a zₙ₊₁ + b zₙ by least squares. Minus the arguments of the two roots of r² − ar − b give the signed frequencies. The largest recurrence error divided by peak |z| was below 2 × 10⁻⁶.
* At time 240 keep positive spatial Fourier modes of the filtered profile and square the magnitude after transforming back. Find two peaks at least three widths apart and split this power at their midpoint. Divide each lobe's mean position by 240. The peaks were more than five widths apart. The `strength` column is the square root of each lobe's power relative to the approximate positive-frequency launch power ε²σ√π/4. Values ranged from 0.495 to 0.509.

All measured phase speeds agreed with their grid predictions within 10⁻⁷. Packet speeds agreed within 0.00014 at the carrier and within 0.00002 using the bandwidth estimate. Changing ε from 10⁻⁶ to 10⁻⁴ changed the against packet speeds by less than 2 × 10⁻⁷ in the two amplitude controls. These checks concern weak perturbations of a uniform flow.

Run `python run.py 36` from the project root to regenerate the tables. The [checks](check.py) solve the dispersion in the rest frame and replay all releases using the linear grid update for each Fourier mode. A separate nonlinear run checks the opening example locally within |x| < 96. It follows a crest by fitting a parabola to three samples around a maximum and tracks the envelope within the same region.
