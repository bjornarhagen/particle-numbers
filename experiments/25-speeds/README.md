# 25 · What sets a wave's speed and its number of repeats?

**A long wave on one rotating background traveled at about 0.853 of the model's limiting speed. At the same rotation rate on another background, long waves grew.** The fastest growth picked out a wavelength of about 21.22 units. Changing how many of those wavelengths fit in the box let us select six, seven or twelve repeats. The same calculation worked for 136, 137 and 138.

We used the [two fields of 04](../04-core/) with coupling g = 4.5 and no damping. The fields vary along one periodic direction and are uniform across the other two. These are waves in extended media. The test leaves out the edge and curvature of a [localized sphere](../16-profiles/).

## Three speeds

For context, the [CODATA tables](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf#page=45) give the vacuum speed of light as exactly 299,792,458 m/s in SI. [NASA's discussion of the Mach number](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/role-of-the-mach-number/) describes sound as the propagation of small disturbances in a gas. Its speed depends on the gas and its state. A numerical comparison of two speeds needs common units and a specified medium. Here we compare three speeds in the same dimensionless model.

* **Signal speed** bounds how fast a disturbance can influence a new place. It is 1 in the continuum equations here. This is the analogue of a light cone in this model. We chose the units and the wave operator. We have no electromagnetic field or conversion to meters per second.
* **Phase speed** tracks the crests of the carrier wave. It equals angular frequency divided by wave number.
* **Group speed** describes the movement of a narrow packet of nearby wave numbers. It is the derivative of angular frequency with respect to wave number. For the long waves on the rotating medium in the table, this approaches a sound speed.

We released a localized ripple and let it split into two packets moving in opposite directions. Here are measurements at spacing 0.125 and time step 0.05. Frequencies for a rotating medium are measured relative to the background rotation.

| Ripple | Rotation parameter w | Wavelength | Measured phase speed | Measured packet speed | Predicted packet speed on this grid |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direction of u in vacuum | 0 | 32 | 0.99998 | 0.99995 | 0.99994 |
| Amplitude of v in vacuum | 0 | 8 | 1.61902 | 0.61689 | 0.61708 |
| Amplitude of v in vacuum | 0 | 4 | 1.18452 | 0.83996 | 0.84002 |
| Direction of rotating v | 0.5 | 32 | 0.93952 | 0.93952 | 0.93952 |
| Direction of rotating v | 0.9 | 32 | 0.85307 | 0.85330 | 0.85328 |
| Direction of rotating v | 1.1 | 32 | 0.81345 | 0.81381 | 0.81380 |

The crests in the second row move faster than 1 while the packet carrying the ripple travels much slower. In vacuum, u = 1 and v = 0. Linearizing gives frequency ν = k for changes in the direction of u, and ν² = 1 + k² for v. The second wave has a nonzero frequency even at zero wave number. Its continuum phase speed ν/k and group speed k/ν multiply to 1 at **every** wavelength.

The signal bound follows separately. The difference z between two smooth bounded solutions satisfies zₜₜ = zₓₓ + H z for a bounded matrix H on a finite time interval. Integrate (|zₜ|² + |zₓ|² + |z|²)/2 over an interval whose ends move inward at speed 1. Integration by parts gives nonpositive boundary terms and bounds the time derivative by a constant times the integral. If the two starts agree throughout the interval, this integral stays zero until the ends meet. Small vacuum direction waves attain speed 1. A finite grid changes wave speeds, and the Gaussian packets have tails. We did not time a sharp front with these packets.

## A sound wave or an instability?

Write the uniform fields as u = U and v = B exp(iwt), with real U and B. There are two rotating solutions at w = 0.9. They have different amplitudes and carry different charge per unit length.

| Background | U² | B² | Squared sound speed |
| --- | ---: | ---: | ---: |
| Only v present | 0 | (g − 1 + w²)/16 | (g − 1 + w²)/(g − 1 + 3w²) |
| Both fields present | 1 − gB² | (1 − w²)/(g² − 16) | (w² − 1)/(3w² − 1) |

Substitution into 04 gives the amplitudes. The speed comes from the small-k limit of the linear equations below. On the first background at w = 0.9 the sound speed is 0.85253. At wavelength 32 the continuum group speed is already slightly higher at 0.85296. On our finest grid the packet traveled at 0.85305.

On the mixed background the squared speed is about −0.133. A negative value means that for sufficiently small nonzero k, ν is imaginary. The disturbance can grow like exp(λt). The rate λ approaches k times the square root of the absolute value of the squared speed as k goes to zero.

We can also recover the squared speeds from pressure and energy. For these uniform fields the longitudinal stress P and energy density E are the rotational kinetic energy w²B²/2 minus and plus the potential from 04, respectively. The steady equations give ∂V/∂U = 0 and ∂V/∂B = w²B. Along either family, dP/dw = q and dE/dw = w dq/dw, with charge density q = wB². Thus dP/dE = q/(w dq/dw) gives the same entries in the table. This check uses the uniform solutions, independently of the packet measurements.

## How an integer appears

At w = 0.9 the mixed medium has a band of growing modes with 0 < k < 0.43442 approximately. The fastest has k ≈ 0.29613, or wavelength 2π/k ≈ 21.21763. On a periodic interval of length L the allowed wave numbers are 2πm/L for integers m. We gave every positive harmonic through the first at or above k = 0.6 the same small starting amplitude with independent random phases. The number m counts spatial oscillations of a small disturbance. It differs from the spatial winding of the field itself.

The first growing harmonic fits when L exceeds about 14.46. At time 120, for lengths 14.25, 14.50 and 15, the first harmonic's amplitude relative to its starting value was 0.92, 1.61 and 31.90 respectively on the 0.125 grid. The upper edge of the growing band shifts a little with spacing.

| Periodic length | Fastest predicted harmonic | Fastest measured harmonic | Strongest at time 60 | Strongest at time 120 |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 6 | 6 | 6 | 6 |
| 144 | 7 | 7 | 7 | 7 |
| 256 | 12 | 12 | 12 | 12 |
| 2,885.50 | 136 | 136 | 135 | 136 |
| 2,906.75 | 137 | 137 | 136 | 137 |
| 2,928.00 | 138 | 138 | 137 | 138 |

**We deliberately chose the last three lengths** by multiplying 21.21763 by the target count and rounding to the nearest quarter unit. At length 2,906.75 the amplitude of harmonic 137 exceeded 136 by only 0.012% at time 120 on the finer grid. At time 90 it still trailed. Several modes grow together. The largest Fourier amplitude need not give a visible count of separate objects.

Keeping this length fixed and choosing w = 0.89, 0.895, 0.9, 0.905 and 0.91 in order moved the fastest measured harmonic through **139, 138, 137, 136 and 135**. At the two outer settings the strongest harmonic at time 120 was still one lower than the fastest growing one. The calculation treats prime and composite counts alike. It explains how the length and the medium can select 137 here. It supplies no connection to the fine-structure constant.

## Predicting the speeds and growth rates

Use the frame that turns with v. Consider variations a in the real part of u and x and y in the real and imaginary parts of v. The imaginary variation in u decouples. Give each variation the factor exp(i k X − i νt) at position X. Put p = k², s = ν², A = 3U² + gB² − 1, C = 32B² and D = (2gUB)². The amplitude coupling is 2gUB. Rotation couples x and y through opposite terms of magnitude 2w times the time derivative. The determinant is

```text
F = (p + A − s) [(p + C − s)(p − s) − 4w²s] − D(p − s) = 0.
```

For U = 0 the v modes solve the quadratic in brackets. We take the smaller root for sound. In general the terms linear in p and s give s/p → (C − D/A)/(C − D/A + 4w²) for the long waves here. On the mixed background A = 2U². To find its growing band, set s = −λ² and use r = p + λ². Then

```text
4w² λ² = D r/(r + A) − r(r + C).
```

At the tested rotation rates the right side starts at zero with positive slope below 4w². Its slope decreases strictly, so p = r − λ² increases with r and there is one maximum of λ². We find it by bisecting the zero of D A/(r + A)² − 2r − C. At the far end of the band λ = 0, so (p + A)(p + C) = D.

For the leapfrog runs set grid spacing h and time step d. As in [17](../17-radial/), θ = 2 asin(wd/2) is the background angle per step. Let c = cos θ and Ω = sin θ/d. Centered differences give the discrete determinant with

```text
p = [2 sin(kh/2)/h]²          s = [2 sin(νd/2)/d]²
F = (p + A − s) [(p + C − cs)(p − cs) − 4Ω²s(1 − d²s/4)] − D(p − cs).
```

We differentiate the oscillating branch for group speed. For negative s we use λ = 2 asinh(d√(−s)/2)/d. The checks independently form the first-order continuum equations and the two-layer time update, then compare eigenvalues. They also propagate each initial mode with the linear update to check the measured gains.

## Reproduction and limits

Run `python run.py 25` to regenerate both tables. The solver evolves the nonlinear equations in fixed axes with periodic centered differences. For each run set the initial centered velocity of u to zero and that of v to iΩv. A Taylor step prepares the previous layer. The sampled adjacent-layer charge differed from its launch value by less than 10⁻⁹ in all runs.

* [packets.csv](packets.csv) covers 28 releases on a line of length 512. Multiply cos(kX) by exp(−X²/(2 · 30²)) and a small amplitude, usually 10⁻⁵. Use it as an angle for u in vacuum, as the real part of v in vacuum or as an angle added to rotating v. Observe Im u, Re v or the imaginary part of v in the rotating frame divided by B, respectively. Time successive downward zero crossings of the cosine coefficient, interpolating between samples 0.1 apart. This estimates the carrier frequency. At time 160 retain only positive Fourier wave numbers of the observed field and take the squared magnitude after transforming back. Its mean absolute distance from the center divided by 160 estimates packet speed. Finite bandwidth, tails and other weak oscillations can affect this estimate. Across all packets the absolute differences from grid predictions were below 0.00013 in phase speed and 0.00065 in group speed.
* [modes.csv](modes.csv) covers 37 pairs. In each pair reverse the whole initial angular disturbance and take half the difference of the two responses. This suppresses terms even in the disturbance. Divide each complex Fourier coefficient by its input coefficient. The gain columns give the absolute values at three times. To measure growth we average the real part at times 40, 70 and 100 with identical Gaussian windows of width 4, truncated at ±20 and sampled every 0.5. This suppresses fast oscillations. A combination of exp(λt) and exp(−λt) gives three such averages a, b, c with a + c = 2b cosh(30λ). We report a rate only when 1 < a < b < c, c > 10 and a + c > 2b. A blank means no fit. All 1,685 fitted rates agreed with the grid prediction within 10⁻⁷ in absolute terms. This precision applies to small perturbations on a given grid. The shift between grids can be much larger.

Run `python verify.py` for the checks. The shorter boxes include changes in time step, spacing or initial phases. For the three deliberately tuned lengths at w = 0.9, we changed spacing, time step, starting amplitude and phases together. Differences between these runs cannot isolate the effect of spacing. The rotation sweep at fixed length uses one grid. These runs resolve the initial growth stage. They do not establish which structures survive once the waves grow large. [36](../36-flow/) follows the sound waves when the medium moves.
