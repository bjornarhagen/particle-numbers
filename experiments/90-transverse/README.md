# 90 · Changing one sign switches transverse growth

**Two disturbances launched with the same energy and Fourier powers reached transverse norms of 0.92970 and 0.00100004.** They differed only in the sign of one oblique cosine wave. When the large disturbance subsided, the remaining stripe was almost half a cycle out of phase with the undisturbed stripe.

The comparison uses A = 0.05, β = 0.05 and η = 0.001, [trials](trials.csv) 0 and 2. The refined grid gave 0.92969 and 0.00100004. The launch velocity is √2 A cos x + η A f on a periodic rectangle. The initial displacement h is zero. The two choices for f are

    even   cos(x−βy) + cos(x+βy) = 2 cos x cos(βy)
    odd    cos(x−βy) − cos(x+βy) = 2 sin x sin(βy).

Both have unit root mean square. A shift of the transverse origin changes the phases of both oblique waves. It cannot flip just one sign while keeping the main stripe fixed. The equation is the real field of [87](../87-ladders/) expanded about its uniform state.

    h_tt = Δh − 2h − 3h² − h³
    c = β/A,   τ = A²t.

We followed the waves through slow time τ = 64, or t = 25,600 at the weakest A. All reported norms use the square root of the spatial and temporal mean of h_t² + |∇h|² + 2h², divided by A, after selecting the relevant modes or taking the field difference. **T** includes every mode varying across the stripe. **H1** and **H2** select the first and second transverse harmonics. **R** measures the full difference from a separately evolving unperturbed stripe at the same time and position. These are amplitudes in a quadratic norm. The conserved energy also contains h³ and h⁴/4 terms.

## A phase prediction that could fail

The [plan](PLAN.md) predicted a signed carrier phase difference of +2.95952 radians when T first fell to 0.10 or less after reaching 0.30. We specified four weak, even launches at c = 1 and tested each on two grids. All eight distances on the phase circle were within 0.20 radians. In every case the positive target was closer than its negative. The grids repeat four physical settings.

| A | η | First T ≥ 0.30 | Next T ≤ 0.10 | Next T ≥ 0.30 | Phase at low T, main | Phase at low T, refined |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.05 | 0.001 | 19.50 | 32.875 | 61.50 | +2.98346 | +2.98350 |
| 0.05 | 0.010 | 12.25 | 25.500 | 45.25 | +2.98212 | +2.98216 |
| 0.10 | 0.001 | 19.50 | 32.875 | 55.00 | +3.04100 | +3.04103 |
| 0.10 | 0.010 | 12.25 | 25.625 | 44.25 | +3.04296 | +3.04300 |

Times are τ, identical across these grid pairs. At the first low T each carrier magnitude exceeded 0.994 and R lay between 1.990 and 1.994. The disappearance of most transverse motion hid a large change in the main oscillation.

The prediction uses a formal approximation for weak stripes. For the even wave, the two counterpropagating envelopes stay equal. Rescaling their common amplitude gives the focusing nonlinear Schrödinger equation at leading order. Its periodic Akhmediev breather changes the background phase by 4φ, where cos φ = 1/√2.2 at c = 1. See [Grinevich and Santini, equations 9–11](https://arxiv.org/pdf/1708.04535#page=6). This compares an asymptotic phase to a finite-time reading in a different equation.

Our complex reading Z uses the longitudinal cosine component of h_t + i√3 h, normalized to one at launch. For an oscillation with time factor exp(−i√3 t) plus its conjugate, that combination selects the conjugate at leading order. Thus the predicted argument of Z times the conjugate of the reference is −4φ, or +2.95952 in (−π,π]. We used the actual signed argument at the window endpoint. At A = 0.20 and 0.30 the same seeds gave **negative** principal angles, about −3.06 and −2.83 to −2.86 respectively. Their unsigned distances still meet the tolerance. Extending the sign test to these stronger stripes would fail. A small continuous drift through π can reverse the principal sign.

## Why the sign and the wavelength both matter

The [derivation](PLAN.md#predictions-from-an-envelope-approximation) retains the steady and doubled-frequency responses to the quadratic force before calculating the resonant cubic terms. Their contributions to the two coefficients are 15 and 20.4. The direct cubic contributes −3 and −6. This gives self and cross coefficients 12 and 14.4. Equal disturbances of the two counterpropagating amplitudes use their sum. Opposite disturbances use their difference.

    U′ = c² V / √12,    V′ = (s − c²) U / √12
    even   s =  2.2,   (U,V) starts at (1,0)
    odd    s = −0.2,   (U,V) starts at (0,1).

With the displayed sine convention the two odd relative phases start with opposite signs. Taking V = 1 for one of them fixes an overall sign that cancels in the predicted gain √(U²+V²). The even perturbation grows exponentially for 0 < c < √2.2 at rate γ(c) = c√(2.2−c²)/√12. The odd branch oscillates in this linear approximation.

We compared this with the numerical linearization about an evolving stripe for 37 choices of c, two parities, four amplitudes and three grids. At A = 0.05, c = 1 and τ = 24 the numerical gains on the main grid were 1,267.49 even and 0.92915 odd. These gains describe an infinitesimal probe. A finite disturbance can saturate well before this time.

| A | c with largest fitted even rate | Main-grid rate | Largest error away from edge | Largest error near edge |
| ---: | ---: | ---: | ---: | ---: |
| 0.05 | √1.1 | 0.31760 | 2.54% | 24.55% |
| 0.10 | √1.1 | 0.31776 | 11.24% | 83.21% |
| 0.20 | √1.1 | 0.31845 | 43.06% | 78.74% |
| 0.30 | 1.00 | 0.32179 | 64.24% | 92.93% |

The rate is log(gain at 24 / gain at 16) divided by 8. All grids selected the same c. We included √1.1 explicitly and at A = 0.05 its fitted rate exceeded the one at 1.05 by only 0.0000028. The table uses the largest absolute gain error divided by max(1, predicted gain), over all grids, both parities and τ = 8, 16, 24. The excluded edge region for the 10% target was 1.35 < c < 1.60. At A = 0.05 all predictions outside it passed. At τ = 24 the smallest even gain for c ≤ 1.35 exceeded 35, the largest even gain for c ≥ 1.60 was below 1, and every odd gain stayed below 1. The envelope loses accuracy with A, especially near the edge.

## A second harmonic gets through

At c = 1, η = 0.001 and 0.01, all 16 even trials across four A values and two grids reached H1 ≥ 0.836. All 16 odd trials kept T below 0.01031. At c = 1.7 and η = 0.01 both parities kept T below 0.01040 across the 12 cases. Two deliberate challenges broke the suppression.

* At c = 1, mixing in a 0.01 amplitude fraction of the even disturbance with the odd one took H1 above 0.838 in all six trials.
* Doubling the transverse period at c = 1.7 and adding a 0.01 amplitude fraction at half the wavenumber admitted c = 0.85. H1 exceeded 0.850 in all six trials. Both challenges used η = 0.01 and preserved the mean launch energy density. Doubling the area also doubles total energy.

At c = 0.5 the **pure odd** launch also grew, through a different harmonic. Reflection of x together with a half-period transverse shift preserves this launch and the equation. An even-in-x component of the first transverse harmonic is forbidden. An even component of the second harmonic is allowed, and its effective c is 1. In all 16 tests at η = 0.001 and 0.01, H2 exceeded 0.836 while H1 remained below 0.015 through τ = 64. At η = 10⁻⁶ the available runs never reached H2 = 0.10 within the observation period.

A disturbance initially proportional to η takes an extra ln(10)/γ(1) ≈ 7.281 slow units to reach the same threshold when η decreases tenfold. An effective seed proportional to η² suggests twice the delay. Both grids gave these differences in the first crossing of 0.10.

| A | H1 delay, c = 1 even | H2 delay, c = 0.5 odd |
| ---: | ---: | ---: |
| 0.05 | 7.250 | 14.500 |
| 0.10 | 7.250 | 14.625 |
| 0.20 | 7.250 | 14.500 |
| 0.30 | 7.125 | 14.375 |

All planned delays through A = 0.20 met the 20% tolerance. The stronger stress test did too. As a separate check after the run, at τ = 8 the ratios between η = 0.01 and 0.001 were 9.982–9.987 in H1 for the even case and 100.008–100.011 in H2 for the odd case across the two grids and four amplitudes. The ratios support the order of the seed. They do not isolate which nonlinear term supplies it.

## How often did the full wave come back?

Of 90 main-grid runs, 46 reached T ≥ 0.30. Of these 38 later fell to T ≤ 0.10, and 28 climbed back to T ≥ 0.30. At the first low T all 38 had R > 1.43 and phase separation above 1.60 radians. Only **one** run ever met R ≤ 0.10 after the first excursion. It used A = 0.20, c = 1, η = 0.05 even. It first came close at τ = 45.375, after a second excursion. The subsequent minimum R was 0.0951 on the main grid and 0.0949 on the refined grid. The distance is to the undisturbed stripe at that same time, with no phase or spatial shifts allowed. This is a finite threshold near the chosen cutoff. No exact recurrence follows.

## Numerical checks and files

* [bands.csv](bands.csv) contains 888 linearized probes. The largest grid change in gain, divided by the main gain with a floor of one, was below 0.225%. In the 36 full runs with pure probes and η = 10⁻⁶, H1/η agreed with the corresponding numerical linearization at all three times to within 6.25 × 10⁻⁷ with the same floor.
* [trials.csv](trials.csv) summarizes 90 main, 90 refined and eight time-only checks. Relative energy drift at bin endpoints was below 2.53 × 10⁻⁶. The symmetry-forbidden norm stayed below 1.22 × 10⁻⁷ A. The six unseeded runs kept R below 5.22 × 10⁻¹³. The [driver](transverse.py) uses a fourth-order symmetric splitting with exact linear steps and a circular Fourier cutoff. The transform grids are large enough that cubic products cannot alias into the retained modes.
* [traces.csv](traces.csv) stores launch readings and 512 bins per run. Each squared norm is a bin mean, normalized by A². The complex carrier and energy are endpoint readings. Sample every 0.25 in t and set bin boundaries at multiples of 1/8 in τ rounded to the nearest sample. Use the last eight bins weighted by their actual sample counts for each norm. The table times for crossings are nominal slow-time endpoints. A missing time is −1.
* Across all 98 comparisons with the main grid the largest change in H1, H2, T or R through τ = 24 was below 0.00023. One case exceeded 0.02 later, A = 0.30, c = 0.5 even, η = 0.05. Its T differed by 0.138 at τ = 64. Treat this late waveform as unresolved. First H1, H2 and T threshold times agreed on all compared grids. Two low times and three rebound times moved by one bin.
* [matched.csv](matched.csv) preserves the **unnormalized** transverse squared norm at integer t through 384 for the six single-direction launches. The 36 window-gain comparisons with the 45 and 117 boxes in [87](../87-ladders/) differed by less than 2.5 × 10⁻¹⁰ with denominator floor one. They check the geometry of this shared disturbance.

Run `python run.py 90` to regenerate the tables. Run `python -B experiments/90-transverse/check.py` to verify them against the saved data. The [checker](check.py) also replays selected linearized rows by sampling on a circle and three full launches through τ = 12 on a different transform grid. Neither agreement between numerical methods nor the asymptotic comparison proves stability at arbitrary wavelength, amplitude or time.
