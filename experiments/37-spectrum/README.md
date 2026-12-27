# 37 · When can a breathing cloud send out a wave?

**The radial vibration we tracked reaches the threshold for traveling waves at charge 75.65 on our finest grid.** Below the threshold the vibration has an exponentially decaying tail. As the frequency approaches the threshold, the tail can extend thousands of units beyond the core. A short simulation can miss that distinction.

We follow the compact branch of [16](../16-profiles/) from its charge minimum toward larger charge. The table uses radial spacing 0.25 and time step 0.1. Frequencies are angular frequencies. The gap is the increase in frequency needed to reach a traveling wave from the cloud's background rotation. The length gives the distance over which the upper sideband of the radial field r v drops by a factor of e in vacuum.

| Profile parameter w | Charge | Gap | Vibration frequency | Decay length |
| ---: | ---: | ---: | ---: | ---: |
| 0.988 | 67.049 | 0.01201485 | 0.00798965 | 11.2 |
| 0.982 | 70.528 | 0.01802214 | 0.01733700 | 27.0 |
| 0.978 | 73.975 | 0.02202695 | 0.02197973 | 103 |
| 0.977 | 74.935 | 0.02302815 | 0.02302260 | 301 |
| 0.9765 | 75.427 | 0.02352874 | 0.02352873 | 5,330 |
| 0.976 | 75.929 | 0.02402934 | — | — |

A dash means we found no crossing below the gap in this scan. [38](../38-ringing/) measures the response to weak pushes in the nonlinear equations. At w = 0.988 its central peak is 0.007986, close to the prediction. At 0.9765 the predicted gap minus frequency is only 1.76 × 10⁻⁸. Even the longest box in 38 is shorter than one decay length. Its 16,000-unit frequency measurement has a nominal resolution of 2π/16,000 ≈ 0.00039.

## Why higher harmonics can leave earlier

Let δ = Q − Q★ be charge above the minimum. The approximation of [20](../20-fold/) predicts a vibration frequency σ ≈ B δ^(1/4) on the compact side. [31](../31-clocks/) compares that oscillation with the growth of a small perturbation on the diffuse side. If the gap stays near its value Δ★ at the minimum, the nth harmonic reaches the edge at

```text
n σ = Δ,      δₙ ≈ (Δ★/B)⁴ n⁻⁴.
```

We solved for each crossing using the changing gap and the full linear equations. The following charge offsets use spacing 1/32, time step 0.0125 and outer radius 128. On this grid Q★ = 66.8338.

| Harmonic n | Solved δₙ | Estimate near the minimum | n⁴ δₙ |
| ---: | ---: | ---: | ---: |
| 1 | 8.811735 | 1.326557 | 8.8117 |
| 2 | 0.099690 | 0.082910 | 1.5950 |
| 3 | 0.017687 | 0.016377 | 1.4326 |
| 4 | 0.005406 | 0.005182 | 1.3840 |
| 8 | 0.00032725 | 0.00032387 | 1.3404 |
| 12 | 0.00006427 | 0.00006397 | 1.3327 |
| 16 | 0.00002030 | 0.00002024 | 1.3301 |

Between n = 8 and 16 the log–log slope is −4.011 on all seven grids. For n = 1 the actual offset is 6.64 times the local estimate. The approximation works best close to the minimum. Crossing an edge allows propagation. How strongly a finite vibration excites that harmonic is a separate question for [39](../39-radiation/).

## Computing the radial spectrum

Use the centered update of [17](../17-radial/) with time step d, spacing h and coupling g = 4.5. The stationary amplitudes are F and V. Each step rotates v by θ = 2 asin(wd/2). The physical rotation rate in these units is θ/d. The adjacent-layer charge uses Ω = sin(θ)/d, giving Q = 4πh Ω Σ(rV)². Set c = cos θ.

Perturb r u by X cos(σt). In the rotating frame perturb r v by Y cos(σt) + iZ sin(σt). Substitution into the linearized update gives a symmetric matrix with nearest-neighbor blocks −I. The diagonal block at each site is 2I plus h² times

```text
[ 3F² + gV² − 1 − s      2gFV                0        ]
[ 2gFV                   L + 32V² − c s      K        ]
[ 0                      K                   L − c s  ]

L = 1 − g(1 − F²) + 16V² − w²
s = [2 sin(σd/2)/d]²,      K = −2Ω sin(σd)/d.
```

In vacuum the channels X, Y + Z and Y − Z decouple. Their squared mass terms after including the time dependence are 2 − s and 1 − [2 sin((θ ± σd)/2)/d]². The mass term for the upper sideband first reaches zero at Δ = [2 asin(d/2) − θ]/d. For each nonnegative term m² we continue the radial field by the smaller root ρ of

```text
ρ + 1/ρ = 2 + h² m²,      decay length = −h/log ρ.
```

At the edge ρ = 1. A nonzero constant tail in r v gives v proportional to 1/r and has divergent squared norm. We use this limit to locate the edge. The stationary background still ends at a fixed wall. Only the perturbation uses vacuum matching. At spacing 0.25 and time step 0.1, doubling the radius from 128 to 256 changes the matched threshold charge by less than 10⁻⁵. Forcing the perturbation to vanish at the wall instead moves it from 74.12 to 74.81.

We count negative eigenvalues by eliminating successive 3 × 3 blocks, one per radial site. The count at 0.005 Δ is one. We sample 16 evenly spaced frequencies up to Δ and bisect a change from one to two. The `count` column records negative eigenvalues at the gap. A scan can miss paired crossings or a tangency. This tests one radial sector and leaves other angular modes, resonances and long-term stability open.

Kovtun, Nugaev and Shkerin previously studied the connection between a near-critical vibration and an unstable mode in other Q-ball models. See [their 2018 report](https://doi.org/10.1051/epjconf/201819106018) and [full study](https://arxiv.org/abs/1805.03518). The numerical thresholds here belong to this coupled-field model and its charge convention.

Run `python run.py 37` for [modes](modes.csv) and [thresholds](edges.csv). In the threshold table `exterior=1` uses vacuum matching and `exterior=0` uses a fixed wall. `python verify.py` tests the matrix against finite differences, compares the counts with dense eigenvalues, eliminates 160 vacuum sites explicitly and checks both sides of all 63 threshold crossings.
