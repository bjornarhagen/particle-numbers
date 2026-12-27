# 35 · Why does a phase proportional to r² work so well?

**Near the minimum charge, the cloud changes almost as if all its radii stretched by the same factor.** A quadratic phase is the best phase for exactly that change. It scores 98.51% here, close to the 98.6–98.9% on the cubes in [28](../28-shaping/).

The same phase can also score **zero**. At the smallest root mean square (rms) radius in the compact scan, the radius enclosing half the charge shrinks as frequency rises. The radius enclosing 90% grows. The inward and outward shifts cancel in the rms radius. The optimal phase gradient changes sign inside the cloud.

## What the percentages measure

We follow the positive spherical solutions of [16](../16-profiles/), using continuous time and a radial grid. Increasing frequency ω moves along the compact branch to the charge minimum (the fold), then along the diffuse branch. At the fold the squared overlap of 28 measures the leading response of the slow mode at equal added energy. Elsewhere we use the same formula to measure how well a phase targets the local change in **shape** along the family. The results away from the fold make no prediction of escape, stability or the outcome of a finite kick.

| Location | ω | Charge Q | rms radius | Amplitude fit | Quadratic phase | Standard phase |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Compact | 0.900000 | 257.38 | 6.28 | 83.28% | 88.78% | 99.12% |
| Smallest rms radius | 0.938257 | 135.10 | 5.89 | 3.82% | 0 | 12.87% |
| Minimum of mean standard phase | 0.943137 | 124.95 | 5.90 | 0.83% | 13.50% | 0 |
| Compact | 0.957352 | 100 | 6.04 | 51.60% | 73.67% | 33.68% |
| Fold | 0.990149 | 66.83 | 8.95 | 96.67% | 98.51% | 48.52% |
| Diffuse | 0.998616 | 100 | 20.52 | 99.73% | 99.90% | 19.90% |
| Diffuse | 0.999250 | 126.65 | 27.40 | 99.89% | 99.96% | 13.02% |

The two Q = 100 rows show why charge alone cannot predict the result. All three percentages are squared cosines. The first fits a dilation directly to the normalized rotating amplitude. The other two compare phase gradients at equal cost. The standard phase is r²/(100 + r²). Its gradient weakens with distance once r exceeds 10/√3.

## Predicting the zeros from stationary shapes

Let φ = rV for the rotating amplitude V. Use I = ∫φ² dr, the normalized charge density ρ = φ²/I and the shape derivative b = ∂φ/∂ω − φ ∫φ(∂φ/∂ω) dr / I. This removes any change of overall amplitude. For a fixed phase pattern f the signed response has a simple numerator,

```text
∫ b φ f dr / I = ½ d⟨f⟩/dω,    ⟨f⟩ = ∫ ρ f dr.
```

For f = r² the right side is R dR/dω where R = √⟨r²⟩. Any smooth turning point of R therefore gives zero quadratic response. A different phase has its own turning point.

We fitted a parabola through each sampled minimum and its two neighbors, spaced by 0.002 in ω. This uses only stationary shapes. We then solved at the predicted frequencies and compared with the zeros found by differentiating the field equations.

| Observable | Predicted ω | Solved ω | Absolute phase overlap at the prediction |
| --- | ---: | ---: | ---: |
| R | 0.938239 | 0.938257 | 0.00138 |
| ⟨r²/(100 + r²)⟩ | 0.943128 | 0.943137 | 0.00059 |

The first zero is near 137 in one choice of model parameters. Its charge is 159.51, 135.10 and 116.15 for couplings g = 4.45, 4.50 and 4.55 respectively. At g = 4.5 and Q = 136, 137 and 138 the quadratic efficiencies are 0.106%, 0.467% and 1.071%. These points lie on the same smooth rise away from the minimum. The model gives no reason to associate this charge with a prime or with the electromagnetic fine-structure constant.

## Why a quadratic phase measures dilation

In radial coordinates the phase operator is L = −∂²/∂r² + 1 − ω² − g(1 − F²) + 16V², with F the real stationary field. Since Lφ = 0, differentiating a product gives

```text
L(φ r²) = −4r ∂φ/∂r − 2φ = 4D,
D = d[s^(−1/2) φ(r/s)]/d log s at s = 1.
```

This change of scale preserves I on the radial half-line. In the original three-dimensional amplitude it is V(r) → s^(−3/2) V(r/s). The direct amplitude fit in the table is the squared cosine between b and D with ordinary radial integration. On the grid we use the exact centered difference commutator [L, r²]φ/4. The derivative uses the two neighboring values, and the term −φ/2 uses their average.

The optimal phase f★ of 28 solves L(φ f★) = b. If b is proportional to D, a quadratic phase solves this equation up to a factor. For a general b, multiply the equation by φ and integrate from zero,

```text
−∂(φ² ∂f★/∂r)/∂r = φ b.
```

Now label a shell by the fraction y of the charge it encloses. Its radius x satisfies ∫₀ˣ ρ dr = y. Differentiating at fixed y gives

```text
X = ∂x/∂ω = −2 ∫₀ˣ φ b dr / φ(x)² = 2 ∂f★/∂r at x.
```

X measures how a radius changes between stationary profiles. It is a derivative with respect to frequency, with no time evolution involved. The phase cost per unit norm is ⟨(∂f/∂r)²⟩. So the squared overlap for r² is exactly the fraction of squared shell shift explained by a common dilation,

```text
efficiency = ⟨r X⟩² / (⟨r²⟩ ⟨X²⟩)
           = 1 − minₐ ⟨(X − a r)²⟩/⟨X²⟩,    best a = (dR/dω)/R.
```

These are continuum identities. We evaluated the phase overlap on the grid using [32](../32-after/). Each bond from i to i+1 has weight φᵢ φᵢ₊₁. The optimal gradient on that bond is h times the sum of φⱼ bⱼ over j > i, divided by the bond weight. Divide the weighted sum of squared gradients by Σφᵢ² to get each cost.

We also measured X from two separate stationary solves at ω ± 0.002(1 − ω), without using the phase operator. We inverted cumulative charge at cell faces by local cubic interpolation and integrated over y by 128-point Gauss–Legendre quadrature with y = 1 − (1 − t)² for t in [0, 1]. This resolves more of the outer shells. The squared shell fit differs from the phase efficiency by less than 0.00005 across the main grid. At the smallest R the shells nearest 50% and 90% give X = −6.58 and +6.38.

## What changes on the diffuse branch?

Write κ = √(1 − ω²). In a small, slowly varying solution, dropping the Laplacian of F at leading order gives 1 − F² ≈ gV². The second stationary equation becomes ΔV − κ²V + (g² − 16)V³ ≈ 0. Substituting V = κ W(κr)/√(g² − 16) removes κ from the equation for W. After normalization only a change of scale remains. This predicts R proportional to 1/κ and (d log R/dω)/(ω/κ²) approaching one. The measured ratio rises from 0.728 at the fold to 0.908 at ω = 0.998 and 0.958 at 0.99925. This leading approximation requires a weak field and room for the tail.

Even on the compact branch the outer tail has φ ≈ A exp(−κr) far from the wall. Holding its enclosed fraction fixed gives X ≈ (ω/κ²)r + constant. At the smallest R, the slope between shells with about 10⁻⁴ and 10⁻⁵ of the charge outside is 7.840, matching ω/κ². The outer tail can still stretch when the core contracts.

The wall matters most for that last test. At ω = 0.99925, boxes of radius 128, 256 and 384 give slopes of −1333, 627 and 666 against a prediction of 666.4. The corresponding global efficiencies are 99.33%, 99.9630% and 99.9629%. The outermost shells carry very little weight in the global fit.

Run `python run.py 35` for [the scan and controls](efficiency.csv) and [shell radii](profiles.csv). The main grid uses h = 1/16 and radius 256. At that radius, h = 1/4, 1/8 and 1/16 give fold efficiencies of 98.519%, 98.511% and 98.509%. The shell file uses h = 1/16 and g = 4.5. In the scan, `quadratic`, `standard`, `amplitude_cos` and `shell_cos` are signed. `efficiency` is the square of `quadratic` and `shell_error` is the relative rms difference between X and twice the optimal gradient. `python verify.py` checks the predictions, phase costs and shell fits.
