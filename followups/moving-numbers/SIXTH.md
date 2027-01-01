# A stronger interaction with a finite rounding guarantee

Experimental · [Five-point reader](TRIPLES.md) · [All higher terms](MARGIN.md) · [Exact expansion](sixth.py) · [Projection audit](sixth_check.py) · [Full simulation](INTEGRAL.md)

**For the signed triple launch with capacity N≥1 choose ε=1/(8N).** The three unrounded readings differ from their target integers by less than 0.24 for every allowed launch. Additional absolute errors strictly below 1.4 × 10⁻¹⁴/N⁶ in each of the five velocity samples preserve the answers. This is a sufficient condition under the continuum equations, with exact timing, profiles, sensor locations and calibration.

At capacity one this improves the sufficient raw tolerance by over a million compared with the [first bound](MARGIN.md). The remaining precision cost is substantial. A tenfold increase in capacity divides the tolerance by a million.

## Why one extra power matters

A direct estimate charges the largest possible sixth-order signal to every sample independently. Most of that signal can cancel in the prescribed linear combination. Compute the sixth-order term as a polynomial in the six normalized input coordinates first. Bound its coefficients after combining sensor readings. Bound only the terms from order eight onward before applying the receiver.

Write λ=ε²/16, and use S,Y to integrate from zero in s and y. Write P=SY, D=S−Y and B(a)=2a+S∂y a+Y∂s a. Subscripts in the following recurrence count powers of λ. The equations are those of the [integral solver](INTEGRAL.md). Here V is the scaled displacement of the last detector and w₂ is the correction to the second leftward pulse.

    A₀ = gf                 U₀ = P A₀               Q₀ = D A₀
    V₀ = P(h Q₀)            q₁ = −B(U₀g)             v₁ = P(U₀f)
    A₁ = g q₁ + v₁ f        U₁ = P A₁ − D(V₀h)       Q₁ = D A₁ − B(V₀h)
    V₁ = P(h Q₁)            w₂ = P(V₀ Q₀)
    q₂ = −B(U₁g + U₀v₁)    v₂ = P(U₁f + U₀ q₁)
    A₂ = g q₂ + v₁ q₁ + v₂ f
    Q₂ = D A₂ − B(V₁h)

The coefficients of λ, λ², λ³ in the final negative velocity are −(S+Y) applied to h Q₀, h Q₁ and h Q₂+w₂ Q₀, respectively. The last term includes the reaction of the second multiplier. Each sensor uses y=4−s. The code represents every contribution as a product of an s polynomial, a piecewise y polynomial and a monomial in the six sender coordinates divided by N. All integrations, inversions and collections of equal monomials use exact fractions.

## Checking the bound

There are 211 nonzero monomials at sixth order across the five samples. Apply the inverse of the five-shape matrix to each coefficient vector. Call its entries z₀ through z₄. Each normalized input has magnitude at most one. Therefore summing absolute values after projection bounds the whole parameter cube, including negative signs, zeros and intermediate amplitudes.

With m=2/15 the sums of the following absolute coefficients are below the listed limits. The factor 4096 converts λ³ to ε⁶.

| Coefficient for each monomial | Upper bound on the sum |
|---|---:|
| 16 z₀/(4096 m²) | 0.000004 |
| 14 × 1536 z₄/(4096 m²) | 0.2 |
| (196 × 512 z₃ + 392 × 1536 z₄)/(4096 m²) | 6.5 |

The first contributes at most 385 times its bound times N² ε⁴ after combining readings. The other two contribute at most their respective bounds times N² ε². Include the fourth-order contamination from the [initial calculation](MARGIN.md), at most 385 m² N² ε²/48. For ε≤1 the maximum combined error through sixth order is below 6.7 N² ε².

The continuum tail from order eight is bounded by 1.25 × 10⁻⁷ ε⁸ before weighting. Each final row has absolute weight sum below 4.4 × 10⁹ N²/ε⁴. This gives

    maximum error < N² (6.7 ε² + 550 ε⁴)
                  ≤ 6.7/64 + 550/4096 < 0.24.

Multiplying the extra measurement tolerance by the same row norm adds less than 0.253. The total stays strictly below half an integer. This accounts for arbitrary signs in the five final errors. It does not cover unknown shifts of the inputs or noisy evolution.

The [degree-26 simulation](INTEGRAL.md) for (2,−1,0) and (3,4,0) at ε=1/16 uses a stronger coupling than prescribed at capacity four. The sixth-order prediction before rounding was (5.99999647, 4.99957142, −3.98576109). The full numerical result agreed within 0.00001 per reading. The inequalities above supply the general guarantee at the stated coupling.
