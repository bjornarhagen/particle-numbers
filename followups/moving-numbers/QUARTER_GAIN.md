# Exact gain at a quarter turn

Experimental · [Full front](FULL_FRONT.md) · [Vertex checks](quarter_gain.py) · [Gradient control](quarter_gradient.py)

**At the critical setting the exact worst-case amplification of Euclidean error in the full unit jump vector is**

    G_L = max(1, 2√L/π).

Here each area is scaled to xᵢ in [−1,1], the angle is πxᵢ/2, and the target is their product. The bound applies to ideal front vectors and their Lipschitz extensions. The [full-front calculation](FULL_FRONT.md) already gives both lower bounds, the matching upper bounds at lengths one and two, and the opposite-sign case. What remains is to pass from an angular derivative to a sharp straight-line distance for L≥3. Taking only a worst-case ratio of arc to chord loses some precision.

## A stronger gradient bound

Fold all coordinates to nonnegative values for products of the same sign, as in the full-front argument. Write α=π/2, xᵢ for the magnitudes, P=∏xᵢ, zᵢ=xᵢ², and c=√L/α. On the positive sphere the angular derivative formula gives

    α² ‖∇P‖² = Σᵢ (∏_{j<i} Rⱼ)(∏_{j>i} zⱼ),
    Rⱼ = (xⱼ / sin(αxⱼ))².

We first prove Rⱼ≤(1+zⱼ)/2. For 0≤z≤1 the function

    h(z)=sin(α√z)/√z=∫₀^α cos(t√z) dt

is convex. The integrand's z derivative is −(t²/2) sin(t√z)/(t√z), increasing since sin y/y decreases on [0,π/2]. Use limits at zero. Its integral therefore lies above the tangent h(1)+h′(1)(z−1)=1+(1−z)/2. Putting u=(1−z)/2 gives (1+u)⁻²≤1−u for 0≤u≤1/2 by expansion. This proves the claim.

After substituting the bounds on R, the sum and the proposed upper bound below are affine in each zⱼ separately. It suffices to compare them at the binary vertices, by successive linear interpolation in each variable. At all ones the sum is L. Otherwise let m be the last zero index, starting indices at one, and k the number of zeros. The sum is 2^(1−k)+(L−m)2^(−k), at most 1+(L−1)/2. Consequently

    α² ‖∇P‖² ≤ L − (L−1)(1−P²)/2.

## Recovering the chord distance

Set d=(L−1)/(2α²)>1/4 and define Φ by Φ(0)=0 and Φ′(p)=[c²−d(1−p²)]^(−1/2). Then ‖∇Φ(P)‖≤1. A shortest spherical arc between two positive vectors stays in that orthant. For product difference Δ in [0,1] its length is at least the absolute difference in Φ. Since Φ′ decreases on [0,1], the smallest such difference is at the top of the range. Hence

    arc length ≥ ∫_{1−Δ}¹ Φ′(p) dp
               ≥ ∫₀^Δ (c²−u²/4)^(−1/2) du
               = 2 arcsin(Δ/(2c)).

The second inequality uses d(2u−u²)≥u²/4. The chord length, twice the sine of half the arc length, is therefore at least Δ/c. Taking limits handles boundary points. Unfolding cannot decrease the distance. The lower bound is approached by changing all magnitudes together near one. This proves the stated constant.

## Scope and checks

The exact gain for eight inputs is about 1.80063. The program verifies 2,046 binary vertices through length ten. Independent numerical tests compare the gradient estimate and pairs of vectors in seven dimensions of the input list, from three to 32. The argument handles every finite length.

The full vector has L+1 simultaneous components. A maximum error per component can cost another factor √(L+1) when converted to Euclidean distance. An observer who clips and normalizes noisy vectors can also pay an extra factor two, as in the [finite aperture estimate](FRONT_STRIP.md). The constant above alone is no guarantee for raw sensor bandwidth, timing or uncertainty in the coupling.
