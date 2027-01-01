# Exact error amplification for a chain

Experimental · [Front coordinates](EDGE_MINIMUM.md) · [Checks](edge_gain.py) · [Independent metric](edge_metric.py) · [Choosing the coupling](FRONT_TUNING.md)

**The exact worst-case gain of the last L components for a product of L real areas is**

    K = 1 / (δ cos δ · sin(δ)^(L−1)).

Gain means the smallest possible Lipschitz constant from Euclidean errors in the observed components to absolute error in the ordinary product. Use one unit-height [front](EDGE_PAIR.md), angles θᵢ=δMᵢ with |Mᵢ|≤1, and 0<δ<π/2. This is for the specified L components. Other linear observations with different normalization can have different gains. A [comparison across sensors](BEST_SENSOR.md) shows why these components are optimal among contractions that discard at least one direction.

The input class includes arbitrarily close approximations to every area in the unit interval by C¹ pulses of height at most one. We impose no common slope bound. Near the largest areas those preparations can be expensive. A smaller area range changes the calculation.

## Fold the signs

Use [Z₁ through Z_L](EDGE_MINIMUM.md). Replace the first L−1 of those readings by their absolute values and keep the terminal sign. Folding cannot increase distance. The folded data have the same ordinary product and coincide with the data for inputs whose first L−1 areas are nonnegative, with the entire product sign passed to the last area. For L=1 no folding is needed.

The folded set, including its limit points, is exactly the following closed convex region in L coordinates.

    ‖z‖₂ ≤ sin δ,
    ‖(zᵢ₊₁,…,z_L)‖₂ ≤ tan δ · zᵢ       for 1≤i<L.

Indeed these are the inequalities for the first radius and the successive angles. Conversely choose the first angle by the radius, then each successive magnitude by the ratio of adjacent tail norms. Give the last angle the terminal sign. If a tail vanishes, fill later angles with zero. When L=1 use the signed inverse sine of the single coordinate. Each displayed condition is convex by the triangle inequality.

## The sharp constant

Write s=sin δ. At an interior point with nonzero last coordinate the derivatives of z with respect to the L areas are mutually perpendicular. The first changes only the radius and has length δ cos θ₁. Each later one rotates a vector of length equal to the preceding tail norm and has length δ ∏_{j<i}|sin θⱼ|. This follows recursively by differentiating a unit vector, whose derivative is perpendicular to it.

For the product P the squared norm of the gradient in the observed coordinates therefore equals

    (∏_{j>1} Mⱼ)² / (δ cos θ₁)²
    + Σ_{i=2}^L (∏_{j≠i} Mⱼ)² / (δ ∏_{j<i} sin θⱼ)².

The ratio |M|/|sin(δM)| increases up to 1/s on this range, with limit 1/δ at zero. Every term is largest in the limit where all magnitudes approach one. Thus the squared maximum is

    δ⁻² (1/cos² δ + Σ_{i=2}^L s^(−2(i−1))) = K².

Interior derivatives approach this value, giving the lower bound even with all signs positive. For the upper bound integrate along a straight segment inside the folded region. On z_L=0 the product is zero and continuous, since |P|≤|z_L|/s^L by concavity of sine. Split a crossing segment there, and take limits to include boundary points. The positive and negative parts each satisfy the same gradient bound. This proves sharpness for the original data as well.

For arbitrary off-model measurement errors one can fold, project to the nearest point of the closed convex region, then decode. [Euclidean projection is nonexpansive](https://web.mit.edu/course/6/6.252/www/LectureNotes/6_252%20Lecture08.pdf#page=8), so this gives the same guarantee. This existence result counts a convex optimization in the observer. The checks use exact-model data and estimates of nearby slopes.

## What costs the gain?

For δ=1/8 the sharp gains are about 64.67 at length two, 4,161 at four and 17.22 million at eight. The gain of the [simpler two-channel decoder](EDGE_PAIR.md) used a different noise norm and separate bounds. The code compares 4,000 pairs and finite differences near the limiting corner. A second calculation checks 1,920 folded distances.

Giving the encoder the nonlinear rule M=arcsin(sx)/δ for |x|≤1 changes the problem. The terminal reading alone becomes s^L times the desired product. Its gain s^(−L) is only a factor δ/tan δ times the original gain. The encoder now supplies inverse sines for all inputs. Altering the coupling has a larger effect.
