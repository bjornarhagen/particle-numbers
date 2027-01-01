# Can another choice of sensors do better?

Experimental · [Sharp trailing gain](EDGE_GAIN.md) · [Tuning](FRONT_TUNING.md) · [Direction test](best_sensor.py) · [Calibration checks](setting_interval.py)

**Among fixed linear sensors that discard at least one direction and cannot amplify the Euclidean input norm, the last L components give the best possible gain.** A different linear mixture can tie this bound. No such mixture can beat it. A separate calculation below gives the exact price of an unknown common coupling in a noiseless experiment.

## Normalization

Use the [single front](EDGE_MINIMUM.md) Z with angles θᵢ=δMᵢ for signed |Mᵢ|≤1. Let A be a real matrix with ‖Av‖₂≤‖v‖₂ for every v and a nontrivial kernel. Fix 0<δ<π/2. Normalize the sensor because otherwise multiplying every output by an arbitrarily large constant would make the inverse gain artificially small. We compare the smallest Lipschitz constant required to recover P=∏Mᵢ from AZ, with noise measured **after** A.

## A direction that every such sensor must handle

Choose a unit k in the kernel, oriented with k₀≥0. A purely terminal k loses the product sign and precludes exact recovery. Otherwise consider points where all the angular magnitudes equal t with 0<t<δ. The signs of Z₁,…,Z_L are independently selectable by the signs of successive inputs. Align the intermediate coordinates with k and the last one opposite k_L. A zero entry imposes no constraint. The initial coordinate Z₀ is positive.

At these points the differential, on any tangent vector w, is

    dP(w) = g(t) w_L,       g(t) = (t/δ)^(L−1) / (δ cos t · sin(t)^(L−1)).

Indeed differentiating P and Z_L with respect to each signed angle gives that same ratio for every partial derivative. The angular coordinates span the tangent space. The chosen signs give k·Z>0 for small positive t. The earliest nonzero entry before the terminal one contributes a positive lower power of t than the terminal term.

If k·Z ever vanishes along this path, then k_L≠0 and k is a tangent direction with zero measured derivative and nonzero product derivative. A Lipschitz inverse is impossible. Otherwise k·Z stays positive. At each point take

    w = e_L − k Z_L/(k·Z).

This vector is tangent, ‖Aw‖₂=‖Ae_L‖₂≤1 and w_L≥1. Comparing infinitesimally close realizable records forces the inverse gain to be at least g(t), even if the decoder itself has no derivatives. Letting t tend to δ gives

    K ≥ 1/(δ cos δ · sin(δ)^(L−1)).

The [trailing sensor](EDGE_GAIN.md) attains this bound. Thus the [best setting](FRONT_TUNING.md) is optimal over this entire class. At the critical angle the same argument makes the bound infinite, consistent with the [missing-direction test](FULL_FRONT.md). The [full-vector result](QUARTER_GAIN.md) uses all L+1 components and has no missing direction.

## An unknown calibration

Now assume noiseless full or trailing data and 0<d₋≤δ≤d₊≤π/2. The smallest possible worst-case absolute product error is

    (1−(d₋/d₊)^L)/2.

When P is zero the last component detects this. Otherwise the record determines the magnitudes of all angles and the product sign. Let U be the signed product of the angles, m their largest magnitude and D=max(d₋,m). The possible products have endpoints U/d₊^L and U/D^L. Every intermediate coupling in [D,d₊] is compatible because the input magnitudes can be rescaled. The midpoint minimizes worst-case absolute error. Since |U|≤D^L its error is at most the displayed bound. All angles equal to d₋ attain the bound, or approach it using smooth inputs of area just below one. The same observations must serve both endpoints, so no decoder can do better.

The direction check exercises 1,209 sensors, differentiating the coordinate map directly. A second program verifies the midpoint errors on rational input grids. This comparison does not price the calibration apparatus, allow adaptive observations, or bound errors introduced before the wave reaches the sensor.
