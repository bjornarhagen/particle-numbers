# 166 · Independent checks of the continuum permanence test

[156](../156-persist/) combines an error estimate, exact polynomial calculations and an energy barrier. Search for mistakes by deriving the nonlinear bound without differentiating the force and checking selected reference steps without packing integers. Keep these tests independent of whether the original attempt succeeds.

## Secants of the force

After the velocity shift in 156, the nonlinearity to estimate is F(x) = (A−|x|²)x with A = 53/16. View x as a two-component real vector. Suppose L ≤ |x|², |y|² ≤ H with both radii in [L,H]. In 156 use L = V−1/64, H = U+1/64. Let B dominate both A−L and 3H−A. Put

    a = x−y,      b = x+y,
    c = 2A−|x|²−|y|²,      d = a·b.

Then

    2(F(x)−F(y)) = c a−d b,
    |c a−d b|² = c² |a|² + (|b|²−2c) d².

The right side is at most max(c², (c−|b|²)²) |a|². If the coefficient of d² is nonpositive, discard that term. Otherwise use d² ≤ |a|² |b|². Since |b|² ≤ 2(|x|²+|y|²),

    −2B ≤ c−|b|² ≤ c ≤ 2B.

Hence |F(x)−F(y)|² ≤ B² |x−y|² directly from the endpoint radii. This proof does not require a lower radius throughout the connecting segment.

Ask Lean 4.28 with Std alone to check the real polynomial identities, inequalities and conclusion over a linearly ordered commutative ring. Also check the scalar estimate used in 156. If P and R stand for the norms of the shifted velocity error and field error, and Y is the combined error, then

    4P²+9R² ≤ 4Y²   implies   3PR ≤ Y².

Thus for B ≥ 0, if D represents half the derivative of Y² and δ bounds the residual norm,

    4D ≤ −Y²+4BPR+4δY   implies   12D ≤ (4B−3)Y²+12δY.

This checks a conditional step only. The Lean proof does not construct solutions, establish an integrated estimate, prove the numerical data valid or settle the topology.

As a finite check use all ordered pairs x,y from {−2,−3/2,…,2}², setting L and H to the smaller and larger squared radius for that pair. Use exact rational arithmetic, including x=y. Predict no failure of the full bound. Try replacing 3H−A with H−A, which ignores radial stretching. Predict at least one failure, particularly x=(1,0), y=(2,0). Save counts grouped by ordered squared radii in `inequalities.csv`.

## Check the polynomials by a different multiplication

For each attempt represented in [156's steps](../156-persist/steps.csv), let n be the last step recorded. Select steps 1, ceil(n/4), ceil(n/2), ceil(3n/4), n, omitting duplicates. Verify all initial conditions, joins, upper-bound recursions and endpoints. At the selected steps recompute the continuum residual and squared-radius bounds by ordinary coefficient products and sums. Use arbitrary-precision integers, no encoding of several coefficients in a single integer and no imported generation or verification code from 156. The spatial modes and powers of time both range over the full product, including the two truncation tails.

Predict equality to every saved U, V and integral numerator at selected steps. Require every rounded coefficient to pass the half-open nearest-integer inequality from 156. As a negative control add one integer unit to mode zero of the quadratic time coefficient without changing either initial row. The residual at time degree zero depends on that coefficient only through the acceleration, so the mutation must fail the nearest test. Report whether omitting the tail outside degree p or spatial index ±K reduces the integral estimate. Predict at least one strict loss from truncating time. Make no prediction for spatial tails.

Save `slabs.csv` with the selected results and tail controls. Independently multiply in a different order for the replay. One method should form |w|² before multiplying by w, the other w² before multiplying by the conjugate. This is a partial audit of the full polynomial calculation. Unselected residuals remain the responsibility of [156's full replay](../156-persist/check.py).

## Check the terminal energy in real harmonics

At every endpoint tested in [156](../156-persist/targets.csv), change from real Fourier coefficients c_m of the complex field to a cosine expansion of its real part and a sine expansion of its imaginary part. For m>0 their coefficients are c_m+c_{−m} and c_m−c_{−m}. The cosine coefficient at zero is c₀. Repeat for the velocity. Each nonconstant mode has mean square weight 1/2. The spatial derivative has an extra multiplier m/4. For the potential use the product-to-sum identities for cosines and sines to build the cosine coefficients of 1−|w|², then take the same weighted sum of squares.

Predict agreement with every recorded J, the upward rounding of its square root, the signed margin at index −1 and both pass flags. Save these checks in `endpoints.csv`. An empty list of tested endpoints yields no empirical support for this part. Failure of a control or a disagreement is to be reported even if the final winding forecast still matches.

The scripts consume `steps.csv` and `targets.csv` from 156. The fast check covers the algebraic controls, all joins, scalar estimates and terminal energy, conditional on the saved residual rows. The full selected-step check requires `--replay`.
