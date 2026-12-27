# 268 · Four directions or seven at equal shot count?

Both [255](../255-seven/) designs recover the signed winding of a pure d orbital on a specified nonnodal circle from exact expectations. Fewer directions need more information per direction. Which design works better when both get the **same total number of individual angular momentum outcomes**?

Use the [254 angular model](../254-octupole/). The target normal is z. Prepare the same unit state independently N times, N a multiple of 12. Each shot returns one m in {−2,−1,0,1,2} along a preassigned axis, distributed by its squared amplitudes in the corresponding orthonormal basis. No gain, loss, outcome errors or dependence between preparations. The four-axis instrument may use two moments of those **same** observations. The seven-axis instrument keeps just the mean current in each direction. We prescribe the same linear estimation rule, with its score and tilt determined by the design, and the same decision rule. No claim of optimal allocation, optimal estimator or physical implementation.

## Forecasts and exploratory work

1. At exact axes, for every pure state, predict the four-axis design has **less than 77%** of the mean squared error of the seven-axis design on the pair (B,C) of target current coefficients. The mean A is measured identically. We also test a stronger prediction in a different sense. For every nonzero real linear combination of B,C the four-axis estimator should have strictly lower variance.
2. Give explicit simultaneous confidence bounds for deciding winding under finite sampling and small axis errors. Test two separate lower examples, forcing uncertainty at margins of order 1/√N for ideal axes and at order δ with unknown rotations of size δ, even if more processing is allowed.
3. Keep failed auxiliary tests. Better current variance or a smaller confidence bound alone need not imply a lower probability of every kind of classification error on every state.

**Calibration disclosed.** Two read-only NumPy pilots informed the tensor tests. The first used the symmetric square of the five-dimensional state space. For the total variance contrast, seven minus four after division by the common estimator factor, the smallest eigenvalue was about −1.91. The directional contrasts at angles 0,π/6,π/3,π/2 also had negative eigenvalues. That attempted proof failed. Actual states occupy a restricted set of vectors in these spaces. The second pilot applied the same forms on two factors of symmetric powers of order 3,4,5, testing the total and angles 0,π/6. At order three the largest generalized ratio for total variance was about .76846. At π/6 the directional comparison stayed negative in one direction through order four but became positive at order five. This motivated the .77 bound and the uniform angle test below. These small floating-point tests did not examine the polygon vertices below other than the direction at zero. They give no proof of an inequality.

## What is estimated

Allocate N/2 shots to z. Each design estimates A there by the sample mean of a(m)=5(m³−m)/8. Allocate N/2 equally among the D remaining directions with azimuths φ_j=2πj/D and common height h. Put e_j=(cos(2φ_j),sin(2φ_j)), g=(3/2)h(1−h²).

| Design | D | h | Score s(m) away from z | g |
|---|---:|---:|---|---:|
| Seven | 6 | 1/√3 | a(m) | 1/√3 |
| Four | 3 | 1/√5 | (5m³−17m)/8 | 6/(5√5) |

With each tilted score mean y_j the common estimator is

    b̂ = −2 Σ y_j e_j /(D g),        b=(B,C).

Indeed Σe_j=0 and Σe_j e_jᵀ=D I/2. On the four-axis design the mean score is a common term minus g b·e_j by 255. On the seven-axis design the same is true after averaging diametrically opposite azimuths by 254. Thus at exact axes the estimators are unbiased. Use the sign test of 254. If |A|>‖b‖ then W=2 sign A. If |A|<‖b‖ then W=0. At a tie report no decision, even when a particular prior might resolve it.

Write W_j=s(L_j)/g, a Hermitian operator on the five-state space with outcome s(m)/g. The covariance of b̂, times N/8, is

    (1/D) Σ Var(W_j) e_j e_jᵀ.

Thus the total mean squared error on b, in those units, is the average variance. For a unit linear combination in direction (cos α,sin α) multiply each variance by cos²(2φ_j−α). Multiply by two for convenience. The weights become

    1 + x cos(4φ_j) + y sin(4φ_j),     (x,y)=(cos(2α),sin(2α)).

Setting x=y=0 now gives the total variance.

## A test on identical factors

For a normalized state v,

    Var(W) = ⟨v⊗v, P(W) v⊗v⟩,
    P(W) = (W²⊗I+I⊗W²)/2 − W⊗W.

For each design form the weighted average of these operators over its D tilts. Tensor with identities on r−2 other factors and restrict the Hermitian form to symmetric tensors of order r. Write T_r(k,x,y) for **k times the seven-axis form minus the four-axis form** on this space. If T_r is positive definite, the desired strict comparison holds on v raised to its r-fold tensor power. A negative direction in a larger space of symmetric tensors can fail to be a power. It only rejects that certificate.

### One finite test covers all angles

A common rotation by 2π/3 permutes both sets of tilted axes. Conjugating the angular momentum matrices in a basis with real raising and lowering entries reflects the azimuths. Thus positivity of T_r(k,x,y) is invariant under rotations by 2π/3 of (x,y), since four times 2π/3 reduces to 2π/3, and under reflection of y. Only the arc at angles from zero to π/3 needs checking.

Use the rational points

    p(u)=((1−u²)/(1+u²), 2u/(1+u²)),    u=j/32,  0≤j≤19.

These go past the required arc since 19/32>1/√3. For consecutive u,v the intersection of the two unit-circle tangents is

    b(u,v)=((1−uv)/(1+uv),(u+v)/(1+uv)).

The polygon with vertices 0, p(0), the 19 intersections in order and p(19/32) contains the arc. Between consecutive contact points the arc lies in the sector under their two tangent lines. Each intermediate contact also lies on the segment between its adjacent tangent intersections. Since T_r is affine in x,y, strict positivity at the vertices suffices. We predict it for r=5,k=1.

### Exact matrix construction

Index the five L_z eigenvectors by j=0 through 4, eigenvalues j−2. Choose phases making the raising matrix real and positive on its nonzero entries. This follows directly from the angular generators in 254. Acting on the trace-free quadratics gives L²=6I, since (r×∇)²=|r|²Δ−(r·∇)²−r·∇ and the functions are homogeneous and harmonic. The commutators [L_x,L_y]=i L_z and cyclic permutations give the raising norm squared 6−m(m+1). In the basis v_j obtained by multiplying each unit vector by √binom(4,j), the diagonal metric is binom(4,j) and the raising and lowering matrices act by

    J₊ v_j=(j+1)v_{j+1},    J₋ v_j=(5−j)v_{j−1},

with out-of-range vectors set to zero. At azimuth zero set Z=diag(j−2). Then

    K₇=Z+(J₊+J₋)/√2,       W₇=5(K₇³−3K₇)/24,
    K₄=Z+J₊+J₋,            W₄=5(K₄³−17K₄)/48.

These follow from L=hK and the score definitions. Use P(W) on the first two factors. A matrix entry with row index sum minus column index sum m acquires exp(−i m φ) at azimuth φ. After weighted averaging multiply it by

    [D divides m] + (x−i y)[D divides m−4]/2 + (x+i y)[D divides m+4]/2.

For seven axes only even m survive. Every surviving power of 1/√2 then has even exponent, so all these forms have rational real and imaginary parts. For example, compute K₇ in the temporarily rescaled basis 2^{j/2} v_j with raising coefficient (j+1)/2 and lowering coefficient 5−j, then restore each retained operator entry by multiplying by 2^{m/2}. Convert operators to forms by multiplying by the row metric.

For each r use the monomial basis given by sums of distinct words with the same multiset of indices in {0,…,4}, ordered lexicographically by nondecreasing index list. Include each word once and use no normalization. This gives dimensions 15,35,70,126 at r=2,3,4,5. One implementation may use the recursion summing over an identical final letter on both sides weighted by its metric. Another can sum over pairs of distinct-letter *positions* directly by counting identical tails. In this last count for any specified ordered first two letters use exactly one copy of each distinct tail word, so repeated letters introduce no extra multiplicity.

### Certifying signs

Use exact rational complex matrices. One way to test positivity cheaply is to bound each successive Schur complement on both sides. Start with the exact matrix at scale 2⁸⁰, using Gaussian integers where entries are integral. At a rounding step on a matrix of size n floor each real and imaginary part in the upper triangle at integer scale, reflecting the lower triangle by conjugation. For a lower bound subtract 2n on the diagonal and for an upper bound add 2n. The error before this diagonal shift has absolute row sums below 2n, so this is a valid bound in quadratic forms.

For a positive pivot use the scalar Schur complement in the current matrix, keeping the same scale by taking each update as a product divided by the pivot. Apply the rounding step to the remaining block. Strictly positive pivots in the lower sequence certify positive definiteness by induction. A strictly negative pivot in the upper sequence after positive previous pivots certifies a negative direction by the same argument. Use the same rounding rule on the initial matrix even for integral entries. Record unresolved tests instead of treating inability to prove positivity as a negative direction. Use two independent implementations, with exact fractions or integer arithmetic. Save upper-triangle form comparisons by exact checksums of all real and imaginary entries, and the first nonpositive pivot or the minimum positive pivot from the required sequence.

## Finite-shot decisions

Put M₀=15/4 and let M be 15/4 for seven or 3/2 for four. These bound the absolute pole and tilt scores. Consider axis errors chosen before the outcomes, with each actual direction deviating from its intended direction by at most δ radians. This includes a common unknown rotation. Analyze the bias and the random fluctuations separately.

For either score s at any axis its operator changes in norm by at most δ times the norm of the commutator of diag(s(m)) with L_y, by integrating rotation along a great circle. In the unit basis, multiplication by i gives a real symmetric tridiagonal matrix with off-diagonal entries of magnitudes a,b,b,a. These come from successive score differences times 1,√6/2,√6/2,1. The norm is √(a²+2b²) by reflection after sign changes. This gives L₀=15/4 for the pole and L equal to 15/4 for seven, √189/4 for four. Thus the sum of the absolute pole bias and the norm of the b bias is bounded by

    K δ,        K = L₀ + 4 L/(3g).

Indeed |Σ c_j e_j|≤2D/3 for |c_j|≤1, by the three equilateral directions with equal multiplicities, maximizing on the sign cube. This estimate allows each tilt to move independently.

For any real a and vector u in the plane,

    |a|+‖u‖ ≤ max_{σ=±1, j=0,…,5} [σ a + e′_j·u / cos(π/6)],

where e′_j are the six unit vectors at successive steps of π/3. Apply this to the centered errors in Â and b̂. In each of the 12 fixed contrasts the sum of squared half-ranges of its independent shot contributions is

    V/N,       V=2 M₀²+4 M²/(g² cos²(π/6)).

The factor 4 uses Σ(e_j·e′_k)²=D/2. A centered variable of range 2r has log moment generating function at parameter t at most t²r²/2. Its second derivative is variance under the exponentially tilted law, at most r² by comparison to the midpoint. Independence, the exponential Markov inequality and optimization in t therefore give probability at most

    12 exp(−N w²/(2V))

that the combined error |Â−A|+‖b̂−b‖ exceeds Kδ+w. Use w=4√(V/N), giving probability below .01. If the true margin ||A|−‖b‖| exceeds Kδ+w, the estimated decision agrees with the true one on the good event. Equivalently an observer may abstain unless the estimated margin exceeds this threshold. The probability of issuing a wrong answer with that abstention rule is below .01, without conditioning on a decision. This follows from the triangle inequality and preservation of the sign of A in the two-turn case.

## How small a margin can defeat any decision?

These examples allow full processing of each outcome and even adaptive axis choices. Consider estimators required to give an answer. If abstention is allowed, count it as a failure here.

**Finite statistics.** At perfect axes take the two states

    f_±=(x+iy)² + (1±s)(x²+y²−2z²),      0<s≤1/4.

Their squared norms are n_±=8/15+(4/5)(1±s)². On the equator they have margins 2s/n_±, both greater than s. Their windings are respectively zero and +2. After normalization the squared overlap is

    R=1−4s²(8/15)(4/5)/(n₊ n₋) ≥ 1−2s².

The last bound follows already from n₊≥4/3, n₋≥8/15+9/20. At any axis the sum of square roots of corresponding probability products is at least √R by the triangle inequality on the overlap. Iterating conditional probabilities shows the same sum for the complete N-shot record is at least R^{N/2}, since on any common history the rule chooses the same axis. Use the same random seed in both cases and average if the protocol randomizes. By Cauchy applied to sums and differences of probability square roots, total variation is at most √(1−R^N). Hence the worst probability of error on the pair is at least (1−√(1−R^N))/2. At s=1/(4√N) this exceeds .32 since R^N≥7/8. At fixed N the bound tends to 1/2 as s goes to zero.

**Unknown rotation.** Put ω=(−1+i√3)/2. Use the cyclic quadratic x²+ω y²+ω² z², of squared norm 2/5. Write θ₀ with sin θ₀=1/√3, cos θ₀=√(2/3). At normal

    n(θ)=(sin θ/√2,sin θ/√2,cos θ)

use the positively oriented frame (∂_θ n, (−1,1,0)/√2, n). Divide the trace by ω². Its coefficients in 1,cos(2φ),sin(2φ) are

    (3 sin²θ−2)/4,    3 sin²θ/4,    −i√3 cos θ/2.

Take θ=θ₀±δ with 0<δ<π/2 and 0<t=tan δ/√2≤1/32. Then sin θ=(1±2t)/√(3(1+2t²)) and cos θ=√(2/3)(1∓t)/√(1+2t²). The two strict windings are −2 and zero respectively. Each margin equals

    (5√3 cos θ/4) |3 sin²θ−1|
    ≥ (5√2/4) (31/32) (63/16) t / (1+1/512)^{3/2} > 4δ.

Here δ≤√2 t. Rotate coordinates once so n(θ₀) is the nominal pole. In each explanation rotate the state and **all actual measurement axes together** by the rotation of size δ carrying n(θ₀±δ) to the nominal pole. Every observed outcome has the same law in the two explanations, while the true winding at the fixed nominal target differs. The worst error probability is at least 1/2 even with unlimited shots. This example assumes the actual axes are known only up to the error budget.

## Tests and withdrawal

Use two exact implementations with no input files. Save intervals and matrix summaries in `bounds.csv`, tests in `controls.csv`. Keep failed comparisons and verification failures distinct.

1. Check score values and ranges, K and V in each design and the fitted coefficients on the full linear models of 254 and 255. Require both bounds to be smaller with four axes. For N=120000, δ=.001 predict total thresholds below .11 and .20 for four and seven respectively. Check 12 exp(−8)<.01 by a finite lower sum for exp(8). Check the uniform constants for both lower examples. A negative control treats the four-axis tilt score bound M as an angular derivative bound. Require L>M, and explain why this matters.

2. Check Hermitian symmetry of all forms. Compare exact rational sums of their upper-triangle entries weighted by row-major index starting at one, separately for real and imaginary parts, plus the signed pivot records above. Use exact dyadic rounding in both implementations. For the total variance predict a negative direction at (r,k)=(2,1) and (3,.76), positive definiteness at (3,.77). For directional tests use (x,y)=(1,0) and (−1,0). The latter is equivalent to the pilot direction α=π/6 by rotation. Predict negative directions at r=2 for both and at r=3,4 for (−1,0), positive definiteness at r=3 for (1,0), always k=1 in these comparisons. Use the upper sequence for predicted negatives and lower sequence for predicted positives. Failure of a predicted sign counts as a miss or unresolved, without a converse inference.
3. Require strict positive definiteness for r=5,k=1 at the origin, both endpoint contacts and every tangent intersection in the polygon test. Verify all tangencies, ordering and coverage by rational inequalities. The directional claim needs every vertex. The total variance claim needs only its own strict test. Each numerical comparison concerns precisely these designs at perfect axes. Neither supports a universal statement about other schemes or about a lower error probability under all decision rules. An error in the angular identities, proof, or matrix enclosure withdraws its dependent conclusions.
