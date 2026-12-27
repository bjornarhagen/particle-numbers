# 270 · Which five probabilities decide a turn when the mean vector is zero?

Consider a normalized pure angular wave of degree two. Assume **all three components** of its angular momentum expectation vanish. Along one axis we know the five probabilities P₂,P₁,P₀,P₋₁,P₋₂ exactly. We want the set of possible answers on that axis's great circle. Include a separate answer for a zero on the path. Also detect probability lists impossible under the assumptions.

[267](../267-cyclic/) tests one special family and gives a false match in this larger class. Here we predict an exact interval rule without the cyclic assumption. This cannot reduce the number of axes [255](../255-seven/) and [261](../261-outcomes/) need for unrestricted pure states. A vanishing mean along the measured direction alone gives no reason to impose the other two equations.

## Coordinates and the ellipse

Use the angular model of 254. Take the specified axis as z. The following basis has common squared norm 8/15 in sphere mean, in descending order of m.

    (x+i y)²,   −2z(x+i y),   √(2/3)(2z²−x²−y²),   2z(x−i y),   (x−i y)².

A common factor normalizes it. Orthogonality follows from azimuthal frequencies. Acting with L_x+i L_y for L=−i r×∇ on the basis from right to left sends each member to its neighbor with coefficient 2, √6, √6, 2 respectively and kills the last one. Indeed L_x+i L_y sends x+i y to zero, z to −(x+i y) and x−i y to 2z. This fixes the signs.

Assume nonnegative probabilities summing to one. Write

    A=√P₂, B=√P₋₂, R=√P₀, U=P₁, V=P₋₁,
    S₁=U+V, S₂=A²+B², D=A²−B²,
    q=√(2/3) R, k=√6 R.

Require U−V=−2D for the measured mean. Choose overall phase and transverse axes so the complex amplitudes are

    A e^{iγ},   u,   R,   conj w,   B e^{iγ},     |u|²=U,   |w|²=V.

A rotation about z sets the two outside phases equal, allowing any phase convention on a zero component. The two transverse means vanish precisely when

    a u + b w + k conj(u+w)=0,       a=2A e^{−iγ},    b=2B e^{iγ}.         (1)

Only one additional real parameter matters. Put

    Y=2AB cos(2γ),      −2AB≤Y≤2AB.

On the equator the angular field up to common normalization is

    e^{iγ}[(A+B) cos(2θ)+i(A−B) sin(2θ)] − q.

When D≠0 the ellipse is nondegenerate. Testing whether zero is inside gives

    T(Y)=D²−q²(S₂−Y).

A positive value means winding 2 sign D, zero means a node, and a negative value means winding zero. Indeed multiply the usual inside test by (A+B)²(A−B)² and expand. This includes one outside amplitude zero, when the ellipse is a circle.

## The full interval rule when D≠0

Equation (1) has a solution exactly at the Y satisfying

    F=U(k²+4A²)−V(k²+4B²),
    Φ(Y)=16 k²(U² A²+V² B²−UV Y)−F² ≥ 0.                              (2)

To prove it, put s=u+w. We have a≠b by D≠0. Also U+V>0 by the measured mean, so (1) forbids s=0. Hence

    u=(−b s−k conj s)/(a−b),    w=(a s+k conj s)/(a−b).

Let ζ=s/conj s. The required ratio of squared lengths is equivalent to

    U |aζ+k|² − V |bζ+k|² = F + 2k Re[(Ua−Vb)ζ] = 0.

On the unit circle for ζ this is possible precisely by (2), since |Ua−Vb|²=4(U²A²+V²B²−UVY). The two vectors aζ+k and bζ+k cannot both vanish. Once their ratio condition holds choose |s| to set the sum of squared lengths to U+V. This also covers U or V zero.

Intersect [−2AB,2AB] with the condition Φ(Y)≥0. Both Φ and T are affine in Y. An empty interval means no such state. Otherwise every point of the interval is achieved, so take the signs attained by T there. Endpoints suffice since T is nondecreasing.

### A different elimination for the checker

Suppose |b|²≠k². Solve (1) for w and its conjugate directly.

    (|b|²−k²)w=(k²−conj(b)a)u + k(conj(a)−conj(b)) conj(u).

As arg u varies, the squared length of the right side covers

    U [(√J−√K)²,(√J+√K)²],
    J=k⁴+16A²B²−4k²Y,      K=4k²(S₂−Y).

The interval also holds at U=0. Require V(4B²−k²)² in that interval. After squaring once, the check is affine because J−K is constant. If |b|²=k² solve for u by interchanging A,B and U,V. One denominator always works since D≠0.

## When D=0

Now A=B and U=V. Every γ is feasible. When a=b choose u=−w of the required magnitude. When a≠b and U>0 use the solution above with real s. The two magnitudes are equal since a,b are conjugates and their sum condition lets us set the scale. If U=0 set u=w=0.

The trace is the segment 2A e^{iγ} cos(2θ)−q. When q=0 only a node is possible, including an identically zero trace. When q>0 a zero-free trace is possible at γ=π/2 and has winding zero. A node is also possible exactly when q≤2A, by taking γ=0.

## A simplification that needs every probability positive

For a feasible list with all five entries positive and D≠0 we predict

* Zero winding is possible iff q>|A−B|.
* Two turns in magnitude are possible iff q<A+B and

      9D² < (1−4P₀)(2S₁−S₂+3P₀).                                   (3)

Indeed Φ decreases strictly, so the left endpoint is always allowed. The first comparison is T(−2AB)<0. For the second, the unique zero Y₀=S₂−D²/q² of T must lie strictly below 2AB and strictly below the zero of Φ. This allows Y₀ below the entire physical interval as well. The first test gives q<A+B and the other follows from

    Φ(Y₀) = 16D²[(1−4P₀)(2S₁−S₂+3P₀)−9D²].

The substitution uses U−V=−2D and S₁+S₂+P₀=1.

**Failure during derivation.** We first proposed the same strict inequality even when a probability vanishes. The cyclic spinor of [267](../267-cyclic/) with P₂=1/3, P₋₁=2/3 gives equality in (3) while the trace winds twice. Here k=0, so the upper cut from Φ disappears.

Another failure with k>0 is the probability vector (6,0,2,6,3)/17. Here k=2B and u=0. Take w=i√V exp(−iγ/2), which solves (1) for any γ. We have A−B<q<A+B. The trace winds twice at γ=0 and makes no net turn at γ=π/2. Intermediate angles include a node. Again (3) gives equality.

### Which cyclic readings can a different zero-mean state imitate?

Impose the measured second moment S₁+4S₂=2, as it would be for the cyclic family. Then S₂=(1+P₀)/3. If D≠0 and P₀>0, a feasible list has all five entries positive. Indeed |D|≤S₁/2<S₂. If U=0, equation (1) forces k=2B while B²=(S₂−D)/2=P₀/2 contradicts k²=6P₀. The V=0 case follows by exchange.

Thus q²<S₂ and q<A+B. For a feasible list as above, the ambiguity between turning twice and not turning holds **exactly** when

    9D² < min(4P₀,1−4P₀).

This follows by substituting for S₁,S₂ in (3) and squaring S₂−q²<2AB in the first comparison. The strict ambiguity test also excludes P₀=0 when D≠0, since the centered nondegenerate ellipse always turns. If D=0 there is no winding ambiguity on a zero-free circle. These conclusions suppose the entire mean vector vanishes. They allow noncyclic states even when the data fit the cyclic class.

## Exact tests

These tests use the derivations and failed simplification above, plus the false match and boundaries of 267. No new grid was scored. Use two rational implementations, with no staged inputs. Compare all strict and equality cases exactly by squaring only after checking signs.

1. Enumerate every nonnegative integer vector summing to 48 and satisfying the measured zero-mean equation. Divide by 48. Include all impossible cases under (1) in `tests.csv`. For each list give the complete set of possible outcomes, distinguishing a node, zero winding, and ±2. Compute the interval by (2) in one implementation. In the other solve directly for u or w, test the affine condition on the physical interval and locate any node of T independently.
2. Test reversal of all five slots and the conditional simplifications on the entire grid. Predict examples with positive entries, D≠0, for each of rejection, forced nonzero winding, forced zero winding, and ambiguity between both on zero-free paths. A nodal option does not prevent a forced answer under the zero-free promise. Expect at least one grid case using the alternate denominator in the second implementation. Record these tests in `controls.csv`.
3. Add the two explicit failures of (3), plus (25,0,6,32,9)/72 and their reversals. The third should permit a node and nonzero winding, with no zero winding, since q=A−B. Check (1) by substitution for the second and third at γ=0,π/2 and verify the two endpoint signs. Verify equality in (3) for all three, predicting that the strict test would wrongly exclude winding in each.
4. For the cyclic-compatible test with all probabilities positive and D≠0, compare the two sides of the individual cuts on (P₀,D²)=(9/80,133/6480), (1/8,1/18), (1/8,1/36), (32/121,27/1331). The first is the false match of 267. The second and third use r=1/2 in 267 with the product term cos(3 arg m)=1 and 0 respectively. The last uses the orientation proportional to (3,1,1). Predict both winding magnitudes for the first and third, only a node for the second and only zero winding for the last. Use both signs of D. The hypotheses and reductions here are analytic. These four comparisons need no irrational probability table.

Retain missed grid forecasts. A failure of an elimination, phase construction or sign criterion withdraws its dependent claims. No assertion about mixed states, measurement noise or spatial vortex detection is included.
