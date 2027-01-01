# A reversible spin interaction that adds and multiplies signed counts

Experimental · [Rational grid](spins.py) · [Published map comparison](spin_check.py) · [Continuous model](CURRENTS.md) · [Turning the input axis](LOOPS.md)

**Use two streams of signed steps.** One advances along axis one and the other along axis two. Count a step backward as −1. After a complete crossing, two fixed linear measurements give the sum and an approximation to the product. One final rounding gives the exact integer product in a declared range. Inserting a step followed by its reverse anywhere in either input changes neither answer. It can still change the energy and the time needed.

## One local rule

For incoming vector increments a,b take outgoing u=a+c and v=b+c. Write × for the vector cross product.

    c = κ [(a+u)/2] × [(b+v)/2].
    d = κ(a−b)/2,    h = κ a×b,    c = (h+d×h)/(1+|d|²).

Expansion gives c=h+d×c with h perpendicular to d. The displayed solution is unique because the difference of two solutions would be perpendicular to itself. Each length is preserved, since c is perpendicular to both averages. The cell keeps u−v=a−b. Negative κ reverses the update.

This midpoint rule approximates an integral of the [current equation](CURRENTS.md) across a small rectangle. We can also study it as an exact discrete model. For unit vectors it is the two-spin rule of [Krajnik and Prosen, equation 1](https://arxiv.org/pdf/1909.03799#page=3) with input spins (a,−b), parameter τ=1/κ and returned pair (−v,u). Indeed σ²=(1−a·b)/2 gives u=(a−κ²σ²b+κ a×b)/(1+κ²σ²). The independent script verifies that identification on 300 rational examples. We do not transfer claims about an infinite chain to this finite experiment.

## Why a step backward cancels

Send a given step a past b, then through −b. After the first update the next pair is (u,−b). The prescription −c satisfies the midpoint equation for that pair. By uniqueness the new outputs are a and −v. The two opposite steps remain opposite, and their partner returns to a. The mirror argument holds for (−a,v). Applying the identity successively proves cancellation through an entire opposing stream, even one already altered by previous encounters. This also gives the inverse for a whole reversed, negated sequence.

For a word along a fixed axis with steps ±1, removing adjacent opposites leaves just the net signed count. Any two spellings of that count are therefore interchangeable for both final totals. In the discrete rule a step of length one and two steps of length one half can give different results. The continuum change of variables has a larger domain.

## One pair gives two answers

Let A and B be the signed counts with magnitudes at most N, N≥1. Let U,V be the two totals after all pairs have met. Then U−V=(A,−B,0), so measuring coordinate one minus coordinate two of this difference gives A+B. It already existed in the launch. The interaction generates U₃=V₃. With κ=1/(3N²), read U₃/κ and round to the nearest integer.

To justify this, remove all opposite pairs in the proof only. Remaining steps have unit norm. Across |B| encounters a first-stream step can move at most κ|B| in Euclidean distance from its original signed axis since |c|≤κ. The second bound is κ|A|. The dot product of two unit vectors is one minus half their squared distance. So the first midpoint has axial error at most κ²B²/2, and the second at most κ²A²/2. The other two transverse entries contributing to the third coordinate of the cross product have absolute product at most κ²|AB|. It follows that

    |U₃/κ − AB| ≤ κ² |AB| (|A|+|B|)² / 2 ≤ 2/9.

The same bound holds in the continuous model for arbitrary signed profiles on the two axes. Change to oriented area coordinates first. In the resulting rectangle both currents have unit length and their derivatives along opposite rays have magnitude at most κ. Integrate the same pointwise estimate over its area |AB|. This also covers zero by continuity or exact cancellation.

One sufficient extra absolute error budget on U₃ is strictly below 5κ/18. This is a tolerance at the final detector. Errors during motion and misaligned axes require separate analysis.

## Verification and cost

All 961 pairs of signed words of lengths zero through four were checked as fractions at N=4. The 81 distinct pairs of net counts predicted the full outgoing totals. The largest error before rounding was below 0.039. One output denominator needed 183 bits. The work includes all pair crossings in the original words and a fixed initial choice of axes. The same answers can be computed cheaply by counting. The test concerns physical reuse and hidden information, with no efficiency claim.
