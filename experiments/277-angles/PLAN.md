# 277 · A fixed spin angle that works at every degree

Can one physical tilt give a finite list in [272](../272-adaptive/) at **every spin**? Predict yes. The two misses at t=1/2 point to a competing obstruction. Every positive rational value of **t²** fails from a finite degree onward. We predict one exact role for the golden ratio in a bound on the determinants and challenge whether that gives it any practical advantage.

Use pure states only, exact labelled probabilities along two axes, integer or half-integer s>0, m=2s, n=m+1. Write

    θ = angle between axes in (0,π),     t=tan(θ/2),     x=t².

Call a tilt safe at m if **every** list of compatible rays is finite. By 272 this holds exactly when every square minor of the spin transition matrix is nonzero. Rotations around either axis only supply phases. Take the real meridian. Use the matrix B(t) with columns (X+t Y)^{m−j}(Y−t X)^j in monomial coordinates, and

    D_jj = 1/binom(m,j),    U(t)=D^{1/2} B(t) D^{−1/2} (1+x)^{−m/2}.

All reported minor sizes refer to the **orthonormal** matrix U. Replacing x by 1/x reverses the second axis up to meridian and basis choices. This permutes rows and changes signs up to column signs, preserving all sizes. Measure a k by k minor by its **squared** absolute determinant d, and write K=k(n−k).

## Explain both failures at once

Let R=(0,…,k−1) and take any increasing column set J of size k<n. Write

    L=Σ_{j in J} j − k(k−1)/2.

In B divide each column j by (−t)^j. Entry r becomes a polynomial of degree r in j with leading coefficient (−t−1/t)^r/r!, by expanding

    Σ_{a+b=r} binom(m−j,a) binom(j,b) t^a (−1/t)^b.

Taking the first k rows gives a Vandermonde determinant times these leading coefficients. Hence the minor on R,J in U is a nonzero constant times

    sin(θ/2)^L cos(θ/2)^{K−L}.

Differentiating with respect to θ/2 replaces row set R by R′=(0,…,k−2,k) with a nonzero multiplier. The tridiagonal generator in [272](../272-adaptive/PLAN.md#a-pair-of-spin-axes-with-every-minor-nonzero) has no diagonal entries and all other one-step row changes repeat an occupied row. Therefore the R′,J minor vanishes when x=L/(K−L), 0<L<K.

Take **x=p/q** with positive coprime integers p,q. Then sin²(θ/2)=p/(p+q). For every **m≥p+q**, take k=p+q, J the first q and last p columns. Then L=p(n−k), K−L=q(n−k). This proves failure at every such m. At m=p+q even the single entry B_{1,p} vanishes by its row polynomial. No claim that earlier m always work. The failures at m=5 and 6 in 272 use p=1,q=4.

For the same row set R and the first k or last k columns, the constant above has magnitude one by evaluation at θ=0 or π respectively. Thus at every tilt some k-minor has

    d ≤ min(sin²(θ/2), cos²(θ/2))^K ≤ 2^{−K}.

## Nonzero at every degree

By the leading-order result of 272 any transcendental x works at every m. Here is an algebraic test giving more explicit angles.

For index sets I,J of size k the polynomial minor of B has a factor (1+t²)^{k(k−1)/2}. Indeed expand using

    Y−t X = −t (X+t Y) + (1+t²)Y.

The term using the last summand l times is proportional as a column to (X+t Y)^{m−l} Y^l. In a determinant the k selected l values must all differ. The remaining polynomial has integer coefficients and degree at most mk−k(k−1)=K. Since B(−t)=D^{−1} B(t)ᵀ D, the **product** of the reduced I,J polynomial and the reduced J,I polynomial at −t gives

    Q(x) = (1+x)^K d.

It is even in t, by parity of the row and column indices in each monomial. Hence Q has integer coefficients and degree at most K. Using the transpose relation here is important for the normalization.

At x=−u², 0<u<1, evaluate the same rotation at imaginary half-angle i b, b=atanh u. The generator G in orthonormal coordinates is real tridiagonal skew-symmetric with positive entries immediately below the diagonal. Conjugating iG by the diagonal with entries i^j, as D₀⁻¹(iG)D₀, makes both adjacent diagonals positive. On increasing k-subsets the additive exterior generator moves one index at a time without crossing. All its entries are nonnegative and the graph is connected by adjacent moves. Every entry of the exponential for b>0 is strictly positive by the power series. Undoing diagonal phases preserves nonvanishing. Thus Q(−u²)≠0.

This is the tridiagonal mechanism in [Schwarz on totally positive systems](https://msp.org/pjm/1970/32-1/pjm-v32-n1-p20-s.pdf) and [Margaliot and Sontag](https://arxiv.org/abs/1802.09590). The imaginary angle is a polynomial test. No imaginary spin rotation is needed experimentally.

Any positive algebraic x with a **negative real conjugate** now works at every m. If Q vanished at x it would vanish at the conjugate by rational polynomial division. For a conjugate below −1 first replace x by its reciprocal. A conjugate exactly −1 is impossible. In contrast, irrational x=2−√3 has a positive conjugate and B_{2,2}=1−4x+x² at m=4, which vanishes.

## A lower bound and where the golden ratio enters

Take x quadratic with primitive irreducible integer polynomial A x²+B x−C, A,C>0. After reciprocal choice its other root is x′=−u² with 0<u<1. Then

    A^K Q(x) Q(x′)

is a nonzero integer. For example, pair off terms in the product of the two polynomials. Each symmetric monomial pair uses powers of xx′ times a power sum x^l+x′^l. Its denominator divides A to the larger of the two exponents, by the order-two recurrence.

The singular values of U(iu) are exp((m−2j)b), 0≤j≤m. Indeed iG is Hermitian and on the two spinors has eigenvalues ±1. Diagonalize there and take symmetric powers using the induced tensor norm. On the kth exterior power the largest singular value is the product of the largest k, namely exp(K b). Every minor of that size is an entry of this exterior power. The polynomial identity for d continues at imaginary argument using the **square**, with absolute value taken afterwards. Thus

    |Q(x′)| ≤ (1−u²)^K exp(2K b) = (1+u)^{2K},
    d ≥ F^{−K},     F=A(1+x)(1+u)².

As a submatrix of a unitary has singular values at most one, its smallest singular value is at least √d. Its inverse norm is therefore at most F^{K/2}. These are crude bounds. The determinant itself need not approximate the smallest singular value.

We predict **the smallest F** in this class of quadratic irrationals occurs uniquely at x=(1+√5)/2 after the reciprocal choice. Indeed x=C/(A u²), so

    F = A+C + 2A u + 2C/u + A u² + C/u² ≥ A+C+6√(AC).

Unless A=C=1 this exceeds 11, whereas the golden ratio gives F<9. When A=C=1, u=1/√x and x−1/x=−B is a positive integer. Here F=z(z+2) with z=√x+1/√x strictly increasing for x>1. Its minimum occurs at −B=1. Thus the ratio optimizes **this proof bound**. The physical tilt is twice arctan of its square root. This is unrelated to setting the azimuth to the usual golden angle.

## How much can an exact list change under small errors?

Use total variation distance for probabilities, half the sum of absolute differences, and trace distance for rays, √(1−|⟨v,w⟩|²). Compare finite candidate sets by Hausdorff distance, taking the worst distance from a point of either set to the other set.

At any safe tilt there are two data lists leading to Hausdorff distance one, with identical first readings and second readings at distance

    2a√(1−a²) ≤ 2^{1−m/2},       a=min(sin(θ/2),cos(θ/2))^m.

Pick an extreme row i=0 or m with U_{i0}=a. Let e_j now denote orthonormal vectors, and set

    w=(U†e_i−a e₀)/√(1−a²),     v_±=(e₀±w)/√2.

These are orthogonal rays with the same first probabilities. For plus, the amplitude at row i reaches the triangle bound given the first probabilities. All row entries are nonzero. Equality forces all component phases up to a common one, so the plus list is a singleton. The minus list contains an orthogonal ray. For the second distribution the difference at row i is 2a√(1−a²), and every other difference is −2a|U_{j0}|²/√(1−a²). This proves the distance. A final adaptive test can still distinguish the states.

## Conditioning of the last coherent test

The last test in 272 needs only the highest outcome on the chosen third axis. Consider the largest probability gap achievable for one pair. This differs from separating a whole list at one axis.

For the orthogonal pair (e₀±i e_m)/√2, the first two distributions agree for any real meridian tilt. The highest-outcome formula in 272 gives absolute gap

    2 |Im(z^m)|/(1+|z|²)^m ≤ 2^{1−m}.

Equality occurs for z=exp(iπ/(2m)). At the same equatorial axis the full third distributions have disjoint supports. In the symmetric tensor basis the two spinor rows can be taken as (1,z)/√2 and (1,−z)/√2. An outcome with j choices of the second row gives probability

    binom(m,j) |1±i (−1)^j z^m|² / 2^{m+1}.

So only one parity survives for each sign. This example exposes the cost of restricting attention to a single probability.

Conversely for any orthogonal pair there is some axis with highest-outcome probability gap at least

    √(2 / ((2m+1) binom(2m,m))).

Use normalized area measure and let P_a be the projector onto the highest outcome along unit direction a. On matrices take the Hilbert-Schmidt inner product and set T(H)(a)=tr(P_a H). The kernel of TT† is

    tr(P_a P_b)=((1+a·b)/2)^m.

Indeed in coordinates with a as pole the spinor overlap squared is cos²(θ/2), where θ is their separation. Tensor powers multiply the overlap. By [spherical harmonic orthogonality and addition](https://dlmf.nist.gov/14.30#E9), degree l has eigenvalue

    λ_l = (1/2) ∫_{−1}^1 ((1+t)/2)^m P_l(t) dt
        = (m!)² / ((m−l)! (m+l+1)!),        0≤l≤m.

Here P_l(t) is the Legendre polynomial. The integral follows by inserting [Rodrigues' formula](https://dlmf.nist.gov/18.5#E5), integrating l times by parts and using the integral of v^m(1−v)^l on [0,1], equal to m!l!/(m+l+1)! by parts. The dimensions sum to (m+1)², the full matrix dimension. Thus T†T has the same positive spectrum, smallest λ_m. On the difference of orthogonal projectors of rank one the squared matrix norm is two. The largest squared gap is at least its average, at least 2λ_m. As 4^m/(2m+1)≤binom(2m,m)≤4^m, the pairwise worst-case scale is exponential up to polynomial factors.

## Tests and rejection

The failed t=1/2 forecast through m=6 and the simple examples in 272 guided the rational test. The other angles and the higher degrees have no scoring pilot. Use two standard-library implementations with no inputs.

1. Enumerate all squared minors through m=8 with 1≤k≤floor(n/2). Orthogonality gives the same sizes on complementary masks by the inverse minor identity. One calculation can expand the determinants of B and remove the common factors. Another can use

       (1+t²)P′ = G_k P + K t P,

   for the reduced monomial minors P by differentiating the exterior rotation. Require Q integer of degree at most K, the edge formulas and the stated leading parity. Compare zeros and exact minima at each (m,k) for the following x.

   | x | Purpose |
   |---|---|
   | (1+√5)/2 | Best proven F |
   | 1+√2 | Another quadratic unit |
   | 1/√2 | A different leading coefficient A |
   | 8/5 | Rational close to the first value |
   | 1/4 | Both 272 misses and two new degrees |
   | 1 | Perpendicular axes |
   | 2−√3 | Predicted irrational failure |
   | 3−2√2 | Physical angle 45° outside the proof class |

   Save one attaining mask pair and exact squared minimum in `minors.csv`. Compare algebraic numbers exactly. Test the lower bound for all three certified angles by the integer norm and the bound on the conjugate, or by direct inequality. At x=1/4 predict a zero at all m≥5, including when single entries are nonzero. At x=1 predict a zero for every m≥2 and at x=2−√3 at m=4. Predict that 8/5 survives through m=8. At 45° record the counts without forecasting.
2. For positive coprime p,q with p+q≤13 take m=p+q,…,p+q+3. Check every explicit witness R′,J by exact determinants at t²=p/q, including p=8,q=5. Also check the single-entry prediction at equality. These checks cover larger degrees than the full search.
3. For each m summarize the smallest squared determinant over all sizes. Test the tempting stronger forecast that the golden ratio wins or ties against the other two certified angles for **each** m from 1 through 8. Separately predict at least one strict win by 8/5 over the golden ratio for m from 2 through 8. Save these scores, the rational witnesses and conditioning tests in `controls.csv`. A ranking of determinants does not rank measurement protocols.
4. At m=1,…,8 verify the two-list distances and singleton argument ingredients at the three certified tilts. Check the last coherent probability gap and full parity split at z^m=i. Verify all λ_l through m=16 by exact polynomial integration and the trace normalization Σ_l(2l+1)λ_l=1, since the kernel equals one on the diagonal and the area measure has total mass one.

Retain misses. An incorrect normalized determinant, conjugate bound or integer witness withdraws its dependent claims. An ordering miss leaves the proof bound to be assessed separately. A wrong kernel normalization or list distance affects its own conditioning result. These statements give no uniform finite-shot guarantee, angle-error threshold or practical prescription for all spin states.
