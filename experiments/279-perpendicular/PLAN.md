# 279 · Starting perpendicular to the target normal

Use the pure d orbital, target great circle and adaptive full angular distributions of [278](../278-oblique/). Promise no zero on the target. Now the first axis is perpendicular to the target normal. For **all sufficiently small positive ε** try the following first list proportional to

    (ε²,25ε²/16,1,25ε²/16,ε²)

in descending order of m. Predict that no second axis can guarantee the magnitude of the turn. At every choice, even one made after seeing this list, two regular states give identical readings and different |W|, zero and two. The states can depend on the choice.

Together with [273](../273-twoaxes/) and [278](../278-oblique/) this would rule out any deterministic two-axis adaptive rule for always deciding |W| in this model. [272](../272-adaptive/) would give the matching upper bound of three. These claims concern exact labelled distributions on identical copies. There is no numerical bound here on ε, noise tolerance or probability of successful guesses.

## The near-real limit

Take the first axis z and use the [270 basis](../270-dipole/PLAN.md#coordinates-and-the-ellipse) with coefficients

    (ε u, ε v, 1, ε w, ε z₄),
    |u|=|z₄|=1,     |v|=|w|=b=5/4.

Divide by the norm when measuring. Set

    R=u+z₄,    U=u−z₄,    S=v+w,    V=v−w.

Take the target normal first to be x or y. At ε=0 the real field on the circle has two simple zeros per projective turn, Y=±√2 Z or X=±√2 Z in spatial coordinates (X,Y,Z). The imaginary perturbations divided by ε at Z=1 are

    x normal     −2 Im R ∓2√2 Re S,
    y normal      2 Im R ∓2√2 Im V.

With strict inequalities, |W|=2 for small ε exactly in the following cases,

    x normal     |Im R|<√2 |Re S|,
    y normal     |Im R|<√2 |Im V|.                                   (1)

The reverse strict inequalities give zero. Each simple real zero persists for the real part, with the displayed leading imaginary sign. The derivatives of the real part along the path have opposite signs at the two roots. Counting intersections with the positive imaginary ray gives one signed crossing per projective turn exactly for opposite imaginary signs. If both are positive the crossings cancel. Away from the roots the real part stays nonzero. Strict comparisons persist also for convergent sequences of weak coefficients.

## Most second azimuths

Put the target normal at x. As in 278 the first data and any second data at azimuth α are invariant on a rotated real template under ψ↦2α−ψ. Use

    (u,v,w,z₄)=(exp(−2iψ), b exp(−iψ), b exp(iψ), −exp(2iψ)).

Let H be the indicator of two turns in magnitude. It is even by conjugating the coefficients and reflecting Y. By (1) its pointwise limit except at a finite set is the indicator of

    |sin ψ| < b/√2.

Indeed |Im R|=2|sin(2ψ)| and |Re S|=2b |cos ψ|. Since 0<b/√2<1 this indicator has nonzero second Fourier coefficient. The same holds for sufficiently small ε by dominated convergence. The nodal parameter set is null at every such ε. The ellipse discriminant of 270 is a trigonometric polynomial in ψ and is nonzero somewhere by the strict-sign examples. Any zero on the path requires this discriminant to vanish. Thus, if the pair under ψ↦2α−ψ never gives strictly different regular answers, H has period 2α almost everywhere. Its second coefficient forces α to be a multiple of π/2.

We can now take the second axis in a real meridian with tilt 0≤τ≤π/2 and the target normal either x or y by rotating around z and reversing axis labels where necessary. At τ=0 the second data repeat the first. Both answers already occur on the template or its rotated version.

## From limiting maps to exact equalities

Suppose a sequence ε→0 admits successful meridian tilts τ>0. Pass to a subsequence with τ converging and one fixed target normal x or y. The real orthonormal rotation O of 278 gives the second readings before dividing by the common norm squared,

    |a_i+ε B_i|²,     a_i=O_{i2},     B_i=Σ_{j≠2} O_{ij} c_j,
    (c₀,c₁,c₃,c₄)=(u,v,w,z₄).

Drop one reading using the known sum and apply invertible affine changes to the remaining four, allowed to depend on ε and τ. In each case below the maps converge with their first phase derivatives to a specified limiting map. Produce two quadruples A,D with equal limiting readings and strict opposite answers in (1). We require the derivative in the four phases at **D only** to be invertible.

Fix A and solve near D for readings equal to those of A. In a phase chart subtract the difference of the two finite reading vectors multiplied by the inverse limiting derivative at D. The resulting maps on a small ball about D have derivative norm below 1/2 and move its center by an amount tending to zero. Hence they map the ball into itself and have fixed points tending to D by contraction. These are exact matches, contradicting the successful sequence by (1). The same reasoning allows small perturbations of A first at the level of the limiting map.

The entries of the middle column are

    (q sin²τ/2, −q sin τ cos τ, (3 cos²τ−1)/2,
     q sin τ cos τ, q sin²τ/2),         q=√6/2.

Where |a_i|/ε→∞ subtract a_i² and divide by 2a_i ε to obtain Re B_i in the limit. If this works for every row, drop a row whose limiting a_i is nonzero. The remaining real linear combinations are invertible coordinates on

    Re u, Re v, Re w, Re z₄.                                           (2)

Indeed the missed row is recovered by orthogonality to the limiting middle column. With some rows at finite ratio a_i/ε keep them and instead divide those squared readings by ε². The other rows still determine the projection of the real inputs onto the span of the regular rows, by the same orthogonality. Near zero tilt use a separate scaling below. All these limits hold in C¹ by the finite expansions.

## The interior singular tilt

At cos τ→1/√3 only row 2 can have bounded a_i/ε. Pass to an extended limit

    d=lim √6 a₂/ε.

If |d|=∞ use (2). Otherwise its reading multiplied by 6 after scaling tends to

    |d+R+√2 V|².                                                       (3)

Indeed the limiting row 2 on the weak columns is (1,√2,−√2,1)/√6. The other three independent readings give (2) modulo addition of a real multiple of (1,√2,−√2,1).

Put h=1/√2, k=h/2, p=√17/4 and f=√23/4. Let σ be the sign of d, taking +1 at zero. Test

    A     (u,v,w,z₄)=(i, σ p+i h, −σ f+i k, −i),
    D     (u,v,w,z₄)=(i, σ p−i h, −σ f+i k,  i).

The lengths fit and all four real parts agree. For both, Im(R+√2 V)=1/2, so (3) agrees too. Both tests in (1) give two at A and zero at D because 0<f−p<1, 0<h−k and √2(h+k)=3/2<2.

The derivative of (2) at D is invertible since every imaginary part is nonzero. Along the one missed direction in real coordinates, Im R has zero derivative and Im V has derivative √2 σ(p/h+f/k). The derivative of (3) has sign σ, as the real part d+√2 σ(p+f) has that sign and changes at rate 6. Hence the four limiting readings have full rank. This pair also covers the ordinary real-part map (2), with σ=1.

## Near repetition

Now τ→0. Pass to d=lim qτ/(2ε) in [0,∞]. For finite d the limiting coordinates are

    Re v,   Re w,   Re(u conj(d−v)),   Re(z₄ conj(d+w)).                (4)

To see this, omit row 2. Remove every phase-independent diagonal term in each squared reading. Rows 1 and 3 divided by −2q τε and 2q τε give the first two values, with errors O(ε+τ). Rows 0 and 4 use

    O₀₁=−τ+O(τ²),     O₄₃=τ+O(τ²),     a₀=a₄=q τ²/2+O(τ⁴).

After dividing by 2τε² the remaining readings give the last two values with d replaced by qτ/(2ε) and errors O(τ+τ²/ε). Indeed cross terms of weaker columns are bounded by O(τ²ε²), and center terms with nonleading columns by O(τ³ε). The same estimates hold for phase derivatives. When d=∞ divide the last two instead by qτ²ε to get Re u and Re z₄ in the limit. Thus (2) applies even when τ²/ε stays small.

Use the pair

    A     (i, −p+i h, f+i k, −i),
    D     (i, −p+i h, f+i k, i (d+w)/conj(d+w)).

The last entry is reflected about the line of d+w. The readings (4) agree. At D, Im R>1 since d+f>k. Both right sides of (1) are strictly between zero and one. The first two real parts in (4) have nonzero angular derivatives. After they are fixed, the two remaining phase derivatives have magnitudes d+p and d+f. This gives an invertible derivative at D.

## Near a right angle

For τ→π/2 pass to d=lim 2q sin τ cos τ/ε. If infinite use (2). Otherwise the rows 1 and 3 on the weak columns tend to (1,−1,1,−1)/2 and (1,1,−1,−1)/2 respectively. Using their scaled squared sum and difference and removing known constants gives four coordinates

    Re R,   Re S,   |U|²+|V|²+2d Re V,   Re(U conj(V+d)).             (5)

The pair here needs a small extra step. Put B=2b=5/2, L=1/4. Recall that a pair of weak amplitudes has its prescribed equal lengths iff its sum and difference are orthogonal as real vectors and their squared lengths add to the squared diameter. First use these values at A,

    R=0,   U=2i,   S=L+i√(B²−L²),    V=0.

At D use

    R=2i,   U=0,   S=L+i√(B²−T−L²),
    V=√T (Im S−i L)/√(B²−T),      0<T≤4.

Write X=Re V. Choose T by

    T+2d X=4,     X²=T (1−L²/(B²−T)).

This has one solution by continuity and strict increase. The derivative of X² is 1−L² B²/(B²−T)²>0 on [0,4]. Equation (5) gives (0,L,4,0) on both quadruples. The strict comparisons at D give zero for both targets since 2L²<4 and 2 T L²/(B²−T)<4.

At D use local coordinates Re R, Re U, Re S, T. The outside entries are both i, so their real derivatives are independent. For the inside entries the displayed parametrization with L replaced by Re S is a smooth local inverse since T>0 and Im S>0. After fixing the first two readings of (5), the third has positive T derivative and zero Re U derivative. The fourth has zero T derivative and Re U derivative X+d>0 since the infinitesimal change of U is real. Thus the full derivative is invertible.

At A the x test is strict, but the y test is exactly tied. **Do not claim a turn for that tie.** For the y case take S,V in the formulas for D with a new, arbitrarily small positive T instead, keeping R=0, U=2i. Then Im V≠0, giving strict |W|=2 at A in (1). By local invertibility at the old D a nearby D exactly matches the new A in the limiting map and still has strict |W|=0 and an invertible derivative. The finite-ε argument applies to this adjusted pair. The adjustment can depend on the limiting d because the contradiction only needs one subsequence.

## Why this covers all scales

At an interior regular angle every entry of the middle column is nonzero. Each singular limit above includes both finite and infinite ratios along a subsequence. No uniform inverse bound as d ranges over the whole real line is assumed. If arbitrarily small ε admitted some successful choice including one varying with ε, the limiting argument would apply to a subsequence of those very choices. Together with the second Fourier coefficient ruling out other azimuths this gives the claimed quantifier.

## Checks and rejection

No numerical pilot. The near-real launch makes both zeros and the generic linear measurement response simple. Equal outside lengths allow changes of Im R invisible to real-part readings. The inside length 5/4 was chosen to be above 1 for the right-angle construction and below √2 for the azimuth test.

Use two standard-library implementations, no inputs. Write `limits.csv` and `controls.csv`. Use exact rational or radical algebra for equalities. For strict inequalities exact comparisons or outward enclosures with at least 60 bits after the binary point suffice.

1. Check the central-column formulas and all singular rows by direct rotation. Check the small-angle orders used in (4) and the signs in (1) from the physical basis. Verify the limiting indicator has nonzero second but zero first harmonic. Check the limiting strict orientations at ψ=0 and ψ=arccos(1/3), and the equality at ψ=π/2 as a negative control for the strict test.
2. At d=−16,−1,−1/8,0,1/8,1,16 check the interior construction, including ordinary (2). At d=0,1/8,1,16 check (4). Verify lengths, equal limiting data, strict opposite comparisons for both targets and a nonsingular derivative at D. Test rejection of flipping the last entry at A without reflection in (4). The last reading must change since k≠0.
3. For (5) use T=4,3,1,1/4,1/64 and d=(4−T)/(2X). Check lengths, equal limiting data and invertibility at D. Verify the strict x conclusions and the strict y result at D. Confirm y ties at the initial A. Use T=1/64 for the **A-only** perturbation as a check of the strict y sign. Predict this breaks equality to the unchanged D. The local inverse gives matching for sufficiently small adjustments without asserting this particular size works. Verify monotonicity and margins for the entire T interval by checking the stated elementary bounds.
4. Retain misses. Failure of a scaling limit, pairing, strict sign, derivative or the uniform subsequence argument withdraws the corresponding all-angle conclusion. The tests concern the limiting maps. They do not by themselves prove equality for any given nonzero ε.
