# 273 · Can the target axis followed by one chosen axis decide a turn?

Take a normalized pure d orbital, a fixed target great circle and a promise that the wave never vanishes on it. The first measurement gives the entire exact angular momentum distribution along **the target normal**. The second gives the same type of data on an axis of our choice after seeing the first list.

Predict that no such choice can guarantee even the magnitude of the winding. In descending order m=2,1,0,−1,−2 try the first distribution

    (1,4,6,4,4)/19.

For every second axis we predict that there are two compatible states with this first distribution and identical second probabilities, with windings −2 and 0. We also predict an open set of first lists with this obstruction. This is a constraint on the first setting. It leaves open adaptive schemes **starting away from the target**. Three settings suffice by the argument of [272](../272-adaptive/) if verified, since its two initial settings may start at the target. Here we use only its elementary rotation formulas.

## Parameters and the split

Use the basis of [270](../270-dipole/PLAN.md#coordinates-and-the-ellipse) matching the order and raising signs of 272. Write c_j=binom(4,j), a=(1,1,1,1,2), Z=Σ c_j a_j²=19. The unit coefficients in the orthonormal basis are

    √c_j a_j exp(iθ_j)/√Z,      θ₄=0.

Vary θ=(θ₀,θ₁,θ₂,θ₃) over the four-dimensional phase torus. The overall phase and azimuth of the transverse frame do not change our criterion. By the ellipse test in 270, with no mean-vector restriction needed for this step, the sign deciding the turns is that of

    9 − 4 (5 − 4 cos γ),       γ=θ₀+θ₄−2θ₂.

Indeed the outside amplitudes before dividing by √Z have lengths 1 and 2 and the central trace term has length √(2/3)√6=2. Let U be the set where cos γ>11/16 and V the set where cos γ<11/16. Both are open and nonempty. U gives W=−2 and V gives W=0. The boundary consists of nodes and has zero phase volume.

Parallel axes already give the same list, and reversing an axis just reverses the labels. Otherwise choose transverse coordinates so the second list uses a real rotation with half-angle parameter t, 0<t≤1. In the monomial basis the rotation polynomial of 272 has columns

    Σ_i M_{ij}(t) x^{4−i} y^i = (x+t y)^{4−j}(y−t x)^j.

The input monomial coefficients apart from 1/√Z are **b_j=c_j a_j** times their phases. Each orthonormal basis vector is √c_j times the corresponding monomial. Use the following real map F=(F₀,F₁,F₂,F₃) on the torus,

    F_i = |Σ_j M_{ij} b_j exp(iθ_j)|².

Each reported probability for i<4 is F_i divided by c_i Z(1+t²)⁴. The last probability follows by subtraction. For any fixed first list and t, the second data also determine

    g = Σ_{j=0}³ (4−j)c_j a_j a_{j+1}
                      [exp(i(θ_j−θ_{j+1}))+exp(−i(θ_j−θ_{j+1}))].

Indeed g/(2Z)=⟨L_x⟩ since the raising entries are √((4−j)(j+1)). The second mean and the known first mean determine this component in the common meridian. Concretely the displayed M uses x↦x+t y, y↦y−t x on the spinors, so the rotated measurement of L_z has expectation [(1−t²)⟨L_z⟩−2t⟨L_x⟩]/(1+t²). Thus g is affine in the four F_i.

## Why a nonzero integral forces a pair

For any polynomial p on four variables the signed integral

    ∫ p(F) det(DF) dθ

on the full torus vanishes. Take a polynomial primitive in the first variable. The integrand times the volume form is the exterior derivative of that primitive composed with F times dF₁∧dF₂∧dF₃. Its integral vanishes by periodicity. Equivalently expand the determinant and integrate by parts.

Therefore the finite signed measure det(DF) dθ sent to the data space is zero. Indeed it has compact support and polynomials approximate every continuous function on a box containing it. The images F(U) and F(V) are measurable as countable unions of compact sets. If they were disjoint, the indicator of F(U) composed with F would equal the indicator of U except possibly on the null boundary. Thus each integral

    ∫_U h(F) det(DF) dθ

would vanish too for bounded h on the support. Finding one nonzero integral proves the ambiguous pair. This argument requires no regularity of the strategy which chose t. It gives existence, without a bound on the distance to a nodal circle.

## Only one frequency matters

Take h=1 or g above. Also try the four auxiliary weights F_i minus their constant Fourier term in θ. Write p_h(t) for the Fourier coefficient of h det(DF) with exponent vector (1,0,−2,0), the coefficient of exp(iγ). Let the omitted fifth coordinate balance the sum, giving (1,0,−2,0,1).

Each nonconstant term from F_i gives a directed edge j→l carrying exponent θ_j−θ_l and weight b_j b_l M_{ij} M_{il}. Differentiating multiplies by i times the incidence row e_j−e_l with coordinate 4 omitted. For the derivative matrix, the determinant expansion is a sum over sets of four undirected edges with an orientation on each. A cycle makes the incidence rows dependent. Thus only spanning trees contribute. For fixed orientation the contribution is

    det[ b_j b_l M_{ij} M_{il} ] × det[ (e_j−e_l)_{0:4} ],

where the first matrix uses rows i=0,1,2,3 and one column per directed edge. The second uses the edges in the same order as rows and keeps the first four coordinates. The product of the four factors i is one. Each nonconstant weight h adds one more edge, with both orientations, using the coefficients above. A second implementation can expand directly by rows and ordered edges.

Averaging over all other phases retains only multiples of γ, since a determinant-one integer change of variables uses γ in place of θ₀. The constant term is zero as proved above. To contribute to kγ, k≠0, the total degree of vertices 0,2,4 is at least 4|k| by their required imbalances. Vertices 1,3 must each have even degree at least two because the tree is connected. The total degree is at most ten, forcing |k|=1. The coefficients for ±γ are equal and real by edge reversal. With normalized torus measure the integral over U is therefore

    p_h(t) (2/π) sin(arccos(11/16)).

All we need is some p_h(t)≠0 for every 0<t≤1. The ordinary degree is at most 32 for the first two polynomials, 40 for the others. Use exact rational polynomial arithmetic.

### A larger set of first lists

For positive a_j the amplitude product in any term at γ contains

    a₀ a₁² a₂² a₃² a₄.

For the unweighted coefficient this is the entire amplitude dependence, since the total vertex degree is eight. The tree must be a path between the outside indices, with each other vertex visited once. For each weighted polynomial the extra two powers fall on the same vertex by degree parity, giving a linear combination of the five a_j² after dividing by the displayed factor.

Consequently a nonzero unweighted polynomial has only finitely many candidate blind angles, independent of a. At each such angle, if one weighted polynomial is nonzero at our example then it can vanish only on a proper linear hyperplane of the five squared amplitudes. In normalized probability coordinates the union of exceptional hyperplanes cuts out a set of measure zero in the simplex, possibly empty. This proves the same ambiguity for all strictly positive lists outside those hyperplanes whenever the first list itself admits both answers. The latter condition is

    |√P₂−√P₋₂| < √(2P₀/3) < √P₂+√P₋₂,       P₂≠P₋₂.

In this region the threshold value of cos γ lies strictly between −1 and 1, so its sine factor above stays nonzero. This deduction gives no converse on the exceptional hyperplanes.

## Prior pilot and a normalization error

The choice of determinant test, first distribution and harmonic weighting was exploratory. With t=1/4,1/3,1/2,2/3,3/4,1 the unweighted path sum was nonzero each time but changed sign repeatedly. That suggested a second test using the first moment. A short integer pilot for the two tree sums interpolated at t=0 through 32 and found monic common divisor t⁴(1+t²)⁶.

**That weighted pilot used inconsistent normalizations.** It used a_j in place of b_j in the determinant while keeping the physical weights (4−j)c_j a_j a_{j+1} in g. This leaves the first polynomial proportional to the correct one, but can change the second. The correction here was identified from the basis norms in 272 before the plan was frozen. No corrected polynomial has been evaluated yet. Keep that faulty calculation as an explicit control. The four additional weighted tests were selected as alternatives in case the corrected pair shares a blind angle.

## Tests and rejection

Use independent exact implementations with no inputs. Save polynomial coefficients and common divisors in `polynomials.csv` and margins or Boolean tests in `controls.csv`.

1. Verify the spin metric Mᵀ diag(1/c_i) M=(1+t²)⁴ diag(1/c_i) and the measured first moment identity above, including all off-diagonal entries. Check exact normalization and strict ellipse signs at cos γ=1,−1. Test that the faulty pilot weights would fail the physical moment identity if used with its incorrect determinant coordinates. Reproduce the pilot common divisor. Predict the corrected g-weighted polynomial is **not** proportional to the faulty one.
2. Verify all six physical polynomials, the zero constant and zero second harmonic of the integrand and the symmetry under edge reversal. Use the spanning tree rule and an independent Fourier determinant expansion. The latter may interpolate at 41 distinct integers since each entry M_{ij} has degree at most four. Verify the amplitude factorization on contributing terms.

3. Predict at least two distinct roots of the unweighted polynomial inside (0,1) by its signs at the six pilot points. Its failure there alone leaves an opening for the weighted test. Predict that the corrected first pair still gives monic common divisor t⁴(1+t²)⁶. Independently test if their common divisor has any root in (0,1]. Also test the common divisor across all six physical polynomials. Use rational Euclidean division, removing zero powers of t before any root count. Check 1 explicitly and use sign variations from the Sturm sequence for interior roots after removal of repeated factors and endpoint roots. Predict no common root in (0,1] for either test.
4. Retain misses. A changed divisor alone can leave the root exclusion intact. A common physical root for all tests leaves the adaptive lower bound unproved by this method. Failure of the normalization, ellipse, integral argument or Fourier identity withdraws the corresponding claim. Nonvanishing at every angle is sufficient, with no necessity claimed. We give no noise guarantee, finite shot bound or randomized success rate.
