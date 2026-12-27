# 273 · A first list that defeats every second axis

**Two settings cannot guarantee the size of the winding if the first is the target normal.** For example, suppose the first angular probabilities, from +2 down to −2, are

    (1,4,6,4,4)/19.

Choose the next axis however you like using this list. There are still two normalized pure d orbitals with exactly the same probabilities on both axes. Neither vanishes on the specified great circle. One winds −2 times, the other zero. The pair may depend on your choice. This is a statement about exact identification with certainty. There is no finite shot guarantee or bound on randomized success.

The argument below also gives an open cone of obstructed first axes around the target. Its width is unknown. It leaves open the general case of two settings starting farther away. [272](../272-adaptive/) gives an exact three-setting procedure with an adaptive last choice.

## What forced the ambiguity

Keep the first five lengths fixed. The four relative phases trace out a torus. Color the phase points according to the winding. The two colors are open sets separated by a boundary of zero volume. The second axis maps these points to four independent probabilities, up to known positive scale factors.

In the [proof](PLAN.md), each small piece of the phase torus contributes a **signed** volume to the space of observations. Orientation gives the sign. With all colors included these volumes cancel over any measurable part of that space. The reason is periodicity, first applied to polynomial weights and then to the induced measure. If the two colors were distinguishable, each color would cancel separately. A single nonzero weighted volume of one color proves overlap.

The probes reduce to polynomial coefficients in t, the tangent of half the axis separation. Reversing the second axis only reverses outcome labels, so 0≤t≤1 suffices. At t=0 both lists are the same anyway.

## Which tests failed

Let u=t² and z=u+1/u for t>0. The unweighted polynomial for the example is

    442368 t⁴(1+u)⁶ u³ (z³−13z²+50z−58).

Its signs at t=1/4, 1/3, 1/2, 2/3, 3/4, 1 were +,+,−,+,+,−. There are exactly three roots in (0,1) because z decreases strictly there and the residual is cubic. These are blind angles for this particular integral.

**The physical first-moment weight gave zero at every angle.** The two recorded misses are `pair_shape` and `pair_root`. Adding this weight leaves all three blind angles. The exploratory pilot had used inconsistent coordinate normalizations, changing the cancellations. Both implementations recorded `pilot_changed=1` because zero and a nonzero polynomial have different normalized forms. The plan also used the stricter phrase “not proportional”. Zero is zero times the pilot, so that wording is a further miss.

The four extra weights selected before scoring were the individual second readings with phase-independent terms removed. Across all six tests the monic common divisor is

    t⁴(1+t²)⁶.

It has no positive real root. The argument in the plan consequently proves ambiguity for this example and for all eligible positive lists outside at most finitely many exceptional hyperplanes.

## After scoring · why the mean failed

For positive amplitudes a_j in the notation of the plan, put

    D = a₀ a₁² a₂² a₃² a₄.

Divide each coefficient by D. The unweighted coefficient is independent of a. Every singly weighted coefficient is linear in the five a_j² by the edge count in the plan. Reversing all indices sends M_{ij} to (−1)^{i−j} M_{ij}. Replacing θ_j by θ_j+jπ absorbs the input signs. The output signs disappear on squaring. Both reversals preserve orientation since reversing five coordinates is an even permutation, fixing the common phase direction on the input and the total probability on the output. The frequency γ stays unchanged modulo 2π. The mean weight g and the difference F₀−F₄ each change sign. Their coefficients divided by D must therefore be linear combinations of a₀²−a₄² and a₁²−a₃².

Here is a post-score check by splitting the same tree expansion into its amplitude factors. Divide the g coefficient by an additional

    110592 t⁵ (1+u)⁶ (1−u).

The division denotes polynomial factorization, also giving the endpoint values by multiplication. Columns give the contribution of each adjacent pair in g. For each tree and orientation in the plan, form the difference between the desired frequency and the tree imbalance. Retain ±(e_j−e_{j+1}) in column j. Multiply the determinant term calculated with all a=1 by (4−j)c_j. Add this edge to the degree count and use the row of the unique vertex with two extra powers beyond D.

| Row | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| a₀² | −4u+13u²−4u³ | 4u−12u²+4u³ | −u² | 0 |
| a₁² | 0 | 24−168u+352u²−168u³+24u⁴ | −24u+80u²−24u³ | 0 |
| a₂² | 0 | 108u−288u²+108u³ | −108u+288u²−108u³ | 0 |

The last two rows follow by reversing the first two and negating the entries, with column order reversed. Summing gives

    p_g/D = 2654208 t⁵ (1+u)⁶ (1−u)(u²−4u+1)² (a₁²−a₃²).

In particular the imbalance of the outside pair cancels exactly. The inside pair had equal lengths in our example. When a₁≠a₃, the only possible new blind values are z=2,4. The unweighted cubic equals −2 at both.

### After scoring · removing the remaining exceptions

When a₁=a₃, use F₀−F₄ with its constant term removed. Recover the centered F₄ from the fixed normalization. Thus its difference from F₀, in the order F₀−F₄, uses

    2F₀ + F₁/4 + F₂/6 + F₃/4

after centering. Its coefficient divided by D is proportional to a₀²−a₄² by reversal in this case. Substitute the four saved polynomials from the example where D=2 and a₀²−a₄²=−3. Factoring the result gives, for all a₁=a₃,

    p_difference/D = 221184 u⁶ (1+u)⁷ (1−u)(z²+4z−8)(a₀²−a₄²).

The quadratic is positive for z≥2. The root at t=1 is covered by the unit weight. The two odd weights therefore remove every interior exception to the planned argument.

For **every strictly positive first list**, a second axis cannot guarantee an answer if the first list alone admits both magnitudes. By the ellipse criterion in [270](../270-dipole/), that condition is exactly

    P₂ ≠ P₋₂,     |√P₂−√P₋₂| < √(2P₀/3) < √P₂+√P₋₂.

Outside the condition all regular answers agree already. This extension does not treat vanishing first probabilities.

## After scoring · moving the first axis

This separate extension uses only the six original tests on the example. Work in the frame of the first axis and allow the target normal r to lie near that axis, at any azimuth. The second axis still defines the meridian. Color by the strict signs of the ellipse discriminant on the target circle, using the rotated wave as in [254](../254-octupole/) and [270](../270-dipole/). Positive gives two turns in magnitude, negative gives zero. These signs persist at some phase points of each color for all nearby r. The zero set remains null because the discriminant is a nonzero trigonometric polynomial in the four phases. This follows by fixing one variable at a time and using the finite root count and Fubini.

Each phase derivative of F has a factor t since the readings are phase-independent at t=0. Thus det(DF)/t⁴ extends polynomially through zero and is uniformly bounded. Use this normalized determinant in the six signed integrals over the positive color. With the original target, the sum of absolute values has a positive minimum on [0,1]. At 0 the coefficient of t⁴ in the unweighted polynomial is 442368. Elsewhere use the common divisor. The weights remain bounded as functions of phase and t. The indicators of the positive color converge in measure as r approaches the first axis, uniformly in azimuth, because the discriminants converge uniformly and the original boundary is null. The normalized integrals therefore change uniformly little.

For every sufficiently close target, at every 0<t≤1, some weighted integral remains nonzero. The division by t⁴ is valid here. Recovering g from the two lists also uses division by the nonzero sine of their separation. No such divisions are needed at t=0, where the lists simply repeat and both colors occur. This proves a qualitative obstruction on an open cone, with no claim about stability at finite precision.

## Reproduction

Use `python -B check.py --details` in this directory. [polynomials.csv](polynomials.csv) stores ascending powers starting at the constant term and [controls.csv](controls.csv) keeps the recorded outcomes. The driver sums oriented trees. The checker expands by ordered Fourier rows and interpolates at 41 integers. The amplitude split table and open-cone argument above are post-score deductions outside the frozen checks.
