# 274 · Prime length, finite lists and hidden turns

Put n≥2 complex numbers x_j on a ring. Suppose we know every
labelled intensity in two bases,

    |x_j|²,       |X_k|²,       X_k=Σ_j x_j exp(−2πi jk/n)/√n.

Allow an overall phase. One can normalize the total intensity to
one. Call the compatible set of states a *fiber*. In the winding
test require all site and Fourier intensities strictly positive.
Join consecutive x_j by straight segments including the last to
the first. Call this polygon regular when the trace avoids zero.
The integer W counts its turns around zero in increasing j order.
Equivalently add the principal successive phase changes, each
strictly between −π and π, and divide by 2π. Positive site
intensities alone do not prevent an edge from passing through zero.

## Predictions

* Every fiber is finite precisely at prime length. The same
  classification holds if all 2n readings must be strictly positive.
* For **every n≥3**, even at prime length, some positive data
  permit two regular states with different winding magnitudes.
  At n=2 a regular polygon always retraces its only segment.
* For every composite n≥6 some positive data give a continuous
  family with differing winding magnitudes. There must be singular
  polygons in between. Four is exceptional. Infinite fibers exist
  at four, yet every regular state in any such fiber has W=0.

These are existence and worst-case statements about exact
measurements. The constructions below were derived analytically
before the tests, including the small examples. The idea of using
complementary Fourier supports and the prime finiteness test came
from the product map in Haagerup and the basis question in
[272](../272-adaptive/). There was no scoring pilot.

## Why prime length bounds the list

At p prime, a fiber has at most binom(2p−2,p−1) states. This follows
directly from [Haagerup, Theorems 4.1 and 5.3](https://arxiv.org/pdf/0803.2629#page=14).
The zero input is immediate. Otherwise cycle a site known to have
positive intensity to position zero. This relabels the site data
and leaves Fourier intensities unchanged. Divide by the complex
value there so x₀=1. This removes just one overall phase and the
known modulus. In his map use y=conj x. The products x_j y_j and
X_k Y_{−k} are precisely the two sets of rescaled intensities, up
to Fourier convention. Omit index zero in each set. The proper
holomorphic map on independent complex variables x,y with the
zeroth components fixed has the multiplicity above. Restricting
to the conjugate pairs can give fewer physical states.

The obstruction behind this is also visible from
[Tao's prime support inequality](https://arxiv.org/abs/math/0308286).
Each nonzero vector and its Fourier transform have at least p+1
nonzero entries between them. Thus two nonzero vectors cannot be
disjoint in both bases. Equivalently all Fourier minors are
nonzero, since a singular k by k block gives a nonzero vector on
at most k sites with at most p−k nonzero Fourier entries. See
272 for the general two-basis proof. Nothing here asserts the
upper bound is attained physically.

## A moving family at every composite length except four

Write n=dh with d≥3, h≥2. For 0≤j<h use blocks starting at dj,

    x_{dj}=1,    x_{dj+r}=Z α_j v_r,    1≤r<d,    |Z|=1,
    α=(h−1,−1,…,−1),    v₁=d,    v_{d−1}=i,

and set every remaining v_r=1. All sites are nonzero with fixed
intensities. The anchors at dj supply √n X_k=h for h dividing k.
The h-point sum for α vanishes there, and equals h at every other
frequency. Thus when h does not divide k,

    √n X_k = h Z Σ_{r=1}^{d−1} v_r exp(−2πi kr/n).

The sum has magnitude at least d−(d−2)=2. The anchors fix the common
phase, so every distinct Z gives a different state.

In each block the directions run from the anchor to angle φ=arg(Zα_j),
stay there until the last interior site, turn forward by π/2 and
then return to the next anchor. A regular block contributes one
turn exactly when π/2<φ<π in the principal interval. Otherwise it
contributes zero. With Z in the four successive open quadrants,
predict W equal to 0, 1, 0, h−1. At Z=1,i,−1,−i the expected
numbers of singular edges are h−1, 1, 1, h−1. Thus increasing the
length with d=3 gives unbounded ambiguity in the turn count.

## The exceptional four-site ring

In particular x=(1,Z,1,−Z) gives infinitely many states with the
same strictly positive data. Every regular one retraces its edges.
We must rule out a *different* ambiguity at this length, including
the possibility of isolated states in an infinite fiber.

Set

    E=x₀+x₂,     F=x₀−x₂,     O=x₁+x₃,     G=x₁−x₃.

Use the cycle v=(E,F,G,O). With λ=|E|² the squared moduli are

    x′=(λ, a−λ, b−c+λ, c−λ),
    a=|E|²+|F|²,   b=|O|²+|G|²,   c=|E|²+|O|².

These three sums are fixed by the data. Indeed the Fourier values
times two are E+O, F−iG, E−O, F+iG. The site data give a,b
by the even and odd pairs.
The four real parts l_j of

    z=(conj(E)F, −i conj(F)G, conj(G)O, conj(O)E)

are fixed as well. Each is one quarter of a difference of squares
of the corresponding sums and differences. For the site pairs use
2x_j. In particular l₁=Im(conj(F)G). Yet the product of these
four z_j is purely imaginary, even when a factor vanishes.

### A finite set of possible λ

Introduce formal variables t_j with

    t_j²=x′_j x′_{j+1}−l_j²

using indices modulo four. For each sign vector σ with σ₀=1
form the real-coefficient polynomial

    H_σ = real part of Π_j (l_j+i σ_j t_j),

treating all t_j as real indeterminates in this expansion. The
product of these eight polynomials is even in each t_j. Flipping
any sign merely permutes factors since simultaneous reversal
leaves each real part unchanged. Substitute the prescribed squares
to obtain a polynomial H(λ). Every possible λ is a root. Take
t_j=Im z_j so the all-plus factor vanishes.

This polynomial is monic of degree 32. Each square has leading term
−λ². Only the product of all four t terms in each factor can reach
the top degree, since all l_j are constants. Across eight factors
each t_j has exponent eight and the product of all signs is positive.
Thus no data give a continuum of λ.

### Which fibers are infinite?

At fixed λ, each adjacent pair of nonzero entries in v has at most
two choices of relative phase. If the nonzero entries form a connected
part of the cycle there are at most eight states modulo phase.
The only disconnected possibility is two opposite entries alone.
These have free relative phase. Hence every finite fiber has at
most 256 states, a loose bound, and an infinite fiber contains a
state with E=G=0 or F=O=0. Conversely either support, with both
remaining entries nonzero, gives an infinite fiber.
For a,b>0, infinitude is equivalent to all l_j=0 and c equal to
a or b. These conditions suffice because a,b,c and the four real
parts recover all eight labelled intensities. Set F=O=0 if c=a
and E=G=0 if c=b, filling in magnitudes from a,b.

Consider **any** member of such an infinite fiber. Since all l_j=0
each z_j is purely imaginary. If all entries v were nonzero, the
product of the four z_j would be real and nonzero. This contradicts
its being purely imaginary. At least one entry v must vanish.

* F=0 or G=0 makes opposite sites equal, so the polygon retraces.
* Otherwise F,G are parallel by l₁=0. If E=0 then x₀,x₂ lie on
  the line through zero parallel to F, and x₁,x₃ have the same
  projection onto the perpendicular. The whole polygon lies in a
  closed half-plane through zero. If O=0 exchange the two site pairs.

Any such regular polygon has winding zero, since in the half-plane
its argument can be chosen continuously in a closed interval of
length π. This also covers members whose support in v is connected.

## Finite ambiguity can change the winding

### Three and four sites

At n=3 take P=(−3+4i)/5, Q=(3+4i)/5, L=(24±7i)/25 and

    x=(150, 125 P L², −288 L).

The Fourier values are nonzero by 288>150+125. The oriented edge
phase ratios are P L², Q conj(L), −conj(L). The corresponding
products of site magnitudes are proportional to 125,240,288.
The lag-one autocorrelation Σ conj(x_j)x_{j+1} is the weighted
sum of these ratios. Its difference for the two L values vanishes
since

    125 (48/25) P −240 Q +288 = 0.

The other lags are then fixed, which fixes every Fourier intensity
by expanding its square. For the plus choice all three increments
are strictly between zero and π. For minus the first two are
positive and the last negative. Their sums must be multiples of
2π, giving W=1 and W=0 respectively.

At n=4 take

    x=(1±i, 4+2i, −1±i, −2i).

Only E=±2i changes among E,F,G,O. The intensities are positive and
equal between states. Here l₁≠0, excluding the infinite case.
In the plus case the negative real ray is crossed once from above
to below. In the minus case neither crossing of the real line is
on the negative ray. This gives W=1 and W=0.

### One pair for every n≥5

Put θ_j=2πj/n. Define real vectors

    f_j = cos θ_j − cos θ₁ + (n [j=0]−2 cos(2θ_j)+2 cos(2θ₁))/n³,
    g_j = sin(2θ_j)/n²,        x_j^±=exp(iθ_j)(f_j ± i g_j).

In the expansion in exp(ikθ_j) the coefficients for f are

    at 0        (1+2 cos(2θ₁))/n³−cos θ₁,
    at ±1       1/2+1/n³,
    at ±2       0,
    elsewhere   1/n³.

The constant is strictly negative since cos θ₁≥cos(2π/5)>1/4.
The coefficients of ig are ±1/(2n²) at ±2 only. All Fourier
magnitudes therefore agree and are nonzero, including after the
common frequency shift by one. The unshifted states are conjugates,
so all site magnitudes agree.

We have f₀>0, f₁=f_{n−1}=0, g₁>0 and g_{n−1}<0. At the remaining
sites

    cos θ₁−cos θ_j ≥ 2 sin(3π/n) sin(π/n) ≥ 16/n²

by the linear chord bound on sine over each half of [0,π].
The perturbation is at most 4/n³ there. Hence f_j<−15/n²
and |g_j/f_j|<1/15. In the plus case the unshifted directions
run from zero angle to π/2, then stay within 1/15 of π, then
reach 3π/2 and finally 2π. In the minus case every increment is
negated. This gives nonzero sites and turns +1 and −1.

Now add θ₁ to every increment, including the last one. No wrapping
past π is needed since π/2+1/15+2π/5<π. The shifted windings are
**2 and 0**.

## Checks and withdrawal

Use two standard-library implementations and exact integer,
rational or outward interval comparisons. No staged inputs.
Save the positive examples in `cases.csv` and the other checks
in `controls.csv`. Record any failures.

1. Test the stated pairs at three and four sites. Check all
   site intensities, cyclic autocorrelations and Fourier positivity.
   For every ordered factorization n=dh through 60 with d≥3,h≥2,
   test the moving family at Z=(±3±4i)/5 in all four quadrants
   and at the four coordinate directions. Check all intensities,
   predicted counts, singular edges and regular turns. As a
   control replace h−1 in α by h. Predict disagreement in the
   zero Fourier intensity between Z=1 and Z=−1 for every such
   factorization.

2. Check the shifted pairs at every n from 5 through 40 and the
   unshifted winding control at each n. Multiply by 2n³ to use
   integer polynomials in a primitive nth root of unity. One
   calculation verifies the displayed Fourier expansion against
   the discrete transform. The other verifies equal cyclic
   autocorrelations. Verify both site spectra and the nonzero
   Fourier intensities. Polynomial identities may be checked by
   division by the cyclotomic polynomial, built by removing factors
   for proper divisors from Xⁿ−1.
3. For regular turns count oriented crossings of a ray avoiding
   all vertices, trying slopes 1/m for 1≤m≤n+1. Predict successful
   strict comparisons with rational arithmetic or rigorous angle
   intervals. Enclose π by
   3.14159265358979323846 and that number plus 10⁻²⁰. Check with
   π/4=4 atan(1/5)−atan(1/239) by the tangent addition formula,
   using 16 alternating terms and the next term as a bound.
   For angles reduced to [−π,π] approximate sine and cosine by
   Taylor through degree at least 40. Allow the argument error
   and (22/7)⁴¹/41! and round outwards. A scale of 2⁴⁸ for the
   unit vectors should suffice.
4. At four sites test every input x₀=1 with the remaining entries
   from the 48 nonzero Gaussian integers whose coordinates lie
   between −3 and 3. Keep the cases with all Fourier intensities
   positive. Compare the infinite-fiber criterion to the opposite
   pair construction. Require every regular infinite-fiber member
   tested to have W=0. Predict examples with three nonzero entries
   of v in such fibers and at least one finite-fiber ambiguity
   of magnitude in this grid.

5. Challenge the polynomial H on the two four-site states, the
   retracing family with Z=i, the connected-support example
   (1,1+i,−1,−1+i), and (1,2+i,−1+2i,1−3i). Check degree 32,
   leading coefficient one and vanishing at the true λ. One
   calculation may multiply in the square-root variables directly,
   the other may use exact interpolation.

The proof addresses all lengths, including repeated readings and
singular intermediate polygons. An error in a support argument,
phase constraint or sign withdraws the corresponding conclusion.
A grid forecast failure or an inconclusive interval comparison
should be distinguished from a counterexample. No uniqueness
claim follows from a small fiber, and no stability under measurement
errors or change of interpolation is assumed.
