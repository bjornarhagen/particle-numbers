# 256 · Which part of a pure angular wave do mean currents reveal?

[254](../254-octupole/) and [255](../255-seven/) considered d orbitals. We predict a result for **every fixed angular degree ℓ**. All oriented great-circle means determine the oriented plane spanned by the real and imaginary parts of a pure angular wave with **linearly independent real and imaginary parts**, called nonreal here. This suffices to decide whether *any* loop meets a zero and to find its winding otherwise. It can leave the intensity unknown.

We will also try to break this with states agreeing on many more quantities than the usual three angular momentum components. We predict that even all moments through order 2ℓ−2 in every direction leave a two-turn ambiguity for every ℓ≥1. These are algebraic predictions with no scored pilot. Two members of the team independently found the same spanning argument.

## Measurement, normalization and scope

Use the pure angular model and signs of [254](../254-octupole/PLAN.md#what-is-measured). Let E be the real harmonic homogeneous polynomials of degree ℓ in x,y,z restricted to the unit sphere. Write f=P+iQ, P,Q∈E, with sphere mean N=avg |f|²>0. We allow arbitrary coefficients at this single degree. A common nonzero radial factor cancels. The argument does not cover mixtures or superpositions of different angular degrees in one shell.

Use oriented unit normal n, with circle r(θ)=u cos θ+v sin θ where (u,v,n) is a positive orthonormal frame. The measured mean is

    A(n) = avg_θ (P ∂θ Q − Q ∂θ P) / N.

The derivative follows n×r. A remains defined on circles through zeros. Use the **same** N for all circles. Normalizing by a separate intensity along each circle changes the problem. The winding on a zero-free closed path is the phase change divided by 2π, with the specified traversal orientation. We assume exact data initially.

For ℓ=0 the field is constant, every A and winding is zero and no measurements are required. Henceforth ℓ≥1. In coordinates on E we use the skew array P∧Q whose ij entry is P_i Q_j−P_j Q_i. The unnormalized numerator is alternating bilinear. Thus A is a fixed linear transformation of the array divided by N. By bilinearity the same map acts on arbitrary skew arrays, including ones that need not be a single exterior product.

## An invertible linear transformation

A harmonic polynomial is specified by the terms of z degree zero and one. Each higher coefficient follows from ∂zz=−∂xx−∂yy acting on that polynomial. Thus dim E=2ℓ+1. Set p=2ℓ−1 and D=ℓ(2ℓ+1). This is both the dimension of skew arrays and the dimension of homogeneous degree p polynomials in three variables. Restriction to the sphere preserves this dimension by homogeneity.

Take an oriented orthonormal frame (b,c,a). The state ((b+i c)·r)^ℓ is harmonic since (b+i c)·(b+i c)=0. Its N is independent of a. The unnormalized current is

    ℓ (a·n) [1−(a·r)²]^{ℓ−1}

since r×(n×r)=n on the circle. With the circle origin chosen along the planar projection of a when possible, its unnormalized mean is the polynomial

    K(a·n) = ℓ (a·n) avg_θ [sin² θ+(a·n)² cos² θ]^{ℓ−1}.

This also holds for a parallel to n. Every odd power through p appears with a strictly positive coefficient c_k of degree 2k+1. Multiply lower powers by the requisite powers of n·n to see these profiles in the space of homogeneous degree p restrictions.

If a real linear functional F on this space annihilates K(a·n) as a function of n for every unit a, apply F also in a. On the sphere every lower odd monomial belongs to the same space. Expansion gives

    0 = Σ_{k=0}^{ℓ−1} c_k Σ_{|α|=2k+1} multinomial(2k+1,α) F(n^α)².

Every top-degree monomial must be annihilated. Hence F=0, so these profiles span all D dimensions. Since the domain of the current transform itself has dimension D, its image equals that polynomial space and the transform is invertible.

**Finite measurements suffice.** Use the D vectors w=(1,i,j), i,j nonnegative integers, i+j≤p. Read at n=w/|w| and multiply by |w|^p. This evaluates the homogeneous polynomial at w. A polynomial of total degree ≤p in two variables vanishing on the triangle vanishes on the line i=0 by its p+1 values there. Divide out i. At i=1 the remaining degree is ≤p−1 with p zeros. Repeat through the final row. Thus interpolation is unique, and the linear inverse gives (P∧Q)/N. D is the count for a full unrestricted linear inversion. We make **no minimality claim** for pure inputs, for winding alone or for a chosen circle.

## What is recovered

For P,Q independent, the column space of the skew array is their plane and its sign fixes the orientation by the convention P∧Q above. Any other pair producing the same array after normalization acts by an invertible real two by two change with positive determinant. This preserves every zero. It also preserves winding on every zero-free closed path, since the change joins continuously to the identity through invertible changes. For instance, orthogonalize the columns, contract the positive diagonal and shear continuously to the identity and undo the rotation. A common unknown **positive** multiplier of the means is harmless for this conclusion. Reversing the sign everywhere admits conjugation and reverses all windings.

In principle choose any oriented basis of the recovered plane and evaluate the two fields on the requested circle. With t=exp(iθ), multiply the resulting complex Laurent polynomial by t^ℓ. A root on the unit circle signals a zero, as does the identically zero polynomial. Otherwise the winding is the number of roots strictly inside with multiplicities minus ℓ, by factoring into linear terms. For other paths the claim is equality of windings for all explanations, without a computational model for arbitrary paths.

A zero array implies real up to an overall phase. Every defined winding then vanishes, but the means alone do not locate zeros. At odd ℓ every such state vanishes on every great circle by antipodal sign reversal. At even ℓ≥2 one can use a zonal harmonic with nonzero constant on its equator, or Re(x+iy)^ℓ with zeros there. Conversely even nonreal states can have zeros on all great circles, as z(x+iy) does at degree two.

Full means do not generally recover the nonreal state up to phase. Let P,Q be the real and imaginary parts of (x+iy)^ℓ. They are orthogonal with equal norms by azimuthal integration. For distinct positive d,e the fields dP+i eQ and eP+i dQ have the same N and wedge and different intensities at (1,0,0). As a direction control, restricting the normals to the xy plane makes all means vanish for (x±iy)^ℓ by K(0)=0. Yet the two z-oriented equatorial windings are ±ℓ.

## Which angular moments are needed?

Use L_n=−i(n×r)·∇ in the whole angular state as in 254. On the z axis the following functions for m=0,…,ℓ and their conjugates for negative m give an orthogonal basis. Set q=ℓ−m, r⊥²=x²+y². Use

    f_m = (x+iy)^m Σ_{j=0}^{⌊q/2⌋} a_j r⊥^{2j} z^{q−2j},
    a_0=1,    a_{j+1}=−a_j (q−2j)(q−2j−1)/[4(j+1)(m+j+1)].

The planar Laplacian sends (x+iy)^m r⊥^{2j} to 4j(m+j)(x+iy)^m r⊥^{2j−2}. Thus the recurrence is harmonic, and the azimuthal frequencies give both orthogonality and eigenvalues m. Their squared norms N_m follow by averaging over uniform z on [−1,1]. On the equator the amplitudes are zero for odd q and a_{q/2} for even q. Write w_m for the squared equatorial amplitude divided by N_m.

The circle average removes all cross terms. A(n) is the average of m w_{|m|} over the spectral probabilities of L_n. Interpolate

    Σ_{k=0}^{ℓ−1} d_k m^{2k}=w_m,     m=1,…,ℓ.

Rotation then gives A(n)=Σ d_k ⟨L_n^{2k+1}⟩. The top coefficient d_{ℓ−1} is positive. Each nonzero term in the leading coefficient by Lagrange interpolation has positive numerator and denominator of sign (−1)^{ℓ−m}=1. The case ℓ=2 must reduce to (5/8)(⟨L_n³⟩−⟨L_n⟩).

**All lower moments can agree on two different windings.** Take

    f± = (x+iy)^ℓ ± z (x−iy)^{ℓ−1}.

These harmonics use frequencies ℓ and 1−ℓ, a gap of p. Their two N values agree by orthogonality. Each application of L_n shifts the azimuthal index by at most one. In the coordinates x±iy,z the rotation about z preserves the index and the other generators exchange a z with an x±iy, or the reverse. Thus all cross terms vanish for powers less than p. This gives equal expectations for *all* those powers in *every* direction.

Use the oriented normal along (a,0,1) with a=1+1/p². On z=−ax the azimuth φ increases once since the projection of the circle is a positively oriented ellipse and r⊥>0. After division by r⊥^ℓ the fields are

    exp(−i(ℓ−1)φ) (exp(ipφ) ∓ a cos φ).

The imaginary part of the bracket crosses zero exactly at φ=jπ/p. For j other than 0,p modulo 2p we have |a cos φ|<1. Indeed for p≥3, cos(π/p)≤1−2/p² from the chord bound on sin(π/(2p)), and there are no other j for p=1. At j=0,p the real signs are both reversed for the plus state and both preserved for the minus state compared with exp(ipφ). No zero remains. Counting signed crossings of the positive real ray decreases the bracket winding by two for the plus state, as one upward crossing is lost and one downward crossing gained. Thus W+=ℓ−2 and W−=ℓ.

Even full mean data have **no positive uniform noise tolerance**. Keep the normal along (1,0,1) and multiply the second term of the plus state by a coefficient varying through one. Just below one the bracket winds p times, just above one it winds p−2 times. The mean functions converge uniformly to the same function by continuity in the coefficients and compactness. The limit has zeros on the chosen circle.

## A single high power also suffices

This additional prediction was made before scoring. For every odd d≥p, measurements of ⟨L_n^d⟩ **alone** on the same D directions should recover the normalized skew array. At d=p this is sharp in highest order, by the lower-moment pair above. Even powers alone cannot distinguish a state from its conjugate, since conjugation changes the sign of L_n. No physical access to these moments is assumed.

For the sectoral state with pole a used in K, put h=b+i c, and let R_n(θ) be the positive rotation. The state after applying exp(iθ L_n) is ((R_n(−θ)h)·r)^ℓ by the rotation generator. The normalized inner product with the initial state is

    [conj(h)·R_n(−θ)h / 2]^ℓ
      = [cos(θ/2)+i(a·n) sin(θ/2)]^{2ℓ}.

Indeed the sphere moment of 2ℓ linear factors is a common positive constant times the sum over pairings. This follows by putting the same real vector in all slots and comparing coefficients, then extending complex linearly. Only cross pairings remain since both repeated vectors are null. Their common factor cancels in the norm. The last identity follows by the axis rotation formula, using |n·h|²=1−(a·n)² and conj(h)·(n×h)=−2i a·n.

Thus the d-th moment equals the d-th moment of a sum of 2ℓ independent signs divided by two, each sign having expectation a·n. The generating functions in θ coincide. In the multinomial expansion each term contains a power of a·n equal to the number of odd multiplicities. For odd d≥p each odd number 1,3,…,p occurs with positive coefficient, by putting one factor in that many slots and adding the remaining even number to the first. No larger odd number fits. The same sum-of-squares argument as for K works because the unnormalized odd moment is alternating bilinear and the normalization of the sectoral states is constant. Thus each such d also produces the full homogeneous degree p restrictions.

## Registered checks

No input data files. Use exact integer and rational arithmetic for ℓ=1,…,6. In `orders.csv` save the ℓ coefficients d_k, their interpolation targets w_m for m=1,…,ℓ and the coefficients c_k of K. Check positivity of every c_k and the highest d_k, plus the specific ℓ=2 rule. In `tests.csv` save the complete transform rows and winding controls below.

1. Use basis elements whose only initial z term at degrees 0,1 is ℓ! x^a y^{ℓ−δ−a} z^δ, δ=0,1 then a ascending from zero, extended harmonically. For each of the D triangular vectors w and each ordered-index pair i<j of basis elements P,Q compute

       |w|^p N A(w/|w|) × ℓ · 2^{ℓ−1}(ℓ−1)!.

   These are integers. The basis coefficients are integers by repeated planar Laplacians divided by (2j+δ)! after j steps. Euler's identity gives (∇P×∇Q)·n=ℓ(P ∂θ Q−Q ∂θ P) on the circle. For a monomial of degree 2h in the gradient product, use h=ℓ−1. Its average times |w|^{2h}2^h h! equals the sum over pairings of the 2h indices, using one entry of |w|²I−wwᵀ per pair. Indeed contraction against a single vector gives the 2h-th power of its projected length times the circle moment of cos^{2h}, and (2h)!/(2^{2h}(h!)²) gives the required pairing count after scaling. Equality follows by comparing polynomial coefficients. Use w itself for the remaining normal in the triple product.
2. Independently derive the same transform by applying the odd spectral polynomial. For D_w=(w×r)·∇ the unnormalized odd moment of order 2k+1 on P+iQ is 2(−1)^k ⟨P,D_w^{2k+1} Q⟩ by skew symmetry under rotation. Use the sphere mean inner product. Multiply each by d_k |w|^{2(ℓ−1−k)} and the common factor ℓ · 2^{ℓ−1}(ℓ−1)!. Require identical rows and rank D in both implementations. Test the sample output on the wedge with zero-based coefficients P_i=(−1)^i(i+1), Q_i=(i+1)². Solve for the unrestricted wedge using these unnormalized outputs and require recovery of every coordinate. Require exactly p+1 rows with w_z=0 and loss of all other dimensions on restriction to those rows. Check a zero signal there for the conjugate sectoral example, and a nonzero signal at w=(1,0,1).
3. Check the two-turn ambiguity by counting roots of g(y)=y^ℓ ∓ a(y+1)/2 strictly inside the unit disk. In the azimuth formula y=exp(2iφ) so W is twice this count minus ℓ. For a real polynomial of actual degree d, let g* be its coefficient reversal. When the constant is smaller in magnitude than the leading coefficient, subtract from g the multiple of g* cancelling the constant and factor off y. The count is one plus the new count by continuous deformation since |g*|=|g| on the circle and the multiplier is strictly below one in absolute value. If the constant dominates, reverse and complement the count, or subtract a multiple cancelling the highest power directly. The same argument applies. We predict the comparisons will always be strict until a constant remains. Save unresolved results if a tie obstructs the recursion. A tie would miss the finite forecast while leaving the separate signed crossing proof to check.

4. Independently test the single-power argument at d=p,p+2 and, where p≥3, d=p−2. Use the D triangular directions both as poles a and measurement axes n. Save one additional integer row per axis per power in the same test table by multiplying each normalized moment by 2^d and by both vector lengths raised to p before normalization of the vectors. One implementation will count powers from even and odd multiplicities of the 2ℓ signs, the other will expand the binomial probabilities of their sums from the overlap identity. Require identical rows, strictly positive coefficients at every odd exponent through min(d,p), rank D at d=p,p+2 and rank p(p−1)/2 at d=p−2. Indeed lower homogeneous restrictions are included by multiplying by n·n. Thus their evaluations still have full column rank. The moment matrix is a positive weighted sum of outer products of all the corresponding monomial columns, with positive row and column scalings. Its rank equals the dimension at the highest exponent present.

Disagreement on a transform, rank, normalization, sign or resolved winding withdraws the dependent conclusions pending diagnosis. These algebra tests assume exact mathematical observables and make no claim about a particular experimental instrument.
