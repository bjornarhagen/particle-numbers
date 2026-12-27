# 247 · What if each great circle has its own phase reference?

[141](../141-atoms/) recovers an ideal hydrogen shell from n distinct great circles when every complex value uses the same phase reference. [149](../149-views/) gives a good error bound for evenly spaced meridians. What changes if each circle's measuring device has its own unknown zero angle?

Predict a sharp universal threshold of **2n−1 circles** for n≥2 if no three planes share a line. Fewer cannot work for every state, whatever the planes. Meridians alone can fail even if we have all of them. The distinction comes from the geometry of zeros at the intersections.

## Data and normalization

Use exactly [141's spin-free model](../141-atoms/PLAN.md#physical-inputs) at fixed known shell n and a radius where all the known radial factors are nonzero. In a real orthonormal angular basis the field on the unit sphere is

    F = Σ_{ℓ=0}^{n−1} Σ_m r_ℓ a_{ℓm} Y_{ℓm}.

Here r_ℓ are known real radial factors at that radius and a are complex shell amplitudes, with sum of squared magnitudes one for a normalized state. The basis may use real and imaginary combinations of the usual angular modes. The [polynomial argument of 141](../141-atoms/PLAN.md#prediction-for-any-number-of-views) identifies the field space with restrictions of arbitrary polynomials through degree d=n−1. Equivalently write each as a sum of homogeneous parts of degrees d,d−1, distinguished by parity on the sphere.

Each circle is oriented and its positions on the sphere known. We read its complex values multiplied by a single unknown complex number of modulus one, independently for each circle. Amplitudes are calibrated. This mathematical measurement contains much more information than an intensity or winding. The task is to recover the state up to one common phase. We assume full circle readings or enough samples as specified below.

When constructing a pair F=P+iQ and G=P−iQ with P,Q real, their physical amplitudes are conjugate since the angular basis and r_ℓ are real. They have equal norms after dividing the angular coefficients by their respective radial factors. Divide both states by that same positive norm to normalize them. They represent different states up to common phase when P,Q are linearly independent. Equality of intensities alone would leave that pair ambiguous on the entire sphere.

## Why the threshold changes

Suppose F=z_j G on circle j, with |z_j|=1. A nonzero value at either intersection of two circles forces their phases equal. With n distinct circles a connected graph of such links between nonzero traces already suffices, since zero traces require no phase. Equality with a common phase on n circles implies global equality by 141. For a generic state all intersections have nonzero values, since vanishing at any specified point is a proper linear constraint. A universal design must handle all the exceptions.

Take k=2d+1 distinct planes with no three sharing a line through the origin. On each active circle, where G is not identically zero, every inactive circle or active circle with a different phase costs two zeros of G. These antipodal pairs are distinct. The trace is a trigonometric polynomial of degree at most d. Multiplication by exp(i d θ) makes it an ordinary polynomial in exp(iθ) of degree at most 2d. Hence each active phase occurs on at least k−d=d+1 circles. There is room for only one such phase. If all traces vanish the whole field vanishes by 141. This proves sufficiency, including any larger arrangement containing that subfamily. For d=0 one circle suffices.

For any 2d distinct circles split their plane equations into two groups of d. Let P,Q be the products in the separate groups. On the first group F=−G and on the second F=G. Each has a point where the other product is nonzero, so P,Q are independent. The normalization above gives true ambiguity. Any smaller set extends to 2d distinct circles, so no placement of fewer than 2d+1 can give a universal guarantee.

### Two failures of placement

Every meridian through the z axis can miss the difference between x+i y and x−i y. In a plane of azimuth φ these fields equal a common real coordinate times exp(±iφ). Their ratio away from the poles is exp(2iφ) and both vanish at the poles. Even the continuum of all meridians leaves the relative phases unresolved.

For n=3 set P=x²−y² and Q=y²−z². Take the six planes x=±y, y=±z, x=±z. In the three pairs respectively P=0, Q=0 or P=−Q. Thus the phase factors between F and G are −1, 1 and −i, with nonzero traces. There is no axis shared by all six. All intersections across the three groups lie on just four antipodal directions where both polynomials vanish. Six views can therefore lose a difference seen by five in general position.

## Finite readings and error bounds

Any 2d+1 distinct positions determine the whole trace up to its one phase by the polynomial zero count. This number is sharp for a guarantee over **arbitrary distinct placements of the samples on each circle**. Take d auxiliary planes, distinct from the measured ones, with all the planes in general position. On every measured circle sample the 2d intersections with the auxiliary planes. The product Q of the auxiliary plane equations vanishes there. The pair 1±iQ remains ambiguous even at the same calibration. We make no minimality claim for specially chosen samples.

For quantitative bounds use 2d+1 equally spaced samples per circle. Suppose F and G agree up to a phase on each measured circle with uniform absolute discrepancy at most ε at the samples. Two candidates each fitting a common dataset with error η satisfy this with ε=2η. Discrete orthogonality bounds the sum of squares of the trace difference coefficients by ε² since the frequencies −d,…,d have different residues. Cauchy–Schwarz gives the full-circle bound e=√(2d+1) ε. For complete traces take e=ε.

Take k=2d+1 planes as above. Write σ>0 for a lower bound on the sine of the angle between every pair of normals, and δ>0 for a lower bound on the sine of the angle between distinct intersection lines within any one measured plane. Both bounds are at most one. Define

    C=(2d+1)/δᵈ,     B₀=1,     B_j=1+(2j²/σ) B_{j−1}     for 1≤j≤d.

We predict a field bound, for some common phase z,

    sup_sphere |F−zG| ≤ (B_d+B_{d−1})(1+4C) e.

1. On any measured circle, the maximum of |G| is at most C times its maximum on any d+1 antipodal intersection pairs. Split its degree d and d−1 homogeneous parts by sums and differences of the opposite values divided by two. For a homogeneous polynomial of degree j on the plane, values on j+1 unit directions v_l with distinct lines interpolate by the basis polynomials

       ∏_{m≠l} det(v_m,x)/det(v_m,v_l).

   These functions give the required unit values and there are j+1 of them, the full dimension. Their magnitudes at unit x are bounded by δ⁻ʲ. Summing both parts gives the claimed C.
2. Write g_j for the maximum of |G| on circle j. For g_j>0, at most d other circles have both shared values strictly below g_j/C. At every remaining neighbor l we have |z_j−z_l|≤2Ce/g_j by comparing the two local errors. Including j gives at least d+1 indices meeting this bound. Choose i with largest g_i. The corresponding sets for i and j intersect, so |z_i−z_j|g_j≤4Ce. At g_j=0 the comparison is automatic. Thus the common choice z=z_i gives discrepancy at most (1+4C)e on every measured circle, even without a lower bound on all the individual shared values.
3. For a homogeneous polynomial P of degree j bounded by one on j+1 of the circles, its sphere maximum is at most B_j. To prove this by induction, project orthogonally onto the first plane, with unit normal a, and compose P with that projection to get P₀. By homogeneity |P₀|≤1 everywhere on the sphere. Factor P−P₀=(a·x)Q. On each of the other j circles, a·x is a sine of amplitude at least σ. Take 2j equally spaced points offset by half a step from its zeros. At each, |a·x|≥σ sin(π/(2j))≥σ/j, so |Q|≤2j/σ. The homogeneous trace of Q has j possible frequencies from −(j−1) to j−1 in steps of two. They have distinct residues modulo 2j. Hence each Fourier coefficient has magnitude at most 2j/σ. Bounding the trace by their sum gives 2j²/σ. Apply the induction hypothesis on these j circles and add back P₀. The base case is constant. Apply the result to each parity of F−zG to obtain the stated field bound.

For angular harmonics orthonormal in surface area measure, the Euclidean norm of the shell amplitude error after the common phase correction is bounded by √(4π) times the field bound divided by min |r_ℓ|. This follows by integrating the squared field difference and undoing the radial rescaling. The bound can be large even when the data determine the state exactly.

## Tests and rejection

Use integer vectors and exact rational arithmetic in two implementations. There was no numerical pilot. The moment-curve design and the contrast with meridians come from 141 and 149. Normalization need not be computed for testing which homogeneous values are zero or which phase relates two values on one ray. Both fields receive the same positive normalization. All prediction checks concern this idealized angular model.

1. For n=2,…,8 compare the 2d+1 normals (1,j,j²), j=0,…,2d, with (d²,d(j−d),(j−d)²). Test every pair and triple for distinct planes and general position. Compute the exact minimum squared sines for σ and δ. For δ use lines given by cross products, once for each choice of the common plane. Round the square roots down to multiples of 2⁻⁸⁰ and use those lower bounds in C and B. Keep the full rational field bound per unit sample error, rounding √(2d+1) upward on the same grid. Predict the second design reduces this bound at every n and by a factor above 10⁶ at n=8. This compares upper bounds. It does not rank the true worst possible errors.
2. For each design split the first 2d planes into two consecutive groups. Check the phase disagreement exactly on every plane and at every pairwise intersection. Predict d² shared antipodal directions with both values zero and d(d−1) with a nonzero common value among the first 2d. The extra plane must see both incompatible phases at intersections with the earlier planes. Use the same formulas for normals up to j=3d+1. Use j=2d+1,…,3d for the auxiliary sample obstruction, and check that the final extra direction from j=3d+1 always breaks the equal reading with fixed calibration. Verify the count 2d of distinct samples on every measured circle by distinct lines. Also check the residues of the frequencies in both finite Fourier arguments.
3. For the six exceptional planes at n=3 verify the ratios −1,1,−i along each whole circle by restriction to its plane. Require all six traces active, the normals to span three dimensions and the twelve cross-group intersections to give just four distinct lines, all nodal. For meridians check the analogous phase identity on directions (1,j,0) for j=0,…,14 with vertical axis (0,0,1), keeping the common polar zeros. The analytic example covers every meridian.
4. Record geometry and stability estimates in `placements.csv`, ambiguities and extra-plane checks in `witnesses.csv` and comparisons in `controls.csv`. Require independent agreement. Any loss of general position invalidates the corresponding guarantee. A counterexample with matched calibration on every circle in a qualifying design would withdraw the sufficiency proof. A failed size comparison concerns only the bound tested. Retain all misses.
