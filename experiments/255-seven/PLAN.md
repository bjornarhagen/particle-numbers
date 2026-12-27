# 255 · How many directions decide one winding?

In [254](../254-octupole/) seven directed means were enough to find the current around a chosen great circle of a pure d orbital. Could we do better if we only want to know whether the phase winds? Could a nonlinear rule exploit the purity assumption? Keep the exact angular model, normalization and orientation of 254. Take the target normal to be z. Assume the target circle has no zero when asking for winding.

We predict these sharp counts for **fixed directions**, chosen before receiving any data. The guaranteed answers concern every pure d orbital.

| Returned numbers per direction n | Determine all three current coefficients | Determine whether the winding is nonzero |
| --- | ---: | ---: |
| Just the mean current A(n) | 7 | 7 |
| Both ⟨L_n⟩ and ⟨L_n³⟩ | 4 | 4 |

Either sufficient design also gives the sign. The second instrument can compute the first reading from its two values. The converse need not hold. The full distribution of L_n includes even moments too. Four directions suffice with such distributions but we make no lower claim for that instrument. Adaptive directions, mixed states and other angular degrees remain open here. There was no scoring pilot. The seven-direction construction, the matching pair of 254 and the algebra below informed all choices.

## First ask for a linear rule

By 254 the homogeneous cubic A gives the target coefficients

    A(z),       B=−(A_xx−A_yy)/6,       C=−A_xy/3

with derivatives at z. Its values at seven directions suffice. To see why six would be difficult, start with arbitrary real cubics. The three requested coordinates are, up to factors, the coefficients of z³, z(x²−y²) and xyz in a basis completed by the seven terms

    x³, x²y, xy², y³, xz², yz², z(x²+y²).

If the target were determined, these seven other columns of the evaluation matrix would have rank at most three, leaving room for the three independent requested columns modulo their span. This argument includes repeated and antipodal directions.

Among the nonpolar sample vectors let m count the distinct lines (x:y) in the transverse plane. The first four columns have rank min(4,m) by cubic interpolation in two homogeneous coordinates. One can rotate the transverse axes to avoid infinite slopes and divide each row by x³. Hence m≤3. Also the columns z(x²−y²), xyz, z(x²+y²) must be independent. Otherwise either a target is lost or all three of these columns vanish. They are multiples of one fixed row on each transverse line. Thus m≥3.

With m=3 the first four columns already span all seven others. Rescale each nonpolar vector so that (x,y) is a fixed representative on its transverse line. A row scales as a whole by homogeneity. The column z(x²+y²) then forces z to be identical for every occurrence of the same transverse line. There are at most three sample axes plus the pole, giving rank at most four when at least six were required.

## Two separate odd moments change the count

Write μ(n)=⟨L_n⟩ and ν(n)=⟨L_n³⟩, extended with their natural degrees one and three. With U,V,N of 254 and k the three cyclic entries of UV−VU, we have

    A(n)=(5/8)(ν−|n|²μ)=(|n|² k·n−n·(Un×Vn))/N,
    μ(n)=8k·n/(15N).

The Laplacian of the first numerator term is 10k·n. For the second, differentiating the outer n together with Un or Vn gives zero by symmetry. The remaining contribution is 2k·n because Σ (Ue_i)×(Ve_i)=k for the coordinate vectors e_i. Thus ΔA=15μ. Define

    H=A−(3/2)|n|² μ=(5/8)ν−(17/8)|n|²μ.

This is a harmonic cubic, meaning ΔH=0. Moreover A uniquely encodes an arbitrary harmonic cubic H and an arbitrary linear μ for the unrestricted linear calculation. B,C depend only on H.

At the target read both moments to get A(z). For three more readings take normals with z component h=1/√5 and azimuths 0, 2π/3, 4π/3. The seven real harmonic cubics split into

* one term depending only on height on the unit sphere, z(2z²−3x²−3y²),
* x(4z²−x²−y²) and y(4z²−x²−y²),
* z(x²−y²) and 2xyz,
* the real and imaginary parts of (x+i y)³.

These are independent by their azimuthal frequencies. The dimension is seven since the Laplacian maps the ten cubics onto the three linear forms. At our tilt the frequency-one pair vanishes. The frequency-three pair gives a common value at all three azimuths. Thus

    H(φ) = common term − (3/2) h(1−h²) (B cos(2φ)+C sin(2φ)).

The two trigonometric columns are orthogonal to one another and to the constant on these three azimuths, recovering B,C. As a control, changing h without changing the rule should let frequency one interfere with frequency two.

Three directions cannot work linearly. Restrict the cubic calculation to μ=0. Three values of H would have to determine three independent target coordinates. This requires that all other harmonic columns vanish at every chosen direction. But the two frequency-three terms vanish together only at the pole, giving rank at most one.

## From unrestricted cubics to physical pairs

The actual data are quadratic in the wave. Write the real d space as E⊕F, with ordered basis D=x²−y², 2xy, R=x²+y²−2z² for E and 2xz,2yz for F. Only E survives on the target equator. Encode the normalized real and imaginary coefficient vectors a,b by their exterior product a∧b, that is, the skew matrix abᵀ−baᵀ. Such a product is called simple and has rank two unless zero. The angular data are linear on the ten-dimensional space of these skew matrices because all the formulas are alternating bilinear before division by N.

This map onto cubics is invertible. Without division by N the first two E functions as a pair give A=z(2z²+x²+y²). The F pair gives 2z(x²+y²). Together with cyclic rotations these span six independent terms. The pairs (R,D) and (R,2xy) give 6xyz and 3z(y²−x²), with the cyclic variants supplying all four missing terms.

Write a general skew matrix as

    S = [ [h]    M  ]
        [ −Mᵀ   kJ  ]

where [h] has entries [h]₂₃=h₁, [h]₃₁=h₂, [h]₁₂=h₃, and J is the two by two skew matrix with upper entry one. Coordinates use the given bases. The scalar k here is separate from the commutator vector above. The current triple of 254 is 2(h₃,−h₁,−h₂). Define

    q(h)=h₃²−h₁²−h₂².

Positive q means two turns, negative q means none. Both inequalities ensure that the circle avoids zeros.

Every simple matrix times a sufficiently small positive number comes from a unit state. Choose an oriented basis u,v orthonormal in the physical angular inner product on its plane and use cos(t)u+i sin(t)v. Its area coefficient runs from 0 to 1/2, and reversing v changes the sign. This permits one common rescaling of any two simple matrices. In particular, every skew matrix in dimension five is a difference of two simple ones, since real skew matrices split into at most two two-dimensional rotation blocks. Thus a linear ambiguity in the triple persists even among unit pure states. We now strengthen this to an ambiguity between winding and no winding.

## Why a binary answer still needs the same data

Let K be any linear kernel of dimension at least four containing some S with h≠0. Both failed designs above give such a kernel, since they have at most six scalar readings. We show that K contains a difference of two simple matrices whose q values have opposite signs. The proof is for fixed linear readings on this skew space.

First, for any nonzero h choose x not parallel to h so that q(x) and q(x−h) have opposite signs. For instance take x=h/2+t n with q(n)=0 and nonzero polar pairing n₃h₃−n₁h₁−n₂h₂. Such null vectors span the space. Choose t sufficiently large. The two values are q(h)/4 plus and minus t times the pairing.

1. **If S is simple and h≠0**, its column plane projects onto the plane h⊥ in E. Pick a nonzero vector in h⊥∩x⊥ and lift it to a vector v in that column plane. Complete v to a simple matrix X=v∧w with projected area vector x. This is possible since the cross product of the projected vectors can attain any vector perpendicular to the first. Then X−S is simple because it shares the same first factor. The two projections are x and x−h.
2. **If hᵀM≠0**, the column space of S projects onto all of E. Its even rank is therefore four. In this space choose three lifts of the E basis and a fourth vector spanning the kernel of the projection. In these coordinates the area matrix has upper block [h] and fourth column v. It has rank four, so h·v≠0. Replace h,v by x,w to form X. A four by four skew matrix with these entries is simple or zero exactly when x·w=0, by its determinant (x·w)². Impose

       x·w=0,       (x−h)·(w−v)=0.

   There is a solution because x and h are independent. This gives simple X and X−S again.

It remains to find one of these two cases. Suppose hᵀM=0 for **every** S in K. Write U for the space of attained h, of dimension r≥1, and K₀ for the kernel of h inside K. Then dim K₀≥4−r. Applying the identity to sums shows that both M columns of each element of K₀ belong to U⊥. If K₀ contains a nonzero element with M=0, this changes k freely at fixed h,M. For h≠0 the matrix is supported on h⊥⊕F. In these four coordinates simplicity requires the product of the two diagonal skew entries to equal the determinant of the cross block. The first entry is ±|h|, so k can always be chosen. Otherwise M is injective on K₀.

* For r=3 injectivity is impossible as U⊥ is zero and K₀ is nonzero.
* For r=2 the two columns fill both copies of the one-dimensional U⊥. Choose a linear lift h↦S with both columns in U by subtracting elements of K₀. For each nonzero h the columns then lie on the same line in U perpendicular to h. Choose a nonzero h with k=0 on this lift. The determinant condition holds.
* For r=1 fix nonzero h. On h⊥⊕F vary S by K₀. Its cross block varies in an affine space of dimension at least three among real two by two matrices. The determinant has signature (2,2), by writing ad−bc as a difference of sums of squares. On every linear subspace of dimension at least three it takes both signs by intersection with a positive and a negative two-plane. Along those directions the quadratic part dominates the affine term ±|h|k. The simplicity equation therefore has a solution by continuity.

Both simple matrices can now be rescaled together to represent normalized states. They give identical readings and different winding magnitudes. This rules out even a nonlinear decision from the stated fixed designs.

## Exact tests and rejection

1. Use the ten basis pairs above, earlier basis element as real part. Compute the cubic and the two separate moment rows from the matrices of 254. Check rank ten, the Laplacian identity, and both target extraction formulas. For rank calculations use arbitrary nonzero scalar multiples of each reading row. Save `rank.csv`.
2. Test a rational seven-axis design. Use z and both (x,y,z) and (−x,−y,z) for (1,0,1), (0,1,1), (3,4,5), normalized. Each pair has the same tilt. Predict full triple recovery and loss after every omission. Check all subsets of size at most six of the thirteen axes obtained by taking nonzero vectors in {−1,0,1}³ up to sign. Count ranks and successful triple recovery for the mean only, and for both odd moments through subset size three. Require zero successful recoveries below the thresholds.
3. For the four-direction rule, include all seven harmonic basis functions and the three free linear terms. Verify recovery by the contrast formula. Use exact values with √3 and √5 separated, factoring out common powers where convenient. Replace h by 1/2 and predict failure of linear recovery even if the coefficients may be changed. Check that azimuthal frequency one then has a nonzero alias. Keep this and the basis tests in `controls.csv`.
4. Produce exact ambiguities for all seven omissions of the rational design, and the three coordinate axes with both odd moments. In the kernel use rational row reduction and seek h≠0 with either a simple S or hᵀM≠0. Try coefficients from {−1,0,1} on the free directions. This finite search is a forecast, separate from the general proof. For the null direction in the q construction try (±1,0,1) and (0,±1,1), doubling positive integer t from one until the signs differ. Record one pair of simple rational matrices per successful search in `ambiguities.csv`. Before realizing them as pure states check simplicity, measurement equality and strict opposite q signs directly. Verify that a common factor 1/(1+4s), with s the sum of the absolute upper entries of both matrices, suffices to realize both as unit states. Indeed each basis function has norm at most one, so each area norm is at most s by the triangle inequality.
5. Stress the last part of the kernel proof with abstract four-dimensional kernels for r=1 and r=2. In both cases use k=0. For r=1 allow h along the third axis, M with zero third row and top block entries a,b,c,0. For r=2 allow h in the first two coordinates, M only in the last row. Check hᵀM=0 throughout and produce a simple nonzero projected element in each. These are algebra tests, with no claim of a physical direction configuration realizing those kernels.

Use two exact implementations with no input files. Retain finite search misses and distinguish them from a contradiction of the proof. A rank, harmonic, simplicity or normalization error withdraws dependent inferences. These tests make no claim that other appearances of seven in this project have a common mechanism.
