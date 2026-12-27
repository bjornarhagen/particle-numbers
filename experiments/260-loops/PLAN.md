# 260 · How many directions decide the winding on every loop?

Keep the single-degree pure angular model of [256](../256-circles/).
Take a real space E of spherical harmonics of degree ℓ≥1, of dimension
n=2ℓ+1. For f=P+iQ use the sphere mean N of |f|². A reading at
oriented unit normal a is

    A(a)=avg (P Q′−Q P′)/N

around the great circle traversed along a×r. These means are defined
even on circles through zeros. All readings are exact. The linear
unknown for a pure input is the real skew matrix S=(P∧Q)/N in fixed
coordinates on E. Write M for the number of readings.

### Task and forecasts

The observer must give the winding **magnitude** on every loop known
to be free of zeros. In a comparison require the loop to be zero-free
for both candidates. Also consider signed winding and the restricted
question using only great circles as loops. This is a simultaneous
question. In [255](../255-seven/) one great circle was specified before
choosing the readings. Here it can be specified after all readings.

* For fixed normals we predict that recovering all loop magnitudes
  requires and suffices to recover S. We predict sharp counts 3 at
  ℓ=1 and 10 at ℓ=2. For d waves even great-circle magnitudes require
  all ten. At ℓ=1 every defined great-circle magnitude is one.
* At ℓ≥2 predict fixed bounds max(10,4ℓ−1)≤M_min≤8ℓ−6 for either
  version of winding on all loops. Almost every choice of the upper
  number of directions should suffice. Try to certify an explicit
  18-direction design at ℓ=3. We do not predict sharpness there.
* Even adaptive choices need at least 2ℓ means for signed winding on
  all great circles, improved to 2ℓ+1 for odd ℓ. We predict the same
  lower bounds for magnitudes on all loops. These are worst-case
  claims for deterministic strategies.

For ℓ=0 no measurement is needed. No input data or fresh scoring pilot
guided the finite tests. The proofs and constructions in 255 and 256
informed their selection. The adaptive argument below draws on an
independent construction by the team studying 256.

## The exact obstruction for fixed directions

Take the linear kernel on all skew matrices. The difference of two
simple matrices has rank at most four. A kernel avoiding all such
nonzero ranks gives unique recovery of S. By 256 every defined winding
then follows, including the sign. Conversely suppose the kernel contains
a nonzero H of rank two or four. As in 255 any two simple matrices
after a common sufficiently small positive scaling represent normalized
pure states. This follows by varying the two amplitudes on each
oriented orthonormal pair. We show how to take their difference H
and find a small loop of winding magnitudes one and zero.

**Rank two.** Write H=v∧u. Rebase on its plane so at some point r
we have u(r)≠0, v(r)=0 and the surface derivative of v is nonzero.
Indeed the ratio v/u where u≠0 cannot be constant on an open set
by analyticity and independence. At a point of nonzero differential
subtract that value of the ratio times u from v. Take w∈E vanishing
at r with a derivative independent of that of v. Such derivatives
span the two tangent coordinates, as seen by rotating r to the pole
and using the real and imaginary parts of the frequency-one harmonic
in 256. The two products v∧w and v∧(w−u) differ by H. The first has
an isolated simple zero at r and the second has none nearby.

**Rank four.** Let L be the four-dimensional column space. Somewhere
on the sphere evaluation and the two tangent derivatives have joint
rank three on L. Otherwise divide by a nonvanishing member f locally
and take a nonconstant ratio t as a coordinate where its derivative
is nonzero. The other ratios have differentials parallel to dt by
the assumed rank bound, hence are functions g(t) locally. Since f,
ft and fg(t) all solve Δu=−ℓ(ℓ+1)u on the sphere, the product and
chain rules give f g″(t)|∇t|²=0. Thus every g is affine. Analyticity
then implies dimension at most two, a contradiction.

At such a point decompose H=v∧u+z∧w, where u takes the value one
and v,z,w vanish and are independent. To obtain this split choose
any such u and expand H in u and the three-dimensional kernel of
evaluation on L. The part in that kernel is simple, and the full
rank gives independence. Replace z,w by z+av,w+bv, absorbing the
change in u. Their gradients can be made independent, since the
determinant is affine in a,b with coefficients up to signs the
three two-by-two minors of the gradients of z,w,v. Some minor is
nonzero. Now use z∧w and −v∧u in the new basis. Again one field
has a simple zero and the other is nonzero there.

A small circle around the point distinguishes the magnitudes. Thus
the kernel condition is necessary as well as sufficient. At ℓ=1,2
every skew matrix has rank at most four, giving the claimed counts
by 256. For n≥5 restrict to the ten-dimensional skew space on any
five coordinates, or to matrices supported on the first two rows and
columns (all entries with both indices greater than two vanish).
The latter space has dimension 2n−3=4ℓ−1 and rank at most four.
Both spaces must be measured injectively. These bounds use **fixed**
directions because the ambiguous pair can have nonzero equal readings.

### Great circles alone at the first two degrees

At ℓ=1 the map on the circle is linear on its plane. A zero-free
image is a nondegenerate centered ellipse. The sign is the sign of
A on that normal, and opposite signs are possible from any nonzero
kernel by taking opposite simple matrices. At ℓ=2 choose a target
normal with A_H≠0 by the cubic isomorphism of 254. Thus the projected
area h of 255 is nonzero. Its rank-two construction applies directly
if H is simple.

In rank four the orthogonal complement of L in the physical inner
product is generated by a nonzero trace-free symmetric tensor Z,
representing rᵀZr. Move the normal slightly to avoid the eigenvectors
of Z while keeping A_H nonzero. The eigenvectors have empty interior
since Z is nonscalar. Then Z lies outside the visible three-space
of quadratics even under reflection across this circle. That space
and the two hidden quadratics are orthogonal by reflection. Hence
the support L projects onto the full visible space. This is exactly
the second case of [255](../255-seven/PLAN.md#why-a-binary-answer-still-needs-the-same-data).
Both cases give zero-free restrictions with different magnitudes.

## Why fewer than all coefficients can suffice

For n≥5 put M=4n−10. Normalize H of rank r=2 or 4 projectively.
It has an invertible skew principal block of size r. For example
pivot on a nonzero two-by-two principal block and repeat on the
skew Schur complement until the rank is exhausted. Then the entries
of that r-block and the r by n−r mixed block determine all entries
rationally, since the remaining Schur complement vanishes. Fix one
nonzero entry to be one. The entries have transcendence degree at most

    r(r−1)/2+r(n−r)−1 ≤ 4n−11 = M−1

over the rationals. That is, at most that many independent real
parameters are needed before rational operations.

Use a rational harmonic basis. By 256 the unnormalized reading is
a homogeneous form A_H of degree p=2ℓ−1 whose coefficients are
rational linear combinations of the entries of H. For nonzero H
it is nonzero. On the chart of normals proportional to (1,x,y)
the equation A_H(1,x,y)=0 cuts the transcendence degree of each
pair x,y over the field of those entries to at most one. M zero
readings would therefore force total transcendence degree at most
2M−1 over the rationals for the 2M direction parameters.

Almost every tuple avoids this obstruction, since nonzero rational
polynomials are countable and each has a null zero set by induction
and slicing. Rescaling axes and reversing orientations do not affect
the kernel. The missing chart has sphere area zero. Thus almost
every M-tuple for product sphere area suffices.

There is also a version on a one-dimensional curve. Take normals
proportional to (1,t,t^{p+1}). Distinct monomials map to distinct
powers i+(p+1)j for 0≤i+j≤p. Hence every t giving a zero reading
is algebraic over the field of the entries of H. The same obstruction
holds for almost every tuple of M real t values, now with respect to
Lebesgue measure on the parameter space of the curve. In both designs
success is open. The sum of squares of readings has positive minimum
on the compact set of unit-norm skew matrices of rank at most four.
This persists under small changes, so rational direction ratios exist.
There is no implied numerical tolerance for recovering winding close
to a zero of the field.

## A lower bound even for adaptive choices

Follow the branch giving zero to every query. For any fixed P, each
reading on P∧Q gives one homogeneous linear equation on Q, always
satisfied by Q=P. With fewer than 2ℓ equations there is an independent
Q. We select P to ensure that **every** such Q permits detection of
a nonzero winding on some great circle.

Write r⊥²=x²+y², s=z/r⊥ off the poles and φ for azimuth. Take
P=Z_ℓ+t Re(x+iy)^ℓ with small positive t and a nonzero real zonal
harmonic Z_ℓ about z. Its restriction Z_ℓ on the sphere is a
polynomial in z with ℓ distinct roots in (−1,1). Indeed the zonal
polynomials of degrees zero through ℓ are nonzero and orthogonal
by their distinct sphere Laplacian eigenvalues. The earlier ones
span all lower powers by dimension. If Z_ℓ had fewer than ℓ sign
changes, multiplication by the product of the corresponding linear
factors would contradict this orthogonality for the uniform z measure.

Thus Z_ℓ/r⊥^ℓ is a degree-ℓ polynomial in s with ℓ simple real roots.
The zeros of P form ℓ regular analytic loops, each a graph over φ
near one root. This follows by solving near each simple root for
every value of −t cos(ℓφ), using up all ℓ roots. There are no polar
zeros. For any s inside the range of one loop, it contains 2ℓ
distinct azimuths at that s. If Q vanished on the whole loop,
then Q/r⊥^ℓ as a trigonometric polynomial in φ of degree at most
ℓ would have these 2ℓ zeros. It must be proportional to P/r⊥^ℓ
there, by multiplying both by exp(iℓφ) and comparing polynomials.
The top Fourier coefficients are independent of s by homogeneity,
with the one of P nonzero. Thus the proportionality is constant on
an open band, contradicting independence. Analyticity now implies
only finitely many common zeros.

On the top cap the two Laplacian equations give ∫Q ∂νP=0 on its
boundary by Green's formula. Since the normal derivative of P has
constant nonzero sign, Q changes sign somewhere on that loop. Such
an isolated zero of P+iQ has index ±1. Take P as one local coordinate
and deform Q to its restriction at P=0 without changing any zeros,
then use the opposite signs on either side. The antipodal index is
opposite because the antipodal map reverses sphere orientation and
acts on the field by a common sign. Choose a great circle passing
through this pair and no other zeros, possible by finiteness. Tilt
to either side. The hemisphere sum of indices equals boundary winding
by excising disks around the zeros. These sums change by two in
magnitude of the difference, so some zero-free circle has nonzero
winding. The conjugate gives the same zero transcript and opposite
winding there.

For all-loop magnitudes use a small circle around the isolated zero
instead and compare to a real harmonic nonzero throughout its disk,
also having the zero transcript. For even ℓ a zonal harmonic about
the target normal also gives the zero transcript and magnitude zero
on the target great circle, as its equatorial value is nonzero.

For odd ℓ even 2ℓ readings leave such an ambiguity. In coordinates
on E let the 2ℓ alternating readings be represented by skew matrices
A_j. There is an independent Q if the square matrix with columns
P,A₁P,…,A_{2ℓ}P has zero determinant. The determinant changes sign
under P↦−P because n is odd. Rotation by π about the y axis takes
our chosen P to −P at odd ℓ. Along this continuous path all the loop
and index arguments still hold, so the intermediate value theorem
supplies a suitable P. The all-zero transcript can always be realized
by real states. A strategy stopping early can be padded by extra
directions to the proposed count. This argument concerns simultaneous
answers, leaving adaptive strategies for one known target open.

## Finite checks

Use exact arithmetic and the ordered integer harmonic basis of
[256](../256-circles/PLAN.md#registered-checks). No data files from
that study are needed. Record ranks in `ranks.csv` and controls in
`controls.csv`.

1. At ℓ=1,2,3 use M=3,10,18 respectively and the vectors
   w=(1,t,t^{2ℓ}) for t=1,…,M. For each ordered basis pair i<j
   compute |w|^p N A(w/|w|) times ℓ·2^{ℓ−1}(ℓ−1)!. These are
   integers by 256. One implementation restricts each polynomial
   to the circle using a tangent frame and integrates the Wronskian
   in sine and cosine. The second uses the Euler identity and
   pairing rule of 256. Compare the rows and require rank M modulo
   1000003, checking primality by trial division.
2. At ℓ=3 use the three-dimensional kernel. Its generic matrix is
   skew of size seven with entries linear in three variables. Compute
   the seven principal Pfaffians of size six by the signed pairing
   formula and independently by recursion. A skew matrix of rank
   at most four annihilates all seven cubics since these principal
   determinants are their squares.
   Predict ranks 7,14,21 for the spans of all their multiples
   by monomials of degree 0,1,2 respectively, modulo the same prime.
   Full rank 21 includes every quintic. This suffices over the reals
   because a nonzero pivot minor modulo the prime gives a rational
   kernel basis by lifting the same pivots, with denominators prime
   to the modulus. The nonzero 21-row or 21-column minor then lifts
   too. Thus the seven cubics have no common nonzero root even over
   the complex numbers. As a control remove the last direction.
   Predict rank 17 and failure of the degree-five criterion on the
   resulting four-dimensional kernel. Such a failure alone says
   nothing about existence of a real ambiguity.
3. At ℓ=3 compare the fields from
   f₁=(x+iy)(4z²−x²−y²), f₃=(x+iy)³.
   Keep f₁ unchanged, and for f₃ multiply only its imaginary part
   by the positive number d=5−2√6. Test all horizontal normals,
   using p+1 distinct lines by interpolation, and the vertical one.
   Predict equality with a **nonzero** vertical mean and vertical
   windings 1 and 3. Verify the sphere norms of the original two
   fields are 16/21 and 16/35 after squaring and averaging. Their
   unmodified real and imaginary parts have equal norms separately.
   The change scales the third-frequency means by 2d/(1+d²)=1/5.
   Check the signs and norms and the rank-four difference of their
   normalized skew matrices. The windings follow by restricting
   to the equator, including the positive stretch. This is a control
   against an arbitrary choice of many normals.

Preserve missed modular ranks. A failed sufficient certificate for
the integer design leaves the separate almost-everywhere proof to
check. Any error in a projection, normalization, covering or degree
argument withdraws its dependent claims. No finite sample can
establish the adaptive lower bound by itself.
