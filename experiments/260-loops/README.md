# 260 · Eighteen directions suffice for every loop of an f orbital

**Measure the mean current on 18 great circles of a pure degree-three
angular wave.** Use the unit normals proportional to

    (1,t,t⁶),       t=1,2,…,18.

These exact readings determine the signed winding on *any* loop known
to avoid zeros. The choice of loop can come after the measurements.
This improves the 21-direction unrestricted linear inversion of
[256](../256-circles/) for pure inputs. Whether 17 could suffice
remains open.

Use a single angular degree ℓ, f=P+iQ with real spherical harmonics
P,Q, and N the sphere mean of |f|². A reading is the mean of
(P Q′−Q P′)/N along a great circle oriented by its normal. The
same N applies to every reading. Assume exact values.

| Degree | Fixed directions needed for all loop magnitudes | Fixed directions sufficient |
|---|---:|---:|
| 1, p orbitals | 3 | 3 |
| 2, d orbitals | 10 | 10 |
| 3, f orbitals | At least 11 | 18 |
| ℓ≥4 | At least 4ℓ−1 | 8ℓ−6 |

All upper bounds also give signs. At degree zero all windings are
zero. For d orbitals ten are necessary even if the observer will ask
only about great circles. If the target circle is chosen **before**
the measurements, [255](../255-seven/) needs just seven. For p
orbitals every zero-free great circle has winding magnitude one.

## Why the rank matters

Each reading is linear in the normalized skew matrix
S=(P Qᵀ−Q Pᵀ)/N in any fixed basis. The matrix has rank at most
two. Its column plane and orientation give every defined winding by
256, with the zero matrix giving only zero windings. Two different
answers with identical readings would leave a nonzero matrix of rank
at most four invisible to the measurements.

The [converse](PLAN.md#the-exact-obstruction-for-fixed-directions)
also holds for fixed choices. Any such invisible matrix permits
two pure states with the same readings. At some point one state
has a simple zero and the other is nonzero. On a small circle around
that point their winding magnitudes are one and zero. Thus a yes
or no answer about winding on every loop already requires unique
recovery of S. In dimensions three and five every skew matrix has
rank at most four. This gives the sharp counts in the first two rows.

In general a rank-four skew matrix in dimension n=2ℓ+1 needs at
most 4n−11 independent parameters up to scale. By 256 a nonzero
matrix always gives a nonzero polynomial in the normal. Requiring
it to vanish at M generic directions imposes too many conditions
when M=4n−10. The [parameter argument](PLAN.md#why-fewer-than-all-coefficients-can-suffice)
works both for almost every tuple on the sphere and for almost
every tuple of real t values on the curve (1,t,t^{2ℓ}) for ℓ≥2.
The specific integer choices need their own test.

## How the 18-direction test works

For ℓ=3 the [measurement matrix](controls.csv) has rank 18.
Every invisible skew matrix is a linear combination of three basis
matrices. Rank four or less would force seven cubic polynomials
in those three coefficients to vanish. These are Pfaffians, whose
squares equal the determinants of the principal six-by-six blocks.

Multiplying the seven cubics by all monomials of degree two spans
all 21 degree-five monomials by the [rank test](ranks.csv). In
particular each coefficient to the fifth power would have to vanish,
so only the zero matrix is possible. The calculation uses a prime
modulus, 1000003. Nonzero minors there lift to nonzero rational
minors using the same pivots. This certifies the design for real
states.

After dropping the last reading, the remaining four unknowns give
a span of 42 dimensions out of 56 quintics. The certificate fails.
That deficit does not establish an ambiguity.

As a separate counterexample to arbitrary placement, take

    f₁=(x+iy)(4z²−x²−y²),
    f₃=Re[(x+iy)³]+i(5−2√6) Im[(x+iy)³].

Both give zero for every horizontal normal and 21/16 for the vertical
normal. Their equatorial windings are 1 and 3. Stretching the imaginary
part of the cubic by a positive factor keeps its winding while
reducing its mean by a factor of five.

## If each direction can depend on earlier readings

Even then, signed winding on all great circles requires at least 2ℓ
readings in the worst case, increased to **2ℓ+1 for odd ℓ**. The same
lower bounds hold for magnitudes on all loops. These are separate
bounds from the fixed-direction table.

Follow the directions that the strategy chooses when every answer
is zero. At a fixed real part P each zero response is one linear
condition on the imaginary part Q, always satisfied by Q=P.
Fewer than 2ℓ conditions leave an independent Q. A
[specific choice of P](PLAN.md#a-lower-bound-even-for-adaptive-choices)
ensures every such Q produces a nonzero winding on some great circle.
Conjugation then reverses that winding while preserving all answers.

Why one more for odd ℓ? With exactly 2ℓ conditions, append P to
the 2ℓ coefficient vectors of the conditions as columns of a square
matrix of size 2ℓ+1. A zero determinant still gives an independent
Q. For odd ℓ a half turn rotates the chosen P into −P. Each column
changes sign, so this odd-size determinant vanishes somewhere during
the rotation. All rotated copies of P retain the needed property.
The strategy follows the same branch throughout because every
reading there is zero.

## A further deduction after the plan was fixed

If P and Q are independent, two more measurements of **normalized
point intensity** suffice to recover the pure state up to overall
phase and normalization. Choose the points after finding the plane.
At the largest possible normalized area, no additional readings
are necessary.

Normalize N to one. Choose an oriented orthonormal basis u,v of the
recovered plane for the sphere mean inner product. Take the coefficients
of P and Q as the columns of a two-by-two matrix B. The known area
is s=det B>0. The intensity at r is

    |f(r)|² = zᵀ L z,      z=(u(r),v(r)),     L=BBᵀ.

We know tr L=1 and det L=s². Thus

    L = [ 1/2+a    b   ],      a²+b²=1/4−s².
        [   b    1/2−a ]

At s=1/2 this gives L directly. Otherwise each intensity, after
subtracting |z|²/2, is one linear equation for a,b with row
(z₁²−z₂²,2z₁z₂). A single such equation generally leaves two points
on the circle of possibilities. Two nonzero evaluation vectors
that are neither parallel nor orthogonal give independent equations.
To find them, choose a point where u is nonzero. Nearby v/u cannot
be constant on an open set by independence and analyticity. Pick
a second point close enough that the dot product remains positive
and with a different ratio.

Once L is known, any two choices of B with this L and the same
orientation differ by a right rotation. This is precisely an overall
phase. The deduction uses exact intensities with the same global
normalization as the current readings. It does not apply to a zero
skew matrix, which gives no plane.

## Checks

Run `python run.py 260` and
`python -B experiments/260-loops/check.py --replay --details`.
One calculation integrates the angular polynomials on the circle.
The other uses projected gradient products. Independent polynomial
and rank checks agreed. All planned ranks and controls passed.
There was no scoring pilot.

Rows named axis in [controls](controls.csv) use the integer
normalization of [256](../256-circles/PLAN.md#registered-checks).
The control rows use the real and imaginary parts of f₁ and of the
unstretched cubic, in that order. The means include the stretch.
The finite tests cover the examples and the explicit designs.
The general and adaptive results rely on the proofs above. There
is no uniform guarantee against measurement noise near a zero.
