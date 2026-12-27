# 254 · Can the phase turn twice when the mean angular momentum is zero?

The exceptional six planes in [247](../247-phaseviews/) leave two conjugate d orbitals indistinguishable. Compare them on other circles. We also ask how much directional angular momentum data would identify a turn when we cannot see the phase directly.

[Xu and Wu, *Orbital-active Dirac materials from the symmetry principle*, section 3](https://link.springer.com/article/10.1007/s44214-022-00025-7) discuss a vanishing dipole and a magnetic octupole in the complex E_g doublet. Equations (4) and (5) motivate the test. The sentence between them uses a rank-two subscript alongside rank-three terminology. We fix the operator and signs below and derive all constants independently. We use the shared angular functions only. There is no lattice, spin response, magnetic field or measurement of a material here.

## What is measured

Use the [141 model](../141-atoms/PLAN.md#physical-inputs) at any shell n≥3 restricted to a **pure** orbital with ℓ=2. Factor out the common radial function at a radius where it is nonzero. The angular wave on the unit sphere is

    f(r) = rᵀ U r + i rᵀ V r

for real symmetric trace-free matrices U,V. Use sphere average as inner product, with N the average of |f|². All expectations and currents below include division by N. This convention gives unit mean intensity. A convention with integral one uses an additional factor 1/(4π) for the local intensities and currents. Radial weight and any physical current prefactors must be divided out before using the formulas.

Use units with ℏ=1, L=−i r×∇. For an oriented orthonormal frame (u,v,n) write r(θ)=u cos θ+v sin θ. The three observables on that great circle are

* W, the change in continuous phase over a full traversal divided by 2π, undefined if f vanishes anywhere on the circle.
* J(θ)=Im(conj(f) ∂_θ f)/N and its circle average A(n).
* The moments of L_n=n·L in the **whole state**. We compare them with A and W. Each expectation assumes reproducible preparations.

We predict two turns on some circles and none on others for one orbital with zero dipole. A second test asks whether even the complete distribution of L_n can miss the difference. A third uses several directions to predict W from moments even for states outside this doublet. The constructions below come from algebra and the example of 247. No numerical pilot was used.

## Three numbers determine the current

Write [a,b]=Im(conj(a)b). The trace is f=c+p cos(2θ)+q sin(2θ), where p is half the difference of the two diagonal entries on the plane and q the off-diagonal entry of U+iV. Then

    J(θ)=A+B cos(2θ)+C sin(2θ),
    (A,B,C)=2([p,q],[c,q],−[c,p])/N,     H=√(B²+C²).

Predict W=2 sign(A) for |A|>H and W=0 for |A|<H. Indeed for A≠0 the trace describes an ellipse twice. The coordinates of its center in the (p,q) basis are (B/A,C/A). The center displacement puts the origin inside, on, or outside the ellipse according as H is below, at, or above |A|. Its orientation is the sign of A. For A=0<H the trace lies on a line missing the origin and retraces its path. At |A|=H>0 the trace passes through zero. For A=H=0 the current alone is inconclusive. Either a nonzero constant or cos(2θ) can occur. Thus, away from these equalities, **strictly one sign of the current all around the circle** is the criterion for a nonzero winding.

For this ℓ the mean satisfies

    A(n)=(5/8)⟨L_n³−L_n⟩.

Rotate the coordinates so n is the z axis. The five orthogonal eigenfunctions are (x±iy)², (x±iy)z and x²+y²−2z² with eigenvalues ±2,±1,0 respectively. Their squared norms are 8/15, 2/15 and 4/5 respectively. These follow from the spherical averages of x⁴ and x²y², which are 1/5 and 1/15 by integration in one coordinate and expansion of (x²+y²+z²)². The ±1 waves disappear on this equator and m=0 contributes nothing to the mean current. Each m=±2 contributes (15/8)m times its probability. The polynomial (5/8)(m³−m) has exactly these five weights.

## What several directions add

Extend A homogeneously to a cubic on all vectors by using ⟨L_n³−|n|² L_n⟩ in the last formula. With K=U(|n|²I−nnᵀ)V−V(|n|²I−nnᵀ)U, it is also

    A(n)=(n_x K_yz+n_y K_zx+n_z K_xy)/N.

Indeed on the z axis K_xy is the commutator entry of the two planar blocks and equals 2[p,q]. Rotation and homogeneity give the general formula. With derivatives of this cubic evaluated at (0,0,1), we predict

    B=−(A_xx−A_yy)/6,      C=−A_xy/3.

To verify, take the real basis D=x²−y², E=2xy, F=2xz, G=2yz, R=x²+y²−2z². Multiply the proposed equalities by N. Both sides are alternating bilinear functions of the two real fields. Only (R,D) and (R,E) can contribute. A pair with one of F,G is odd under a half turn about z and has no planar second derivatives there. The pairs (F,G) and (D,E) are invariant as alternating pairs under rotations about z and give no difference or mixed derivative. On (R,D) the numerator of A is 6 n_x n_y n_z and the numerator of J is −2 sin(2θ). On (R,E) they are 3(n_y²−n_x²)n_z and 2 cos(2θ). This proves both formulas.

Consequently **seven directions suffice** for a chosen target circle. Use its own normal as z and six normals equally spaced in azimuth at common height h, 0<h<1. Average opposite azimuths in pairs. For φ=0,π/3,2π/3 set e_φ=(cos(2φ),sin(2φ)). The pair means satisfy

    P_φ = common term − (3/2) h(1−h²) (B,C)·e_φ.

This is the exact even part of a cubic in the transverse coordinates. Using Σ e_φ=0, Σ e_φ e_φᵀ=3I/2 recovers (B,C). At h=1/√3 the scale (3/2) h(1−h²) is maximized and

    (B,C) = −(2/√3) Σ P_φ e_φ.

If each of the seven means has absolute error at most ε, the error norm in (B,C) is at most 4ε/√3. A convex function on the box of three pair errors takes its maximum at some corner, and the signed sum of the three e_φ has maximum norm two. A margin ||A|−H| greater than (1+4/√3)ε ensures the classification survives. The same condition on reported values certifies the classification of the true values. Errors are specified after converting moments to A. We claim optimal tilt only for this particular contrast in this design. No overall direction minimum is asserted.

## All pure d orbitals with zero mean vector

By the same fourth moments, ⟨L_z⟩=8(UV−VU)_xy/(15N), with cyclic analogues. Hence zero dipole means that U and V commute. Diagonalize U and then V within each eigenspace of U to get a common orthonormal frame. Choose its signs for positive orientation. When U,V are proportional, or one vanishes, the field is real after a phase shift. Its winding on every nonnodal circle is zero. Otherwise, after a common complex rescaling, every zero-dipole field has the form

    P=x²−y²,     Q=y²−z²,     f=P+(a+i b)Q,     b≠0.

In this principal frame, with O the average of all six ordered products of L_x,L_y,L_z, predict

    N=4(1−a+a²+b²)/15,
    A(n)=−3 b n_x n_y n_z/N,
    ⟨O⟩=−3b/(1−a+a²+b²).

The first two are substitutions into the fourth moments and K. For the third compare the coefficient of n_x n_y n_z in the moment formula with six times the symmetrized expectation, including the factor 5/8. The projection and tensor conventions of the cited article are unnecessary.

There are eight simple zeros at the unit vectors proportional to (±1,±1,±1). With the outward orientation the local index is sign(bxyz), from r·(∇P×∇Q)=12xyz. The winding equals the sum of the indices in the hemisphere n·r>0 if the circle avoids them. Indeed delete small disks around the nodes. The phase differential Im(df/f) is closed on the remaining hemisphere, so its outer integral is the sum around the holes. In the positive octant the strict triangle inequalities on n_x,n_y,n_z put the +++ node and the three nodes with one minus sign in that hemisphere. With one coordinate dominant, four nodes sharing its sign give cancelling indices. Reflection of one coordinate reverses the index. Thus predict

| Condition on the three absolute components of a normal | W |
| --- | --- |
| Each smaller than the sum of the other two | −2 sign(b n_x n_y n_z) |
| One larger than their sum | 0 |
| One equal to their sum | Undefined |

A nonzero ⟨O⟩ sets the sign in a given principal frame inside the turning regions. The magnitude is not fixed by these regions. For P±iQ in 247 the values are ∓3/2. For x²+ω y²+ω² z² with ω=(−1+i√3)/2 and its conjugate, a=1/2, b=±√3/2 and the values are ∓√3. For a rotated orbital apply the rule to the normal expressed in its principal frame. A laboratory component alone need not locate the regions.

## Exact tests and failure conditions

Use rational arithmetic, recording coefficients of √3 separately. Both implementations must check all tests. Orient by the right-hand rule. Keep both signs of each normal. No input files.

1. On the ten pairs of distinct real basis functions in the order D,E,F,G,R, take the earlier as real part and the later as imaginary part. Compute the dipole and the homogeneous cubic from the differential operators. Compare with the two matrix formulas. Check cubic equality at all nonzero vectors with entries 0,1,2,3, which suffice by interpolation in each variable. Compute the seven means from the cubic and recover both coefficients of the current. Compare with direct restriction to z=0. Save N, dipole components, ⟨O⟩ and A(z),B,C in `moments.csv`. Include P±iQ, the two ω states, and each rotated by the proper rotation with rows (3,−4,0),(4,3,0),(0,0,5) divided by five. Check the zero dipoles and the principal-frame octupole values. Predict a factor −7/25 for the rotated laboratory ⟨O⟩.
2. Check the eight indices and enumerate primitive integer normals in [−6,6]³ excluding zero. Use both frames for all four diagonal states. Compare the hemisphere index sum and node count against the triangle test, then compare the strict current criterion independently. The positive scalar multiplying a given current and its overall sign can be factored out. On the boundary verify |A|=H and the zero sites. Include the six planes of 247. Predict two turns on between 25% and 55% of the nonnodal grid directions in each frame, counting either sign. This is a grid prediction only. At the laboratory normal (1,1,1) predict two turns before rotation and none after, with nonzero mean current in both frames. At (3,1,1) predict nonzero mean current and zero winding before rotation. Keep the signed counts and failed predictions by frame and state in `normals.csv`.
3. For a false control compare

       f=2(x+iy)²+(x−iy)²+2R,      g=2(x+iy)²+(x−iy)²+2iR.

   Include both in `moments.csv`. Predict identical full distributions of L_z, mean vectors and A(z). At z=0 their traces are 3 cos(2θ)+i sin(2θ) shifted by 2 or 2i. Predict W=2,0 respectively. Check the seven-mean margin at ε=1/10 for both. Check all 128 corners of the reading-error box for the coefficient error bound, requiring equality somewhere. Test h=1/2 and 2/3 as controls against the proposed tilt. For equalities test R and D separately at z=0. Both give identically zero J but only the latter has a node. Keep the comparisons in `controls.csv`.

Any failed identity withdraws the corresponding inference. Report count or margin misses separately. The tests use a pure d state, exact orientations, calibrated currents or expectation values and a known angular model. They give no guarantee for mixed states, additional partial waves or finite samples drawn from a distribution of measurement outcomes.
