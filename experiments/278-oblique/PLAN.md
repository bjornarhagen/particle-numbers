# 278 · Starting at an oblique axis

Fix a target great circle. Suppose the first full angular probability distribution of a normalized pure d orbital is measured on an axis making an angle β with the target normal, where **0<β<π/2** after axis reversal. The second such axis may depend arbitrarily on this first list. Promise a zero-free target circle.

Predict that two distributions cannot guarantee even |W|. More precisely, write c=cos β, s=sin β and r=c/s. Take the first list proportional to

    (1,r²,ε²,ε²,ε²)

in order +2,+1,0,−1,−2. For each fixed β we predict that **every sufficiently small positive ε works for every second axis**. At each choice of that axis, two normalized pure states give exactly the same two lists and different magnitudes, 2 and 0. The states may depend on that choice. We give no numerical ε ceiling or noise bound.

[273](../273-twoaxes/) treats the first axis parallel to the target. A perpendicular start is a separate problem. The procedures here use labelled distributions on identical copies, up to global phase of the state. There is no claim about general quantum measurements or probabilities of correct guesses.

## The target splits at two phase values

Take the first axis to be z and the target normal (s,0,c). In the [270 basis](../270-dipole/PLAN.md#coordinates-and-the-ellipse) use coefficients

    (1,r exp(iφ),ε₂ exp(iθ₂),ε₃ exp(iθ₃),ε₄ exp(iθ₄)).

Divide by the norm when measuring. Write θ₁=φ, θ₀=0. Keep the small real coefficients ε_j independent at first. Use the target frame (cX,Y,−sX) with X²+Y²=1. At ε_j=0 the field factors as

    (cX+iY) [(c+2rs exp(iφ))X+iY].

The first factor winds +1. The second winds +1 if cos φ>−1/2 and −1 if cos φ<−1/2. At φ=±φ★, φ★=2π/3, the second factor vanishes on a single real projective direction. The target field has degree two, so each such direction represents its two opposite points.

Use X=1 as a chart, writing Y for the ratio Y/X. Divide the field by w=c+iY. At either event w=−2rs exp(iφ). The imaginary part of the quotient has Y derivative 1, the real part has φ derivative −2rs sin φ and Y derivative zero. Thus the only nodes for small ε_j are on two smooth periodic sheets

    φ=φ₋(θ₂,θ₃,θ₄),     φ=φ₊(θ₂,θ₃,θ₄)

near −φ★ and φ★. The implicit function theorem gives uniqueness uniformly on the compact phase torus, and compactness away from these neighborhoods excludes other zeros including X=0. The sheets are interchanged by negating the phases and reflecting Y. Their complement has two regions U (between them across φ=0) and V (through π), with the same winding counts as at zero perturbation by continuity. The sheets have phase measure zero.

## Outside the common meridian

Let the second azimuth be α relative to the plane of the first and target normals. On the family θ_j=jψ, the indicator H(ψ) of U is even. For small equal ε_j=ε its first Fourier coefficient stays nonzero by dominated convergence from the indicator of cos ψ>−1/2. The curve meets the nodal sheets only at isolated points, since the unperturbed intersections are transverse and the sheets converge smoothly.

The two lists are unchanged by ψ↦2α−ψ. Indeed a rotation about z by −α puts the second axis in the real meridian. This changes θ_j to θ_j−jα, up to global phase. Conjugating the coefficients then leaves both lists unchanged because the two bases there have a real transition matrix. If the winding magnitudes always agreed, H would have period 2α almost everywhere by evenness, impossible by its first Fourier coefficient unless α=0 modulo π. This argument works simultaneously at all noncoplanar azimuths. If the second axis just repeats or reverses the first, both open regions give identical lists already.

## On the common meridian

Use real meridian rotations O as in 273, now orthonormal. Take the signed tilt τ in [−π/2,π/2], δ=sin τ and l=cot τ when τ≠0. With index j=0,…,4,

    O_ij=M_ij(t) √(binom(4,j)/binom(4,i))/(1+t²)²,    t=tan(τ/2).

Write a=(1,r,ε₂,ε₃,ε₄). The second data before dividing by Σ a_j² are

    F_i=|Σ_j O_ij a_j exp(iθ_j)|².

Use any four independent affine coordinates G of these five readings subject to their fixed sum. [273](../273-twoaxes/PLAN.md#why-a-nonzero-integral-forces-a-pair) shows that finding any polynomial h with

    ∫_U h(G) det(D_θ G) dφ dθ₂ dθ₃ dθ₄ ≠ 0

forces overlap of the two colors in observation space. The reason is that polynomial-weighted signed volume cancels on the full torus, by periodicity. Polynomials approximate continuous functions on the compact box of readings. Thus the signed measure on the data is zero, including on the measurable image of U. Disjoint readings from V would imply cancellation on U itself. We use normalized averages for θ₂,θ₃,θ₄ and ordinary integration in φ.

### Near repetition · rescale before taking the limit

Let q_k=√(k(5−k))/2 for k=1,…,4. Use

    G_k=−Σ_{i<k}(F_i−a_i²)/(2 q_k δ).

For δ≠0 these are invertible affine coordinates. They extend smoothly through τ=0. Indeed O=I+τK+O(τ²) with K_{k,k−1}=q_k=−K_{k−1,k}, other entries zero. The limit is

    G_k=a_{k−1}a_k cos(θ_k−θ_{k−1}).

Take h=1. The integral is smooth in τ and ε_j up to and across zero by the smooth boundary formulas. It vanishes if any ε_j=0 because that phase drops out of the readings. It is even in each ε_j by shifting θ_j by π. Thus it is ε₂² ε₃² ε₄² times a smooth function. This follows by Taylor's integral formula in each variable, preserving evenness in the others.

At τ=0 the determinant is

    r² ε₂² ε₃² ε₄ sin φ sin(θ₂−φ) sin(θ₃−θ₂) sin(θ₄−θ₃).

To obtain the remaining coefficient, differentiate the integration limits in ε₄ at the origin. On the top sheet the extra term in the quotient is exp(iθ₄) conj(w)²/w, with conj(w)²/w=−2rs at φ★. Thus

    ∂φ₊/∂ε₄=−cos θ₄/sin φ★.

The middle two phase averages of the last three sines give −sin(θ₄−φ)/4. The remaining θ₄ average with the boundary derivative gives −sin φ★/8 on top. The bottom contributes the same after subtracting. The smooth quotient therefore takes the value

    −r² sin φ★/4

at τ=0, ε_j=0. By continuity one neighborhood of τ=0 and sufficiently small ε works, with repetition itself already handled directly. No error estimate involving ε/τ is used.

### Away from repetition · use the two nodal sheets

At δ≠0 every O_{i0} is nonzero. For j=1,…,4 take

    Y_j=(1/2) Σ_i O_ij F_i / O_{i0}.

The omitted Y₀ is half the fixed sum. This is an invertible change. Write e_j for the four coordinate vectors. With L_z diagonal 2−j and L_x tridiagonal with off-diagonals q_k, rotation gives Oᵀ L_z O=cos τ L_z−δ L_x. Reading its first column gives

    O_{i1}/O_{i0}=(2 cos τ−(2−i))/δ,
    Oᵀ diag(O_{i1}/O_{i0}) O = L_x + diag(j l) = Q.

Use the block of Q on 1,…,4 below. At ε_j=0, ∂Y/∂φ=−r sin φ e₁. Both sheets have the same constant Y★ there.

Consider first derivatives of Y−Y★ on the top sheet in the weak complex amplitudes ε_j exp(iθ_j). At fixed φ the contribution for each j=2,3,4 is

    X_j e_j + B_j Q e_j,
    X_j=ε_j cos θ_j,    B_j=r ε_j cos(θ_j−φ★).

The motion of the nodal sheet adds −(h_j X_j+k_j B_j)e₁. To see this, evaluate the last three basis functions divided by w at the event,

    A₂=−√(2/3) s(1−2r²) exp(−iφ★)/r,
    A₃=−2s exp(−2iφ★),
    A₄=−2rs exp(−3iφ★).

The φ adjustment is ε_j Re(A_j exp(iθ_j))/(2rs sin φ★) by the real equation. Multiplying by ∂Y/∂φ gives

    h=(0,1,−r),    k=(√(2/3)(1−1/(2r²)),1/r,0).

Use the new basis v₁=e₁, v₂=e₂, v₃=e₃−e₁, v₄=e₄+r e₁. The two columns for X_j,B_j are v_j and Qe_j−k_j e₁. Subtract j l times the first column from the second. With q=√6/2, the resulting second columns are

    D₂=q v₃+A v₁,        A=√(2/3)(2+1/(2r²)),
    D₃=q v₂+v₄+B v₁,     B=3l−r−1/r,
    D₄=v₃+C v₁,          C=1−4rl.

This subtraction preserves the oriented area of each pair. In terms of the original weak Cartesian coordinates ε_j(cos θ_j,sin θ_j), the column pair has area tensor r sin φ★ times v_j∧D_j.

### Two explicit weights

Let z be coordinates of Y−Y★ in the v basis, and Mz=(z₁,z₂,z₄). Try Lz=z₃ and Lz=z₂+z₃. Use G=(Lz,Mz) with h=(Lz)². These are two invertible choices of data coordinates. Integrate on U by the primitive

    (Lz)³ d(Mz)₁∧d(Mz)₂∧d(Mz)₃ / 3.

This gives the top-sheet integral of (Lz)³ det(D_θ Mz)/3 minus its bottom counterpart, using only the three weak phases as parameters. The bottom value is the negative of the top since the readings there are the top readings at negated phases.

At equal ε the leading order is ε⁶. All six factors vanish at ε=0. Write the linearized z on the top sheet as ε times the sum of three curves Z_j=p_j cos θ_j+d_j sin θ_j. The coefficient for the top is

    2 det[ M ⟨ (L Z_j) Z'_j ⟩ ]_{j=2,3,4}.

Indeed each derivative column has zero average, forcing each factor label once in the cubic, with 3!/3 permutations after the primitive. Each average equals ((L p_j)d_j−(L d_j)p_j)/2, hence equals

    (r sin φ★/2) [(L v_j)D_j−(L D_j)v_j].

In these expressions v_j denotes the unit vector in its own basis. After removing the common positive factor 4(r sin φ★/2)³ for the two sheets, the ε⁶ coefficients are the two determinants

    −q B,    −q(A+B).

Since A>0 they cannot both vanish. Either one alone can fail. In particular B=0 at l=(r+1/r)/3.

For each fixed r and the complementary closed tilt intervals outside the near-repetition neighborhood, every division above is bounded. The Taylor expansions on the sheets hold uniformly with the needed first phase derivatives by smoothness on a compact set. At least one determinant has magnitude ≥qA/2, so the leading orders give a nonzero weighted integral uniformly for small enough ε. Together with the other two cases this leaves no tilt available to an adaptive second setting.

## What prompted the tests

These are analytic predictions without a new numerical pilot. The determinant approach follows the independently replayed [273](../273-twoaxes/) test. Its failed first-moment probe suggested looking for separate weights that can fail individually. The two-mode factorization sets φ★ to a convenient fixed angle. The uniform small-tilt limit and the paired weights are separate checks because the affine coordinates in the latter divide by O_{i0}.

## Planned arithmetic and rejection

Use two standard-library implementations with no inputs. Save `planes.csv` for the determinants, and `controls.csv` for ancillary tests. Work over rationals with exact radicals. Compute the oriented determinants in units of the common factor above.

1. At r=1/8,1/2,1,2,8 and l=−3,−1,0,1,3,(r+1/r)/3,(r+1/r−A)/3, predict the stated −qB and −q(A+B) and the separation qA. Include both individually blind choices. Verify the top-sheet coefficient once from the first-order boundary columns and once by extracting the constant angular coefficient from the full cubic and determinant. Check the bottom sign, using the negated angles. Check the moving-sheet adjustment by evaluating the physical basis with s scaled to 1 and c to r by homogeneity. Verify the change to X_j,B_j on both Cartesian components.
2. At signed t=±1,±1/2,±1/8,±1/64, verify orthogonality, rotation, O_{i0}≠0 and the Q identity. Compare the signed-tilt derivative at zero with K and verify the adjacent products for the cumulative readings. Check the basis factorization, simple nodal derivative and both strict orientations at φ=0,π for each r.
3. Verify the −r² sin φ★/4 small-tilt coefficient using exact angular averages. Negative controls should give zero if the ε₄ motion is removed or if both sheets are incorrectly added with the same sign. Verify loss of the first mode of the limiting indicator if its period is artificially reduced to π by adding the translate through π.
4. Preserve all misses. Incorrect sheet signs, rotation conventions, the orientation of the primitive, a failure of either uniform limit, or a common blind angle invalidates the dependent proof. Finite checks test identities and exposed degeneracies. The quantifiers over all angles and sufficiently small ε depend on the analytic argument. No claim at either endpoint β=0,π/2 follows from these formulas.
