# 261 · Can all five probabilities along three axes decide one turn?

Consider one pure d orbital in the [254 model](../254-octupole/). Each axis gives the **whole distribution** of its angular momentum component. At the five possible outcomes m=−2,…,2 we know the probabilities exactly. The observer wants to know whether the phase winds around one specified great circle, called the target. Assume it is zero-free. The target axis is its normal. All axes are fixed in advance.

[Study 255](../255-seven/) showed that the first and third moments alone work at four well-chosen axes, including the target. Can the even moments save a direction? We predict **no for any three-axis design that measures the target itself**. The two extra axes can span a plane containing the target axis, a plane perpendicular to it, or a plane at any intermediate angle.

We leave three axes all distinct from the target open. Both candidate fields must be normalized, agree in all supplied probabilities and stay nonzero on the target. One must give two turns in magnitude, the other zero. Repeated axes, including sign reversal with relabeled outcomes, add no information. A design with fewer distinct axes can be extended before constructing an ambiguity.

[Hofmann and Takeuchi](https://arxiv.org/abs/quant-ph/0310003) study complete reconstruction of a spin density matrix. [Amiet and Weigert](https://arxiv.org/abs/quant-ph/9809018) discuss generic pure states using three directional measurements. [Carmeli and coauthors](https://arxiv.org/abs/1504.01590) discuss distinguishing all pure states with arbitrary orthonormal bases. We ask about a single yes or no answer with angular momentum bases, including exceptional pure states. No novelty claim is intended. The common mathematics is the five-dimensional angular representation. We do not assume a physical instrument for the orbital. Our test cases come from algebra and 254–256. There was no scoring pilot.

## Five probabilities and the winding

Write f=rᵀMr for a complex symmetric trace-free three by three matrix M. In a positive orthonormal frame with the third axis along the reading direction use

    D=x²−y²,   E=2xy,   R=x²+y²−2z²,   F=2xz,   G=2yz,
    f=pD+qE+r₀R+uF+vG.

Thus r₀=−M₃₃/2, p=(M₁₁−M₂₂)/2, q=M₁₂, u=M₁₃, v=M₂₃. In units of 2/15 of the sphere average, the five squared amplitudes before normalization are

    m=0       6|r₀|²,
    m=±1      |u∓i v|²,
    m=±2      |p∓i q|².

Indeed D±iE and F±iG have the corresponding azimuthal factors and squared norms 8/15. R has squared norm 4/5. Divide by the sum to get the probabilities. For either pair of complex coefficients a,b it suffices to match |a|²+|b|² and [a,b]=Im(conj(a)b). An omitted sum follows from all the other sums and the total norm.

The trace is r₀+p cos(2θ)+q sin(2θ). By [254](../254-octupole/PLAN.md#three-numbers-determine-the-current), the discriminant

    D₀=[p,q]²−[r₀,p]²−[r₀,q]²

is positive for two turns and negative for none, with equality left out. Either strict sign guarantees a zero-free trace. We can use unnormalized states of equal norm in all comparisons.

## A tilted target

Put the other axes in the yz plane and take the target t=(s,0,c) with s,c>0 and s²+c²=1. Let S reflect x. Compare f to conj(f(Sr)). A reflection reverses the circle orientation when it carries a frame to the new normal. Conjugation reverses each azimuthal frequency. Together they give the original probabilities at the reflected normal and preserve winding magnitude there. Thus the two fields agree on every axis in the yz plane.

At t it remains to compare f at t and St. A half turn about z sends one axis to the other. Equivalently use the two matrices M_σ below with σ=±1, both at t. Here M₊ defines f. Use real parameters H>0,K,X, and put

    U=sc,     δ=2c²−1,      τ=(c⁴−δ²)/(3c⁴),      δλ=UX,
    l=λ+i(Kλ/H+δU/c⁴),     Q=−X/H−K+iH,           h=H+iK.

When δ=0 take X=λ=0. Set the symmetric entries to

    M_xx=c²l+2iτU,       M_yy=l−2M_xx,        M_zz=−M_xx−M_yy,
    M_xy=sQ,              M_xz=σ,               M_yz=σc h.

Use the target frame (c,0,−s), (0,1,0), t. Its coefficients are

    r₀/U=−σ−iτ,   p/U=X−σ+i(KX/H+1),   q/U=Q−σh,
    u=U l+σδ,     v=s²Q+σc²h.

The middle probability is unchanged. In |u|²+|v|² the terms linear in σ cancel by δλ=UX and Re(conj(Q)h)=−X. In [u,v] they cancel by [U l,c²h]=−δs²H. The total norm is fixed by rotation. Dividing the remaining brackets by U² gives

    [p,q]/U²   = A = X(H+1/H+K²/H)+K(2+X²/H²),
    [r₀,q]/U²  = K(1−τ)−τX/H−σH(1+τ),
    [r₀,p]/U²  = τX−σ(1+KX/H+τ).

Thus every probability matches. For d_σ=D₀/U⁴ the difference is

    d₊−d₋=4K[H(1−τ²)+τ X²/H].

At δ=0 take H=K=1. This gives d_σ=σ16/9. Otherwise choose H with 1+H²>τ² and X sufficiently large and positive. At K=0 both discriminants equal

    (1+H²)[X²(1+H²−τ²)/H²−(1+τ)²]>0.

The quadratic A in K has negative real roots since its discriminant has positive leading term X⁴/H⁴. At the root nearest zero the average of d₊,d₋ is at most −τ²X²−H²(1+τ)²<0. Choose a K strictly between this root and zero where the average vanishes. The difference factor in brackets is nonzero at all sufficiently large X, including τ=0. This yields opposite strict signs.

## A perpendicular target

Put the target along z. After choosing signs and rotating the axes in the xy plane, the other normals are (l,±m,0), 0<m≤l, l²+m²=1. In this section m denotes a coordinate. Set C=l²−m², S=2lm. For C>0 take unit complex phases P=−C+iS and Z=exp(iχ) with

    4(C−m⁴/C) sinχ = 3S cosχ.

Such a phase exists even when C=m². Put k=σ+i√2 with σ=±1 and use

    f_σ = R + P(D+kE) + P Z (2m F + k C G/m).

On z all five probabilities match directly. The discriminants are σ 2√2 C S.

On (l,t m,0) with t=±1 use the transverse axes (−t m,l,0), (0,0,1). The five coefficients are

    r₀=−[1+P(C+t S k)]/2,
    u=P(−t S+Ck),       v=P Z(S+t C k),
    p=[3−P(C+t S k)]/2, q=P Z(−2t m²+l C k/m).

In |r₀|² the linear term in σ vanishes by Re P=−C. For |u|²+|v|² the cross terms cancel, and conj(u)v depends only on |k|² and conj(k)−k. For the remaining bracket use

    [2p,q] = Im[ Z (3P−C−t S conj(k))(−2t m²+l C k/m) ].

The coefficient of σ in this expression is

    (l C/m)[−4(C−m⁴/C) sinχ+3S cosχ]=0.

This proves equality, including the sum for the last pair.

For C=0 take the two extra normals along x and y. Use f_σ=(R+D)/2+σ E+i(R+2E). On x and y the changing term is alone in the absolute-frequency-one sector and its amplitude has fixed magnitude. On z the real coefficient p=1/2 gives the same [p,q]=1 for both, while r₀=1/2+i and q=σ+2i give [r₀,q]=1−σ. The discriminants 3/4 and −13/4 have opposite signs.

## A coplanar target

Rotate the target to x and write the three normals as (cos θ,sin θ,0) for θ=0,α,β. We may choose the signs and order so that c=cos α>0 and s=sin α≠0. The axes are distinct up to sign, so sin β≠0 as well.

In the basis (D,E,R,iF,iG) write the complex coefficient vector as a+i b with real vectors a,b and put X=aaᵀ+bbᵀ. On any of these axes the transverse frame is (−sin θ,cos θ,0), (0,0,1). Each frequency amplitude is a real linear combination of the five coefficients, up to a fixed complex factor. Its squared magnitude therefore depends linearly on X.

We construct a nonzero difference of two such matrices that kills every reading. Put

    A=(c,s,−c),   B₁+B₃=1,   B₂=−c/s,   B₁ cos(2β)+B₂ sin(2β)+B₃=0,
    S=ABᵀ+BAᵀ = [ P   q ] ,   T=−2(r I + [ q₁   q₂ ] ),   L=diag(S,T).
                 [ qᵀ  r ]                 [ q₂  −q₁ ]

The first block P is two by two. We have tr P=r, so the physical norm difference tr P+3r+tr T vanishes. With d=(cos(2θ),sin(2θ)), the m=0 contrast is proportional to dᵀPd+2q·d+r. It vanishes since (d,1) is orthogonal to A at 0,α and to B at β. The absolute-frequency-one sum has contrast proportional to

    tr P−dᵀPd + (cos θ,sin θ) T (cos θ,sin θ)ᵀ = −(dᵀPd+2q·d+r).

Both signed splits have zero contrast by the vanishing mixed block. This proves every probability contrast is zero.

The form L has two positive, two negative and one zero eigenvalue. Indeed A,B are independent, and |q|²−r²=(sB₃−c²/s)²+c²>0, so T is indefinite. On the target write the trace as r₀+p cos(2θ)+i g sin(2θ), identifying each complex scalar with its two real coordinates. In terms of the five coefficients these three scalars are the linear forms

    r₀=−(first+third)/2,    p=(−first+3 third)/2,    g=fifth.

The restriction of L to the three forms is

    [ 0  d  0 ]
    [ d  e  0 ]      d=c,  e=2c(1−4B₃).
    [ 0  0 −e ]

Their images modulo the radical of L are independent because d≠0 and T is nonsingular. If e<0 replace L by −L, negating d,e.

Now specify two drawings of the three vectors in the complex plane. We require the difference of their matrices of dot products to equal the displayed three by three form. In either drawing the discriminant is

    (p·g)²−(r₀·g)²−det(r₀,p)².

* For e>0 take b²=a²+e with a>0,b>0, and a²<m<b². In the two drawings let

      r₀=r₀′=(√m,0),   g=(0,a),    g′=(0,b),
      p=(n/√m,1/a),     p′=((n−d)/√m,1/b).

  Solve (2nd−d²)/m+1/a²−1/b²=e for n. The discriminants are 1−m/a² and 1−m/b². Their signs are opposite.
* For e=0 take g=g′=(0,r), r₀=r₀′=(u,b/r), p=(v,a/r), p′=(−v,a/r) with 2uv=d and a>b>0. Choose positive r with r² strictly between (ua±vb)²/(a²−b²). The discriminants are a²−b²−(ua∓vb)²/r², again of opposite signs.

To extend the drawings to full states, equip the four coordinates of a paired row with the form diag(1,1,−1,−1). In each construction the three paired rows are independent. This follows from the nonsingular restricted form when e>0 and by direct inspection when e=0. Thus the three original forms modulo the radical map isometrically to these rows. For e>0 the one remaining orthogonal direction has the same sign in both spaces, so rescale it to complete the isometry. For e=0 first remove the nondegenerate plane of r₀,p by orthogonal projection. In the two-dimensional complement g is nonzero null. Pick a partner with pairing one against g and subtract half its squared length times g to make the partner null too. This completes matching bases.

Map the five original coordinate forms through this isometry after taking the quotient. The first two coordinates of each image supply the real and imaginary parts of the first state's coefficient, and the last two those of the second. The difference of the two resulting matrices of dot products is L. The two states therefore have equal physical norms and identical probabilities on the three axes. Neither is zero, so one common normalization suffices.

## Exact tests

Use rational operations and positive square roots represented by formal generators. No data files are needed. Test the following fixed cases in two independent implementations.

1. For the tilted formula use c²=1/100, 1/8, 1/4, 1/3, 49/100, 1/2, 51/100, 3/4, 99/100. Besides t check y, z and (0,3,4)/5, comparing the actual reflected-conjugate pair in fixed laboratory axes. The set includes δ=0, τ=0 and τ=−1. At δ≠0 take H=2+|τ|. Start X at one and double until both d at K=0 are positive, the difference factor is nonzero and A at its minimum is negative. Predict success in at most 40 doublings. Bisect in K from the minimum point of A to zero. At each midpoint stop if d signs are strictly opposite. Otherwise move the left endpoint to the midpoint when A≤0 or the mean d is nonpositive. Move the right endpoint in every other case. Predict success by 200 iterations. For δ=0 use the explicit choices above.
2. For the perpendicular case use m²=1/100, 1/5, 1/3, 49/100, 1/2. At C>0 take Z in the direction of the complex number 4(C−m⁴/C)+3i S. Check the individual probability matches at z and both tilted equatorial axes. Include the case C=m², where Z is purely imaginary, and the orthogonal construction.
3. For the coplanar case take all ordered distinct pairs of cotangents cot α,cot β from {−2,−1,−1/4,0,1/4,1,2}, skipping cot α=0. Use A divided by c in S for these tests so d=1 before the possible sign change. Compute L, require the inertia above, and test all five individual squared-amplitude contrasts on all three axes. Include both signs of e before the change and the exceptional e=0. For e>0 choose a=1, b²=1+e, m=1+e/2. For e=0 choose u=r=b=1, v=d/2, a=2. Check the entire projected difference and both discriminant signs. These checks use L directly for the probabilities and test the extension hypotheses. Existence of the full coefficient vectors in this branch follows from the basis argument.
4. As controls expect K=0 at each chosen X in the tilted search to leave two turning states. Set Z=1 in each nonorthogonal perpendicular case and predict that at least one probability no longer matches. In the coplanar tests drop T and predict failure of at least one unnormalized probability comparison per case. The latter deliberately changes the norm calculation too. Record all misses.

Save per-axis checks of the five contrasts and the discriminants in `sectors.csv`, with parameters and controls in `controls.csv`. The second implementation must reconstruct the matrices or linear forms and test the comparisons directly. Any missed finite search is a separate forecast failure. Any error in the paired probabilities, opposite strict signs, normalization or coverage of the geometry cases withdraws the dependent sharp count. These are claims about exact probabilities supplied for identical preparations, with no statistical error model.
