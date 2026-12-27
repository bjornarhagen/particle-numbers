# 265 · Three coplanar axes with a target chosen anywhere

Measure all five angular momentum probabilities on each of three
fixed axes in a plane. Use the pure d orbitals and normalization of
[261](../261-outcomes/). For **every** target great circle we predict
two states giving exactly the same probabilities on all three axes.
Both are zero-free on the target. One has winding magnitude two there
and the other zero. The target need not have been measured.

If the axes repeat up to orientation, complete them with distinct
axes in the plane. A measured target is covered by 261. The proofs
below concern all other targets. Together with the separate
[noncoplanar study 264](../264-offaxis/) this would make the
four-axis construction of [255](../255-seven/) sharp even when all
five probabilities are available. We make no adaptive claim.

The algebra of 261 guided this plan. During the derivation we worked
out two explicit pairs for symmetric triples. Those pairs are checks
of the implementation. The finite grid of rational triples has no
scoring pilot.

## Probability contrasts in the plane

Use the plane xy and write the wave in the ordered basis

    D=x²−y²,   E=2xy,    R=x²+y²−2z²,    iF=2i xz,    iG=2i yz.

Represent a complex coefficient by a row of two real numbers.
For a pair of states put the two rows side by side. Then L, the
difference of their matrices of dot products, is the Gram matrix of
these paired rows for the form diag(1,1,−1,−1). Write

    L = [ S    C ],      S = [ P   q ],      T=−2(r I + [ q₁   q₂ ]).
        [ Cᵀ   T ]           [ qᵀ  r ]                   [ q₂  −q₁ ]

Use P symmetric of size two, tr P=r. These conditions on T and r
are choices in our construction. They ensure equality of the total
physical norms since tr P+3r+tr T=0.

Set n=(cos θ,sin θ), d=(cos 2θ,sin 2θ) and use J for rotation
through +π/2 in this plane. Let C₀ denote the top two rows of C.
As in 261, equality of every probability at n follows from

    (d,1)ᵀ S (d,1)=0,     (Jd)ᵀ C₀ n=0,     (−d,3)ᵀ C Jn=0.      (1)

The first is equality at zero frequency. The absolute-frequency-one
sum has contrast proportional to its negative, and the remaining sum
follows by equal norms. The final two tests give equality within the
two signed pairs using the factors i in the basis.

We seek L of inertia (2,2,1), in order of positive, negative and
zero dimensions. Divide its coordinate space by the radical ker L.
The resulting four-space is isometric to the paired row space.
Any such identification gives the coefficients of two states from
the five coordinate vectors, now considered modulo the radical.
An isometry prescribed on three independent vectors can be extended
as in [261](../261-outcomes/PLAN.md#a-coplanar-target), including
when their span has a null direction orthogonal to all three. Equal
norm and L≠0 ensure both states are nonzero. Normalize together.

## Target at an intermediate angle

Take the measured plane to be YZ for this case, with target
normal (a,b,c) neither in the plane nor perpendicular to it.
Rotate Y,Z so abc≠0 and c²≠1/2. Compare

    f_σ=X²+Y²−2Z²+iσ t (X+iY)²,     σ=±1.

They are related by reflection in X followed by conjugation, so
agree in every probability throughout the measured plane as in 261.
For t≠0 the imaginary part on the target vanishes on two lines.
At (1,δ,−(a+δb)/c), δ=±1, the real parts divided by two are

    h_δ−σtδ,      h_δ=1−(a+δb)²/c².

Opposite strict signs give winding magnitude two and equal strict
signs give zero. Indeed the trace is an ellipse traversed twice,
possibly collapsed to a segment, and the two lines give the two
real-axis contacts. Opposite signs at distinct contacts exclude a
collapsed segment because its imaginary component is nonconstant.
Thus two turns correspond to σt strictly between −h₋ and h₊.
This interval has nonzero width by c²≠1/2, and its center is nonzero
by ab≠0. Choose t strictly in one of this interval and its reflection
and outside the closure of the other.

## Unmeasured target normal in the plane

Rotate the target to x. The measurement axes have distinct finite
cotangents i,j,k. In this section i is real. Pick two, say i,j, and
put

    D₁=2k−i−j,      N=k(i+j)−2ij,
    A=(1−ij,−i−j,1+ij),     B=(D₁−kN,−kD₁−N,D₁+kN),
    S=ABᵀ+BAᵀ,    C=0.

At an axis with cotangent t the dot products of (d,1) with A,B are
2(t−i)(t−j)/(1+t²), 2(t−k)(D₁t−N)/(1+t²) respectively. Thus
(1) holds. The chosen D₁,N allow D₁=0.

For the form diag(1,1,−1) the two vectors are orthogonal, giving
tr P=r. Their squared lengths are (i−j)² and (kD₁−N)², both positive
since kD₁−N=2(k−i)(k−j). The target trace is

    c+p cos(2θ)+i g sin(2θ),

where c,p,g correspond to the three row combinations
−(first+third)/2, (−first+3 third)/2 and fifth. Its winding test
from 261 is the strict sign of

    (p·g)²−(c·g)²−det(c,p)².

Write the paired form on these rows as diag(U,h) with U symmetric of
size two. Directly h=U₁₁−U₂₂ and

    det U=−4R_k²,     R_k=ijD₁−kN=4ijk−(i+j)(k²+ij).

Choose the distinguished k with R_k≠0. Indeed with s=i+j+k,
v=ij+ik+jk, p₀=ijk we have

    R_k=−s k²+(s²−v) k+6p₀−sv.

Vanishing at all three distinct cotangents would force s=v=p₀=0,
impossible. Hence U is indefinite. So is T, because

    |q|²−r²=B₃²(i−j)²+A₃²(kD₁−N)²>0.

If both third components were zero the projected U would be singular.
Now L has the desired inertia. The three target rows modulo the
radical are independent since U and T are nonsingular.

### Split the three target rows

Choose b=(b₁,b₂), l=(b₂,−b₁), with τ=b₂²−b₁²>0 such that
D₂=lᵀUl is neither zero nor hτ. This is possible because
U≠h diag(1,−1) by the identity for h and nonsingularity of U.
Take large positive a,a′ with a²−a′²=h.

In the two states use g=(0,a), g′=(0,a′). For c,p use the rows of
the matrix with columns x,b/a. Use y,b/a′ in the second state.
The required Gram contrast becomes

    xxᵀ−yyᵀ=U′=U+h bbᵀ/(a² a′²).

This stays indefinite for sufficiently large a. Let α² be the midpoint
of a²τ and a′²τ+D₂, and let β²=α²−D₂. Both are positive for large
a. Choose the split to give l·x=α, l·y=β. Indeed the linear map
z↦(z·x,z·y) must be an isometry from U′ onto diag(1,−1). It can
send l to (α,β) since both have squared length D₂≠0. Complete the
map by matching their orthogonal lines. The paired rows are independent
since x,y are independent and g,g′ have first coordinate zero. The
two winding tests reduce to

    τ−α²/a²,     τ−β²/a′²,

which have opposite strict signs by the midpoint choice. The extension
argument after (1) completes the states.

## Unmeasured target normal perpendicular to the plane

Take the target to be z. It sees the first three coefficients.
This time allow the mixed block C in (1) to be nonzero. The first
test in (1) leaves a two-dimensional space of S. To see this, put
t=cot θ. After multiplying by (1+t²)² the first test gives a quartic
with coefficients in descending order

    P₁₁+2q₁+r,   4(P₁₂+q₂),   6P₂₂,   4(q₂−P₁₂),   P₁₁−2q₁+r.

This is an invertible map using tr P=r. Rotate to make the three
cotangents finite. Their three distinct roots leave dimension two.
Every nonzero S here is indefinite because it vanishes on three
independent vectors (d,1), the lifts of distinct points of the circle.

### Choose the mixed block

The last two tests in (1) leave a unique line of mixed blocks.
Indeed write C₀ with rows (a,b),(c,d₀). In the same cotangent
coordinate the first mixed test after multiplying by (1+t²)^{3/2}
for n=(t,1)/√(1+t²) becomes the arbitrary cubic

    c t³+(d₀−2a)t²−(2b+c)t−d₀.

The sum of the two mixed tests before this multiplication is a
linear form on the unit circle. It vanishes identically if the third
row is −(a+d₀,c−b)/3. This row is uniquely determined by vanishing
at the three axes. The one-dimensional space follows.

Equivalently rotate two axes through angles ±θ from a chosen
bisector, with 0<θ≤π/4. Write h=cos 2θ, take the third angle α,
and put u=cos α, v=sin α and e=cos 2α≠h. A generator is

    C = [ −h u          h v        ]
        [ (1−h)v       −(1+h)u     ]
        [ (1+2h)u/3    (2h−1)v/3   ].

The first mixed test on an axis at angle ψ then equals
(h−cos 2ψ) sin(ψ−α). For the cross product z of its two columns,

    z₁−h z₃=(1−h²)(3h+e)/3,   z₂=2h² sin(2α)/3,    z₃=h(h+e).

These do not all vanish since e≠h. Thus the mixed block has rank
two. The space of equations above is unchanged by a common rotation
of the in-plane coordinates. The first two basis functions rotate
by twice the angle and the last two by the angle itself. In particular
the condition Sz=0 for z spanning ker Cᵀ is independent of the chosen
bisector or normalization.

### A singular contrast with independent visible rows

Take S on any unit circle in its two-dimensional space. Multiply C
by a common sufficiently large constant. Then L has at least two
positive and two negative eigenvalues, uniformly in S. The mixed
blocks alone have eigenvalues given by the two positive singular
values and their negatives, with one zero. The other blocks have
bounded norm. The determinant of L changes sign or is zero between
S and −S because conjugating by diag(I₃,−I₂) negates the mixed blocks
and the matrix size is odd. Thus we can take det L=0 and obtain
inertia (2,2,1). The three visible rows are independent modulo the
radical unless Sz=0.

Suppose some nonzero admissible S has Sz=0. Being indefinite, it
then has rank two and factors as ABᵀ+BAᵀ with independent A,B.
Some pair of the three measured vectors (d,1) is orthogonal to the
same factor A. Use that pair for ±θ above. After rescaling,
A=(1,0,−h). Thus z₁=h z₃ so e=−3h, h≠0, and z is proportional to

    (h,−sin(2α)/3,1).

The trace condition puts B in the form (−h b,a,b). The remaining
axis requires a sin(2α)=(he−1)b. Then B·(h,−sin(2α)/3,1)=4b/3
must vanish. It follows that b=0 and sin(2α)=0. With our choice of
bisector the only possibility is h=1/3 and α=π/2 up to axis reversal.

Handle this exceptional triple directly with

    S = [−5   0  −3],     T=diag(8,−4),     C=√(8/9) [0   3]
        [ 0   4   0]                                 [6   0]
        [−3   0  −1]                                 [0  −1]

This obeys (1). Indices two and four give a positive rank-one block.
In the other block the submatrix on indices one and three has negative
determinant with Schur complement −4−8·8/9. The required inertia
follows and S is nonsingular.

### Choose different winding magnitudes on z

On the three-dimensional space of visible rows use
Q=diag(−1,−1,1). By 254 the winding test is the sign of Q on
the cross product of the real and imaginary columns of the three
visible coefficients. The form S cannot be proportional to Q by
tr P=r. Hence at some nonzero Q-null vector a the value S(a,a)
is nonzero. Indeed a quadratic vanishing at all (cos ψ,sin ψ,1)
is proportional to Q by comparing the five trigonometric coefficients.
Negate L if necessary to take S(a,a)<0.

Choose b with S(a,b)=0, S(b,b)>0 and Q(b,b)≠0. Positive directions
exist in the S-orthogonal plane of a by indefiniteness, and Q cannot
vanish on an entire plane. Perturb a so Q(a,a) has sign opposite
to Q(b,b), maintaining S(a,a)<0 and adjusting b by orthogonal
projection along a. The strict inequalities persist.

Send a to a pure negative vector in the paired row space and b to
a pure positive vector. This is possible by their S lengths and
orthogonality. Their complement in the quotient has signature (1,1).
The remaining visible direction after orthogonal projection into it
is nonzero by independence. Choose the isometry on this complement
so this vector has nonzero coordinates on both signs. A nonzero
null vector already has this property. A nonnull one can be sent
to a vector of the same squared length with that property. The two
visible coefficient matrices each have rank two. Their column cross
products are parallel to a and b respectively because a annihilates
the positive projection and b the negative projection. Thus both
target restrictions are zero-free with opposite winding tests.

## Exact tests and rejection

Use two rational implementations with positive square roots where
needed. Save the grid tests in `cases.csv` and the other checks in
`controls.csv`. No input data files.

1. Take all 35 triples of distinct measured cotangents from
   {−2,−1,−1/2,0,1/2,1,2}. For the in-plane construction take the
   first successful distinguished k in ascending order. Check (1)
   and all five individual contrasts or equivalent unnormalized
   sector comparisons. Test the trace rule, both inertias, the
   symmetric formula for R_k and the target projection. Use the
   first b=(j/8,1), j=0,…,4 meeting the two exclusions. At most
   four choices can fail by the two nonzero quadratics. Try a=2^m
   for m=0,…,20. Predict success within this search. Check all
   strict signs, isometry conditions and the two resulting winding
   tests. As a control retain all unsuccessful choices of k and
   predict that at least one fails. At the chosen k the visible
   rows for the **perpendicular** target should fail independence
   modulo the radical if we try to reuse this block diagonal L.
2. For the perpendicular construction on this grid use the mixed
   block with monic first cubic and the basis S₁,S₂ of quartics from
   the same monic cubic times t and one. Verify all sectors on these
   blocks separately. Require S₁z,S₂z independent. Predict none of
   the rational triples is exceptional. On the unit circle of these
   basis coefficients, choose the first power of two k≥1 through
   2²⁰ satisfying

       k² det(CᵀC) > tr(CᵀC) (‖L₁‖²+‖L₂‖²).

   Use squared sums of entries of the two block diagonal matrices
   L₁,L₂. The inequality ensures the smaller squared singular value
   of kC exceeds the uniform squared norm bound on these blocks.
   Check determinant reversal at antipodes. No root approximation
   is needed for the existence argument.

3. Test the actual state pairs in the order D,E,R,iF,iG below.
   Reconstruct L, check every probability comparison and both target
   winding tests. For the exceptional triple also test Sz=0 on a
   nonzero admissible control S using A=(1,0,−1/3), B=(0,1,0).

   * At angles 0,±π/3 take

         (−5/4, i,   1, −2+i√2, i),
         (−3/4, i√2, 1, −2+i,   i√2).

   * For h=1/3 and α=π/2 take

         (0,  i√5, −2/√5, i√10, 14√10/15+5i/3),
         (√5, i,    3/√5, i√2,  −2√10/5+5i√5/3).

4. In the intermediate-angle frame take (a,b,c) proportional to
   (1,2,3), (2,3,1), (1,3,2), (3,−1,2). Test t=1/8,1/4,1/2,1,2,4,8,16
   and all the interval endpoints and midpoints between consecutive
   endpoints for the two signed intervals. Require some t with
   opposite strict signs of the winding tests and verify reflection
   with conjugation. As negative controls take (0,1,2) and (3,4,5).
   Predict no ambiguity by this construction alone in those frames.

Preserve failed searches separately from a counterexample to the
argument. The algebraic construction gives existence on the entire
domain. The grid tests challenge that calculation. An error in
geometric coverage, probability equality, isometry or strict winding
signs withdraws the dependent claims.
