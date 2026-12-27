# 216 · Can one prime power control an arbitrarily long ring?

We predict that for every n coprime to three having a prime-power
divisor pᵉ≥23 with p≥5 prime, there are exactly two closest pairs,
up to rotation. Include **any** cofactor h prime to p, even h>p.
Use M=pᵉ with p no longer dividing h, so n=M h. A prime larger
than 19 qualifies with exponent one. The square of five qualifies
too. No new claim for powers of two or for small mixed lengths
outside these assumptions.

Use the distance in [172](../172-precision/), the maximum absolute
difference between paired measurements through width floor(2n/3),
over rings with different directed triple counts. The predicted
pairs are the same as in [211](../211-smallpowers/). Put marks at

    0, floor(n/3)−1, floor(2n/3)−1,

reflect, and for the second pair exchange marks and empty slots.
The case h=1 is known. Assume h>1 in what follows.

## The projection that keeps counts

By [178](../178-nearest/) it suffices to classify individual binary
rings with a given change of triple counts under reflection. Multiply
all positions by three after imposing this condition, and use a
translation, so the target triple difference is that of A={0,1,5}.
Translation by a constant has no effect on the difference. Write

    T_X(b,c) = Σᵢ Xᵢ X_{i+b} X_{i+c},
    Δ_X(b,c) = T_X(b,c) − T_X(−b,−c).

Use the same notation for weighted entries. We need Δ_X=Δ_A
everywhere, choosing the orientation as in 178.

Relabel by a pair of residues (i,j) modulo M and h respectively.
Write X(i,j) for the binary entries, and C_i=Σⱼ X(i,j). We call
the h positions above i a column. Summing Δ over the two offsets
in the h coordinate gives Δ_C=Δ_A on the M-ring.

The arguments in [197](../197-powers/PLAN.md) and
[211](../211-smallpowers/), **before** their final binary step,
apply to this weighted list. They start from the same identity
in characteristic p and allow every residue of every coefficient.
At p=17,19 include the independently checked
[repair](../211-smallpowers/README.md#separate-repair-after-seeing-the-data).
Thus modulo p we have, after translating,

    C_i = b + λ 1_{σ A}(i),      σ=±1,     λ³ σ=1.

When σ=−1 replace the original ring by the complement of its
reflection. This preserves Δ since complementation and reflection
each negate it. The lower terms in expanding the complement
cancel by equality of pair counts under reflection. We can thus
take σ=1. The unknown constant b can disguise many extra marks.

## A second projection that detects the extras

Work over a splitting field of tʰ−1 in characteristic p. There
are exactly h distinct roots because p does not divide h.
Take any root α≠1 and form

    f_i=Σⱼ X(i,j) αʲ,     g_i=Σⱼ X(i,j) α⁻ʲ.

The two functions are kept separate. We make no assumption that
α and its inverse are conjugate in this field.

For u,v modulo M, sum Δ_X((u,r),(−v,−s)) over r,s modulo h
with weights α^(r+s). This gives

    Σᵢ C_i [ f_{i+u} g_{i−v} − g_{i−u} f_{i+v} ].

The contribution from b cancels by a change of index. Define
M-by-three matrices F,H with columns indexed by a in A and
entries F_{ua}=f_{a+u}, H_{ua}=g_{a−u}.
Write G,K for the analogous matrices of indicators
1_A(a+u),1_A(a−u) on the M-ring.
Let L be diagonal with entries αᵘ, taking the small signed
representatives at u=0,±1,±4,±5. Only these rows matter on the
right. Since A in the product has entries (a,a),

    λ (F Hᵀ − H Fᵀ) = L (G Kᵀ − K Gᵀ) L = D.             (1)

### The rank restriction

Put S={±1,±4,±5}. The six nonzero differences of A are distinct.
A relation among the columns of [G,K] with coefficients x_a,y_b
gives x_a+y_b=0 at row b−a for every a≠b. Thus the only relation
up to scale is the sum of the first three columns minus the sum
of the last three. The row at zero respects this relation.

Let J be the six-by-six matrix with identity in the upper-right
three-by-three block and minus identity in the lower-left, zero
elsewhere. With W=L[G,K], D=W J Wᵀ has rank exactly four.
Indeed W has rank five and kernel spanned by a single vector w.
The image of Wᵀ is the hyperplane wᵀ x=0. It contains J⁻¹w
since J⁻¹ is skew. Thus multiplication by W J loses exactly one
dimension on that image.

Write U for the column space of D. Its vectors vanish off S,
including at zero, by the repeated-index pair symmetry. No single
coordinate vector belongs to U. For any vector in the span of
L[G,K] with zero at the origin, the sum of its entries on S after
dividing by the corresponding αᵘ is zero. Indeed each column
of [G,K] has two off-center ones and a one at zero.

By (1), the span of [F,H] contains U and has dimension at most
five. Six independent columns would give rank six since J is
invertible. Therefore the six images modulo U all lie on at most
one line. Neither F nor H alone maps entirely to zero there. For
example that would force f supported on the intersection of S,
S+1 and S+5, which is empty. Then the left side would vanish.
The same argument applies to g, reversing row indices.

## Consequences for the three shifts of f

There is a two-dimensional space of triples p=(p₀,p₁,p₅)
such that Fp belongs to U. For this section p with subscripts
denotes coefficients in the field. Encode f as the polynomial
f(z)=Σ f_i zⁱ modulo zᴹ−1. For every such triple the product

    P f,       P=p₀ z⁵+p₁ z⁴+p₅

has support in B=5+S={0,1,4,6,9,10}. This follows by shifting
Fp by five. The same analysis applies to g with reversed rows.

### A missing coefficient

If one coefficient p_a is always zero, each of the other two
columns of F belongs to U. Their possible supports give the
following intersections and the corresponding possible support
of the one remaining column.

| a | Support of f | Support of F at a |
| ---: | --- | --- |
| 0 | (S+1)∩(S+5)={0,6} | {0,6} |
| 1 | S∩(S+5)={1,4} | {0,3} |
| 5 | S∩(S+1)={−4,5} | {−9,0} |

Both entries must be nonzero because U contains no coordinate
vector. For H the last column of this table changes sign in
its support indices. We will compare them below.

### All coefficients available, no common root

Take a basis P,Q of the two-dimensional space, with products
R=P f and T=Q f reduced modulo zᴹ−1. If P,Q have no common
root even in the algebraic closure, they are relatively prime.
Then Q R=P T holds as an ordinary polynomial identity since both
sides have degree at most 15<M. Hence R=P Z, T=Q Z for some
polynomial Z of degree at most five since at least one of P,Q
has degree five. Bézout gives f=Z modulo zᴹ−1.

Coefficients at degrees two and three of P Z for all allowed P
force Z₂=Z₃=0 because p₅ is available. The coefficient at degree
eight forces Z₄=0 since p₁ is available. Thus f is supported in A.

### All coefficients available, a common root t

The common root is nonzero since p₅ is available. The space is
then exactly the span of P=z⁵−t⁵ and Q=z⁴−t⁴ over the algebraic
closure. Let W=(z−t)f modulo zᴹ−1. Since

    t⁴ W = (P−zQ) f,    z⁴ W = (P−tQ) f,

the support of W lies in (B∪(B+1))∩(B−4)={0,2,5,6}. Now
Q f=(z³+t z²+t²z+t³) W without any wrapping. Its coefficients
at 3,5,7 vanish, giving

    W₀+t² W₂=0,     W₂+t³ W₅=0,     t W₅+t² W₆=0.

Hence W=W₆(z−t)(z⁵+t⁴z+t⁵). Unless t=1 we can cancel
z−t, since zᴹ−1=(z−1)ᴹ. So f again has support in A.
If t=1, cancellation leaves one extra possibility,

    f_i=c+d 1_A(i),

since a vector killed by z−1 is constant.

### Matching the two projections

At the rows outside S the combined matrix [F,H] has rank at
most one since U vanishes there. For f and g supported in A
the only possible nonzero row outside S is zero. In the missing
coefficient case one also needs one nonzero row at 6,3 or −9
for F and at −6,−3 or 9 for H. These lists are disjoint modulo
M. In the constant background case with c≠0, all rows outside
S and zero are nonzero. Each of F and H has at least one nonzero
entry outside S in all cases, so their nonzero row sets there must
coincide. This rules out every missing coefficient and forces a
nonzero constant background to occur on both sides simultaneously.

If f=c+d 1_A and g=e+k 1_A with c,e≠0, take v=0 and u off
S∪{0} in (1). This forces c k=d e since 3 is a unit. The left
side of (1) now equals λ d k times G Kᵀ−K Gᵀ everywhere.
At (u,v)=(5,−4) and (4,−5) the unscaled matrix has nonzero
entries and the right side uses factors α and α⁻¹. At (1,−5)
the right side uses α⁻⁴. A common factor would imply α²=1
and α=α⁻⁴, impossible for α≠1. Thus f and g are both
supported in A for every nontrivial root α.

## Back to the binary mask

For i outside A, every nonconstant Fourier coefficient of the
column vanishes. A polynomial of degree <h vanishing at all h−1
nontrivial roots is a multiple of 1+z+…+z^(h−1). Thus each such
column is constant and, by binary entries, empty or full. All
have the same C_i modulo p, so all make the same choice because
h is a unit modulo p.

If they are empty, return to ordinary integer counts. At offsets
1 and 5 the projected difference is C₀ C₁ C₅=1, so each special
column has one mark. If they are full, the complement is supported
in A and would need its product of three nonnegative counts to
equal −1. That case is impossible. Finally the original integer
difference at offsets 1 and 5 forces the three actual positions
to be a translate of A. Undoing the initial choices gives precisely
the two claimed pairs.

## Checks and rejection

Use primes 5,7,11,13,17,19,23,29 and the smallest power M≥23
at each prime. Require exact calculations in both implementations.
No tests of large fields can replace the argument for arbitrary h.

* In `ranks.csv` check all nonzero α of the prime field, including
  1 as a control. Form (1)'s target D, check rank four and the
  five-dimensional combined span. Check the zero row and all
  outside rows, that no coordinate vector belongs to U and that
  the three selected nonzero comparisons disallow a common scale
  precisely for α≠1.
* In `columns.csv` test every line spanned by a nonzero triple
  over the prime field. Require (f_u,f_{u+1},f_{u+5}) to lie on
  this line at every u outside S **including zero**, a necessary
  condition from the rank argument. Compute the dimension of
  this linear system and its possible nonzero positions. Predict
  dimension one, supported on the entries of A with corresponding
  nonzero components of the line, except in four cases. For the
  three coordinate lines expect dimension two with the supports
  of the missing-coefficient table. On the line of (1,1,1)
  expect dimension two and support the whole ring. Include a
  control checking that the missing-coefficient intersections
  and the common-root support calculation are exact.
* In `controls.csv` take h=2 and also h=2(p−1) if p≡2 modulo
  three or h=2(p+1) otherwise. Compare the target A to a binary
  alternative with the same projected triple difference. At h=2
  fill residue j=0 in every column, then add j=1 in the three
  special ones. At larger h start with A in the original ring
  and fill the same p other residues in each column, taking the
  p smallest from 0 through h−1 outside {0,1,5}. Check projected
  counts as integers. Compare the mixed difference using α=−1
  modulo p at (u,v)=(5,−4),(4,−5),(1,−5),(1,0),(0,1).
  Compute it both by counting triples and by column transforms.
  Predict a difference at (5,−4) for h=2 and at (1,0) in the
  larger case. Also check target reflection, complement and the
  complement of the reflection against the required signs.

A failed comparison or rank argument withdraws the dependent
claim unless the issue concerns only an auxiliary numerical
prediction. Retain misses explicitly. Our result depends also on
the low-order certificates of 180, 197 and 211. The proof does
not assume that a nontrivial h-th root already exists in the prime
field. It concerns the precision of a specified reading, without
a claim about all triple reconstruction or physical evolution.
