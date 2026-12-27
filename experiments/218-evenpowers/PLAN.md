# 218 · Can sixteen control a whole ring?

Use the closest pairs of [172](../172-precision/) and
[178](../178-nearest/). We predict that at every length divisible
by sixteen and coprime to three, once shifts are ignored, exactly
two pairs attain the minimum distance between distinct directed
triple tables. Use the three marks at 0, floor(n/3)−1 and
floor(2n/3)−1, then reflect the ring. Exchange marks and empty
slots in both rings for the second pair.

The argument uses characteristic two. There a difference and
a sum coincide, the variables cannot use the coordinate of
[211](../211-smallpowers/), and the target and its reflection
are indistinguishable in the first test. We propose using that
accidental ambiguity to absorb one exceptional solution.

## A projection in characteristic two

Write n=M h with M=2ᵉ≥16 and h odd. As in
[216](../216-products/PLAN.md#the-projection-that-keeps-counts)
multiply slot labels by three to turn the condition into Δ_X=Δ_A
for A={0,1,5}, where Δ is the difference of directed triple counts
under reflection. Translation and choice of orientation are
allowed as in 178.

The mark count is odd. For example, take first offset 1 and sum
the differences over all second offsets, weighting those offsets
alternately +1 and −1. By [186](../186-opposite/) this equals
twice the alternating mark count times the alternating count of
adjacent marked pairs. For A it is −2 since only the pair starting
at zero is adjacent, and one mark is even and two are odd. Thus
the alternating mark count must be ±1.

Project onto the M columns modulo M. Let X(z) now encode the
**column counts modulo two**. As before Δ is preserved in the
projection, modulo two, since the original counts project by
summing over offsets. The odd mark count gives X(1)=1.

Work in the finite ring with z=1+x, w=1+y, v=1/(zw)=1+r,

    xᴹ=yᴹ=0,       r=(x+y+xy)/[(1+x)(1+y)],       rᴹ=0.

Use * for simultaneous inversion, so x*=x/(1+x) and likewise
for y and r. Put B_X=X(z)X(w)X(v). For A=1+z+z⁵ the condition is

    B_X+B_X* = B_A+B_A* = D.                              (1)

We can take the target C to be A or A*. Both C(1)=1. Put

    F=X/C,              G=F/F*.

A translation of X multiplies F by a monomial and leaves B_F
unchanged. Likewise we can shift G independently for tests of
B_G. From (1),

    B_G+1 = (D/B_C) (1+1/B_F*).                           (2)

Indeed B_X=B_C B_F and B_G=B_F/B_F*. All listed denominators
have constant coefficient one.

## Normalize two series independently

For any univariate series of constant coefficient one, multiply
by powers of z in order to clear terms at x, x², x⁴, x⁸ and
so on through x^(M/2). At each step z^k=1+x^k when k is the
power of two in question, leaving earlier terms unchanged.
Start with C=A. Normalize F this way and write d for the first
positive order remaining. Stop when no such term remains or
d=M−1. The other possibilities have 3≤d≤M−2.

Normalize G separately and denote the resulting series by H.
The property H*=1/H is unchanged by every shift. If H has a first
positive order j<M−1 then j must be even. Indeed for odd j>1
the sum H+H* would have coefficient one at degree j+1 whereas
H+1/H=(1+H)²/H starts no earlier than 2j. Here j+1<M is needed.

For any positive j put Pⱼ=xʲ+yʲ+(x+y)ʲ. If j is not a
power of two then Pⱼ is nonzero. Indeed write j as an odd
integer b>1 times a power q of two. The coefficient of y^q
in (1+y)ʲ=(1+y^q)ᵇ is one. Thus if H has first order j,
B_H+1=B_G+1 has first homogeneous term Pⱼ of degree j<M.
Similarly 1+1/B_F* has first term P_d.

## Compare the first remaining difference

In the x coordinate A=1+x⁴+x⁵, A*=1+x⁴+x⁵+x⁶+… .
So D starts with P₆=x²y²(x+y)². If d+6<M, (2) requires

    P_{d+6} = P₆ P_d.                                     (3)

In particular d is even. At odd d the coefficient of x^(d+5)y
already fails, including when d+6=M−1, where the preceding
parity argument for H does not apply.

Write d=2u. Take square roots in (3), an ordinary polynomial
identity at these degrees, to get P_{u+3}=xy(x+y)P_u. In
characteristic two,

    P_{u+3}+xy(x+y)P_u = (x²+xy+y²) P_{u+1}.

Hence u+1 is a power of two. This leaves d=q−2 for q a power
of two, q≥8.

At the boundary M−6≤d≤M−3 the left side of (2) must vanish
identically, since otherwise it starts strictly below M.
The right side still has a surviving mixed coefficient
x⁶yᵈ in degree d+6. This comes from x²y²(x+y)^(d+2).
Indeed d+2 is in [M−4,M−1], so its bit of weight four is set.
The x^4 term in (1+x)^(d+2) is therefore one by multiplying
the factors 1+x^(2^i) for the set bits. The pure powers in
P_d cannot contribute at x⁶yᵈ. This uses M≥16. The one order
still unchecked is d=M−2, also of the form q−2.

At d=6, switch the target from A to A*. Since A/A* starts
with 1+x⁶, the new F differs from one only in orders above six.
Normalize again. This can only raise its first order, so the
switch is needed at most once. We must still handle every
q−2 with q≥16 up to and including q=M.

## Why the last order fails

Suppose F=1+U(x) with U beginning in degree q−2. Return to
(1) and multiply by r. Through degree q+6<2(q−2)+1,
products with two factors of U make no contribution. Thus

    r Σ_{t=x,y,r} [ B_C U(t) + B_C* U(t*) ] = 0.          (4)

We predict its coefficient at **x^(q−1)y⁷** is one. Both
exponents are below M, so even q=M would fail. It suffices
to reduce (4) modulo x^q,y^q since the desired coefficient
survives and r^q vanishes there.

In this smaller ring only U(t)=t^(q−2)+b t^(q−1) matters.
In fact U(t*)=U(t) in the same ring since
(1+t)^(−q)=1 there, and t^(q−2)(1+t)²=t^(q−2).
Hence (4) reduces to r D times the sum of these three U terms.

The y term starts too high in y. The r term vanishes because
D is divisible by r. Indeed D=0 on v=1, and substitution
between x,y and x,r is invertible in the formal series.
This is why we multiplied by r. The x term needs the coefficient
of x¹y⁷ in rD, since D vanishes at x=0.

To find it, the coefficient of x in D is the logarithmic
derivative w d/dw of A(w)A(1/w), since the two contributions
from differentiating at z=1 cancel in characteristic two. This
is a derivative with respect to log w, without division by the
product. Explicitly the result is

    w+w⁻¹+w⁵+w⁻⁵ = t³+t⁵,       t=w+w⁻¹=y²/(1+y).

The contribution of the fourth powers vanished under the
derivative. The displayed series starts with y⁶. At x=0,
r=y/(1+y), giving exactly the claimed coefficient one.

## From residues to binary columns

We conclude that X agrees with A or its reflection up to a
shift and possibly a multiple of

    x^(M−1)=1+z+…+z^(M−1).

In characteristic two this permits a uniform flip of the
columns' parities. For a reflected result replace the original
ring by the complement of its reflection, preserving the exact
oriented defect. We have the projection hypothesis of
[216](../216-products/PLAN.md#a-second-projection-that-detects-the-extras)
with λ=1.

Apply that argument with the following checks on the hypotheses.

* The cofactor h is odd, so its roots are distinct in a splitting
  field. The six-column rank proof uses an alternating matrix J.
  Even in characteristic two, wᵀ J⁻¹ w=0 because the two cross
  terms cancel. The sum condition excluding coordinate vectors
  is still valid, since each column contributes two off-center
  ones.
* The ordinary product comparisons have degree at most 15<M.
  At M=16 compute the three missing-coefficient intersections
  directly. They remain {0,6},{1,4},{−4,5}. The extra rows
  6,3,−9 remain disjoint from −6,−3,9.
* In the common-root comparison of 216 the direct cyclic
  intersection (B∪(B+1))∩(B−4) at M=16 still gives
  {0,2,5,6}. A draft mistakenly used S−4 instead of B−4.
  Both reviewers caught this before scoring. Here B−4 is
  {12,13,0,2,5,6}. For an independent check first use
  t⁴W=(P−zQ)f to see that the reduced W has degree at most
  eleven. Then z⁴W=(P−tQ)f is an ordinary equality between
  z⁴W and a polynomial supported on B because 15<M. It
  follows that W has degree at most six. Thus only 0,2,5,6
  survive as needed.
* In the two-background comparison the coefficient three is a
  unit and the three required scalings still force α=1. The
  final contradiction for full ordinary columns uses the
  **integer** triple counts. Keep the original signs there.

For h=1 simply skip the nonconstant frequency step. This would
prove the result for all n in scope.

## Tests and reasons to reject

Use two exact implementations. The high-order proof must work at
unbounded M. The finite tests check especially the smallest boundary
and whether a short truncation hides an extra choice.

* In `orders.csv` take M=8,16,32,64,128,256. For every first
  order d=3,…,M−2 outside powers of two, compare P₆ P_d to
  P_{d+6} for d+6<M and to zero otherwise. Discard terms with
  either exponent ≥M. At M≥16 predict that only 6,14,30,…
  through M−2 can pass. Keep M=8 as a control outside scope.
* In `poles.csv` use q=8,16,32,64,128,256 and both targets.
  Test U(t)=t^(q−2)+b t^(q−1) for both binary b. Compare
  x^(q−1)y⁷ after multiplying by r for the linearized expression
  and for the full discrepancy B_{CF}+B_{CF}*+D. Require one
  in both tests for q≥16. At q=8 interpolation by reflection
  is expected to survive the full discrepancy, so at least one
  full coefficient should vanish. Check the target switch by
  comparing A and A* through order seven.
* In `controls.csv` enumerate every binary word through length
  16 at sizes M=8,16. Count all with (1), distinguishing odd
  mark count, ordinary integer equality, and those generated
  by shifts of the target or its reversal and their complements.
  Predict at M=16 the odd solutions modulo two are exactly the
  generated family, with half satisfying the oriented integer
  test. Keep any extras or misses for every size.
* Also check all three intersections and six extra rows of
  216, the raw and corrected common-root support, and the
  ordinary rank and skew rank over the field with four elements
  for M=16,32,64 and all nonzero field elements used as α.
  Use the polynomial t²+t+1 for this field. Nonidentity α
  here has order three, a check of the algebra only since three
  does not divide our h. Require ranks five and four, and
  failure of agreement of α,α⁻¹,α⁻⁴ when α≠1. In the same
  control table predict that a mask at n=80 made by adding
  two whole layers to A passes the folded parity test but
  fails the original triple difference. Use columns modulo
  16 and add both residues 2 and 3 modulo 5 at every column.

A failed coefficient or dimension check in scope invalidates
the affected step unless it concerns only a stronger diagnostic
prediction. Report failed controls separately. Finite support
tests alone cannot establish the general assertion. This remains
a problem about resolution of triple-table measurements and
does not imply anything about the distribution of primes.
