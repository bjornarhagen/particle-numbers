# 224 · Can the missing prime factors still force three marks?

[222](../222-shortpowers/) found that even at p=7,11,13 the
counts of marks in columns modulo p must match the three-mark
example up to specified symmetries modulo p. The support test
needed to finish [216](../216-products/) failed at these lengths.
We aim to replace it with a comparison of the first derivatives
of a pair of signals.

**Prediction.** For lengths n coprime to three with one of
7, 11 or 13 as a divisor, there are exactly two closest pairs
as in 222. This concerns the smallest positive distance between
distinct directed triple tables measured by the paired windows
of [172](../172-precision/). Ignore rotations. The two pairs
use three marks or three empty slots at positions 0,
floor(n/3)−1 and floor(2n/3)−1 and their reflections.

By [216](../216-products/), [218](../218-evenpowers/) and
[222](../222-shortpowers/) it suffices to cover n=p h with h
dividing the stated H. Use the results in descending order.

| p | H | Predicted orders of exceptional roots besides 1 |
| ---: | ---: | --- |
| 13 | 8·5·7·11 = 3080 | 7 and 14, two roots each |
| 11 | 8·5·7 = 280 | 10, two roots |
| 7 | 8·5 = 40 | none |

These bounds leave no assertion here about e.g. 20 or 40.
Indeed if the largest remaining prime divisor is p then each odd
prime can occur only once, and 16 cannot divide n. The case h=1
is already covered by [180](../180-witness/).

### Pilot before the plan

An exact in-memory test used the four coefficient columns below
at every nonzero element of the prime fields for p=7,11,13,17,19.
At all elements with W≠0 they had rank four. The pilot also took
the gcd of the proposed W with powers Xᵈ−1 for every divisor
of each H above. That gave the exceptional orders listed. These
observations give no rank test yet at roots outside the prime
fields, nor a check that the exceptions can be handled.

## Project onto two frequencies

After the changes of coordinates of [216](../216-products/PLAN.md),
translate the target once more to J={−2,−1,3}. For X(i,j) the
binary mask at residues (i,j) modulo p,h respectively, the counts
C_i=Σⱼ X(i,j) must equal b+λ 1_J(i) modulo p with λ³=1. Use
the complement of the reflection first if needed. The target
itself occupies the three positions (k,k) for k in J. The
difference of directed triple counts under reflection must equal
that of the target for every ordered pair of offsets, as integers.

In characteristic p work in a splitting field of αʰ=1. For each
such α let

    f(z) = Σ X(i,j) αʲ zⁱ,     g(z) = Σ X(i,j) α⁻ʲ z⁻ⁱ.
    A(z) = Σ_{k in J} zᵏ,     f₀(z)=A(α z),    g₀(z)=A(1/(α z)).

Calculations involving z,w have zᵖ=wᵖ=1. These rings allow
nilpotent elements. A series is invertible precisely when its
value at z=w=1 is nonzero. The Euler derivative δ=z d/dz
is well defined since δ(zᵖ−1)=0 in characteristic p. No
factorials occur.


Compare the triple differences at offsets (u,r),(−v,−s),
summing with weights α^(r+s) zᵘ wᵛ over u,v,r,s. The constant
part of C contributes zero by a change of index. Thus

    λ[A(w/z) f(z)g(w) − A(z/w) g(z)f(w)]

equals the same expression with λ=1 and f₀,g₀. Divide both sides
by (A(w/z)+A(z/w))/2, a unit. Write

    K(z) = [A(z)−A(1/z)]/[A(z)+A(1/z)].

Then K(1)=δK(1)=0 since Σⱼ j=0 on J. For any two polynomials
F,G define their alternating and symmetric products by

    O(z,w)=F(z)G(w)−G(z)F(w),    E(z,w)=F(z)G(w)+G(z)F(w).

Use O₀,E₀ for f₀,g₀. The right side is now

    D₀(z,w)=O₀(z,w)−K(z/w) E₀(z,w).

Its first Euler derivative in z at z=w=1 is

    W(α)=−3(α+α⁻¹)+2(α⁴+α⁻⁴)+(α⁵+α⁻⁵).

This follows by summing (i+j) α^(i−j) over i,j in J. Assume
first that W≠0. Our identity with F=λ f/W, G=g becomes

    O−K(z/w) E = D,    D=D₀/W,    δ_z O(1,1)=1.           (1)

One solution comes from F=f₀/W, G=g₀. We will try to prove
uniqueness of the product F(z)G(w) alone.

## Why four columns might suffice

Use the value and the first derivative of the vector (F,G) at
1 as a basis. By the determinant condition in (1),

    u(z)=O(z,1),    v(z)=−δ_w O(z,1),
    (F,G)(z)=v(z) (F,G)(1)+u(z) (δF,δG)(1).

In this section write xy for x(z)y(w) and x∧y for xy−yx in
two-variable identities. Define three field elements

    a=2F(1)G(1),    b=δ(FG)(1),    c=2δF(1)δG(1).

These satisfy b²−ac=1, O=u∧v and E=a vv+b(uv+vu)+c uu.
Now put x(z)=D(z,1), y(z)=−δ_w D(z,1), k=K(z) and l=δK(z).
The value and the negative w derivative of (1) at w=1 give

    u−k(a v+b u)=x,        v−l(a v+b u)+k(b v+c u)=y.

This is a two-by-two system with determinant d=d₀−a l
where d₀=1−k². Since d(1)=1 we can invert the system.

    d u=x+aP+bQ,      d v=y−bP−cQ,      P=k y−l x,   Q=k x.

Use b²−ac=1 again to expand the two-variable products. The
results are linear in a,b,c.

    d(z)d(w) O = x∧y + P∧Q + a P∧y + b (Q∧y−x∧P) + c Q∧x,
    d(z)d(w) E = yQ+Qy−xP−Px + a (yy−PP)
                          + b (xy+yx−PQ−QP) + c (xx−QQ).

The right side d(z)d(w) D is [d₀d₀−a(l d₀+d₀ l)+a² l l] D.
Compare coefficients of zⁱ wʲ in (1) after this multiplication.
These are linear equations for the four unknowns a,b,c,a². If
the coefficient matrix has rank four, they all equal the entries
of the target solution. Thus O and E are fixed, so

    λ f(z)g(w)=f₀(z)g₀(w)

by addition and multiplication by W/2. As the latter product is
nonzero, f has support exactly J. In particular for any i outside
J, Σⱼ X(i,j) αʲ must vanish. This reasoning never divides by
the value of f or g at one.

## All roots at once

View W as a Laurent polynomial in α. Its powers and those of
D₀ lie in [−5,5]. The same holds for x,y,P,Q after multiplying
them by W. Thus the four coefficient columns, and also the
constant of the equations, have ordinary polynomial entries of
degree at most 20 in α after scaling by α¹⁰ W². Each determinant
of four rows of the coefficient matrix has degree at most 80.

Write R=gcd(tᴴ−1,t⁵ W(t)). Every possible root α with W≠0
is a root of the square-free G=(tᴴ−1)/R. Taking the gcd of G
with a list of determinants checks for a common zero in **any**
extension of the prime field. If the gcd is one, the rank
condition holds at every required α.

For i outside J only frequencies with W=0 can now occur.
Expect their orders to divide L=14,10,1 for p=13,11,7
respectively. Inverting the h-point transform, this column must
have period dividing gcd(L,h). We can therefore extend the column
to length L with the same Fourier support. Each contributing
character extends to this length, and neither length vanishes
modulo p.

Test all binary polynomials B of length L against

    R B = 0     modulo tᴸ−1.                                 (2)

This is precisely the condition of vanishing at each L-th root
outside R, since tᴸ−1 has no repeated roots. We predict only the
two constant columns survive at each p.

As all C_i outside J are the same modulo p, and h≠0 modulo p,
all those columns are either empty or full together. If empty,
the **integer** projected triple difference at offsets 1,5 says
the product of the three remaining counts is one. Indeed the
six nonzero differences of J are distinct modulo every p here.
If full, complement first. The product would have to be −1,
which is impossible. Thus the original mask has three marks, and
its **integer** triple difference at 1,5 on the full ring forces
a translate of J. Undoing the transformations gives precisely
the two predicted pairs.

## Tests and rejection

* In `ranks.csv` use rows i<j of the coefficient matrix above.
  Seek a list of four-row determinants reducing G to one for
  each p. Record the row indices, determinant polynomial and gcd
  degrees for each reduction. Start from the first column and
  extend a minor one row and one column at a time, in increasing
  lexicographic order of available rows, keeping a nonempty set
  of roots of the current G where the minor is nonzero. For this,
  replace the working root polynomial by its quotient by its gcd
  with the minor. After four rows update the full unresolved G
  by its gcd with the determinant and repeat until it is constant
  or no extension is possible. In the latter case keep the
  residual G and make no claim for that prime.
* In `roots.csv` record R, exact counts at each possible order
  dividing H, L, and the full count of binary columns passing
  (2). Check the exceptional orders above and expect two survivors.
* In `controls.csv` include the following tests.
  Over the prime field test each α≠0 with W≠0, verifying the
  direct identity, determinant condition, rank four and
  substitution of the target a,b,c for the full system. Record
  W=0 values too, without using the division. Next remove the
  binary constraint. Expect a nonconstant solution (tᴸ−1)/R of
  (2) whenever deg R>1. Finally enlarge the allowed support by the
  root −1, using length lcm(L,2). Predict an alternating binary
  column survives this change at every p, failing the original
  support constraint.

Use exact modular arithmetic in independent implementations.
The checker will verify determinant polynomials using evaluation
and interpolation or a different symbolic construction. Preserve
failures and distinguish a failed numerical control from a gap in
the argument. Any unresolved determinant condition, additional
binary profile in (2), or invalid projection removes the affected
case from the classification. This concerns only the closest
pairs with distinct triple tables. It implies no classification
of ties in the tables or of their physical dynamics.
