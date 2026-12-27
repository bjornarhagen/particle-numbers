# 188 · How many ways can a third of the ring hide a difference?

[178](../178-nearest/) showed that the closest different directed
triple tables always come from mirror images under the equal-weight
paired readings of [172](../172-precision/). At primes [180](../180-witness/)
found only two such pairs. The first exception to this pattern after
length six is fifteen. At length fifteen, six marks can be as hard to
distinguish as three.

## Prediction

On a ring of **n=3h slots with h≥2**, the closest pairs are exactly
the following. Treat rotations as the same. For each 1≤m<h with
gcd(m,h)=1, use the unique d modulo h satisfying

    md ≡ −1 (mod h).

Start with A={0,h−1,2h−1}. Think of each residue j modulo h as a
column of three slots j,j+h,j+2h. Fill every slot in columns

    d, 2d, …, (m−1)d  modulo h.

Use the resulting 3m marks and their mirror as an unordered pair.
There should be exactly φ(h) pairs, where φ counts residues relatively
prime to h. In particular this predicts two pairs on eighteen slots
and six pairs on each of twenty-one and twenty-seven. At twenty-one
the pair with nine marks and its complement go beyond the earlier
three- and six-mark examples.

We first found the construction by looking at the [known six-mark
examples](../178-nearest/examples.csv). The proof below seeks to
exclude every other arrangement, including half-filled rings with
many partially filled columns.

## A signed count fixes the pair counts modulo three

Let X be a set of marks with indicator x_t and polynomial
X(z)=Σ_t x_t z^t. Define

    C_X(a)   = Σ_t x_t x_{t+a},
    T_X(a,b) = Σ_t x_t x_{t+a} x_{t+b},
    D_X(a,b) = T_X(a,b)−T_X(−a,−b).

By 178 we need exactly D_X=D_A, after choosing one orientation of
the pair. Translation preserves D_X. Project onto the three residues
modulo three. Summing over offsets a,b both equal to one modulo
three gives

    (u−v)(v−w)(w−u) = −2

where u,v,w are the numbers of marks in the respective residues
0,1,2. Indeed the left side expands to the projected T(1,1)−T(−1,−1).
The witness projects to (2,1,0) or its rotation. Thus the class
counts are consecutive integers and in that same cyclic order.
In particular

    M = Σ x_t ≡ 0,        β = Σ t x_t ≡ 1     modulo three.

Summing b D_X(a,b) over b gives 2β C_X(a) modulo three. To see this,
the first summand of D contributes Σ_t x_t x_{t+a}(β−tM). Changing
b to −b in the second gives the same result modulo three. Since the
same holds for A, it follows that C_X(a)≡C_A(a) for every a.

The polynomial X(z)X(1/z) encodes C_X. Similarly for three variables
z,w,v with zwv=1, put B_X=X(z)X(w)X(v). The coefficient at z^a w^b
in B_X, working modulo z^n−1 and w^n−1, is T_X(a,b). Use * to invert
all variables together. We have

    X(z)X(1/z) = A(z)A(1/z)     modulo three and z^n−1,
    B_X−B_X* = B_A−B_A*         modulo z^n−1 and w^n−1 over the integers.

These are polynomial identities with negative exponents allowed.
Write the reference as A(z)=1+(z^h+z^(−h))z⁻¹.

## Why only two columns can be partially full

Work over the field of three elements and its algebraic closure.
Write h=Lk with L a power of three including 1, and 3 not dividing k.
Then

    z^h−1 = (z^k−1)^L,       z^n−1 = (z^k−1)^(3L).

Each root of z^k−1 is simple. Near any such root a use z=a(1+s)
and compare the formal coefficients in s. For a pair of roots a,b
put w=b(1+t), v=(zw)⁻¹. An error of order r means only terms of
total degree at least r in s,t. Products of nonzero series have
orders that add. A congruence modulo z^n−1 and w^n−1 thus has error
of order 3L.

Set

    Q(z)=1−z⁻¹,     F(z)=X(z)/Q(z),     G(z)=A(z)/Q(z).

Both quotients are Laurent polynomials over this field since X(1)
and A(1) vanish. At z=1 we have F(1)=β=1. At all the roots,

    A(z)−Q(z)= z⁻¹ (z^h−1)² / z^h

in characteristic three. Hence G(z)=1 up to error of order 2L−1,
losing at most one order from Q. The first polynomial identity above
loses at most two orders when dividing by Q(z)Q(1/z), so

    F(z)F(1/z) = 1     up to order 2L−1

because 3L−2≥2L−1.

For P=F(z)F(w)F(v), note that Q(1/z)=−zQ(z) so the product of
three Q factors changes sign upon inversion. Dividing the second
identity by Q(z)Q(w)Q(v) costs at most three orders. Thus

    P+P* = 2,         PP* = 1      up to errors of order 2L−1.

For the first equation use 3L−3≥2L−1 when L≥3. For L=1 there is a
possible exception when all three centers are 1. In this case only
the constant term is needed, which follows from F(1)=1. Otherwise
at most one Q factor vanishes at its center. The second equation
uses the preceding two-factor result three times.

Now (P−1)²=P(P+P*−2)−(PP*−1) has order at least 2L−1. Its square
root P−1 has integer order at least L, including the trivial case
of the zero series. Multiplying P by F(zw) and using the two-factor
result again gives

    F(z) F(w) = F(zw)     up to error of order L.

At the roots themselves F is a nonzero multiplicative function.
Thus it equals a fixed integer power on those roots. For example,
choose a primitive kth root and observe that its image is another
kth root. Using w equal to a root and z=1+s shows

    F(a(1+s)) = F(a) f(s)     modulo s^L,    f(s)=F(1+s).

The last point to check is that f is itself a power of 1+s modulo
s^L. We have f(0)=1 and f(s)f(t)=f(s+t+st) up to order L. If L=1
this suffices. Otherwise compare coefficients linear in t, obtaining

    (1+s) f′(s) = f′(0) f(s)     modulo s^(L−1).

Take j in {0,1,2} representing f′(0) and divide f by (1+s)^j.
This preserves the multiplication equation. The quotient has
zero derivative through degree L−2 and hence is a polynomial in
s³ modulo s^L. Substituting back into the equation and using
(s+t+st)³=s³+t³+s³t³ reduces the problem to L/3. This proves the
power claim by induction.

Combine the exponent modulo k from the root values with the exponent
modulo L from the series, since k and L are relatively prime and
(1+s)^L=1+s^L. There is one e with F(z)≡z^e modulo (z^k−1)^L,
using multiplicity L at every root. In particular,

    X(z) ≡ z^e−z^(e−1)      modulo three and z^h−1.

This statement counts the three slots in each column modulo three.
Column e has one mark. Column e−1 has two. Every other column has
either all three or none.

## Align the singleton and the missing slot

Return to integer counts. Put y_t=x_{t−h}x_{t+h}, with polynomial
Y. The transform of D_X(a,h) in a gives

    X(z)Y(1/z)−X(1/z)Y(z) = z−z⁻¹        at every nth root z.

Indeed multiplying Σ_a D_X(a,h) z^a by z^h gives the left side,
after shifting the products x_t x_{t+h} by −h. For A there is only
one position with y_t=1, at t=−1, giving the stated right side.

At any root with z^h≠1 a full column contributes zero. Write u
for the singleton position and b for the missing slot in the other
partial column. Then X(z)=z^u−z^b and Y(z)=z^b. Thus

    z^(u−b) − z^(b−u) = z−z⁻¹.

Use z=exp(2πi/n) and also its square. Both satisfy the restriction.
The first comparison gives equal nonzero sines, the second gives
equal cosines as well by the double-angle identity. Hence u−b≡1
modulo n. Translate u to zero. The two partial columns are now
exactly A.

## Order every full column

At each nonidentity nth root z use F(z)=X(z)/Q(z) again, now over
the complex numbers. Where z^h≠1 we have F(z)=1 by the last step.
In a triple z,w,v all different from 1 with zwv=1, the reference
may have zero, one or three of the roots satisfying z^h=1. Inverting
the variables now conjugates the values. The signed triple identity
divided by the product of Q factors becomes

    Re [F(z)F(w)F(v)] = 1      for zero or three,
    Re [F(z)F(w)F(v)] = −1/2   for one.

To see the value for one, the single nontrivial factor from A is
(1+2z⁻¹)/(1−z⁻¹), with real part −1/2. For three, put x=1/z,
y=1/w, t=1/v. The product (1+2x)(1+2y)(1+2t) has the same
imaginary part as (1−x)(1−y)(1−t), by expansion using xyt=1.
The latter product is purely imaginary.

Thus Re F(z)=−1/2 at each nonidentity hth root, by taking w a
primitive nth root and v the required third root. Put

    R(z) = (F(z)−1)/(F(z)+2),     R(1)=1.

This has modulus one and never equals 1 away from the identity.
At any triple of nonidentity hth roots with zwv=1 we have

    R(z)R(w)R(v)=1.

Indeed write a,b,c for the three F values. The conjugate of a is
−1−a and likewise for b,c. So abc−(1+a)(1+b)(1+c)=2 and expansion
gives (a−1)(b−1)(c−1)=(a+2)(b+2)(c+2). For triples including 1
the R identity follows from conjugation. Consequently R(zw)=R(z)R(w)
on the hth roots. It must be z^d with gcd(d,h)=1, since no
nonidentity root maps to 1.

Take 1≤m<h with md≡−1 modulo h. At each nonidentity hth root,

    X(z) = (1−z⁻¹)(1+2z^d)/(1−z^d)
         = (1+z^d+…+z^((m−1)d))(1+2z^d).

This is exactly the projected occupancy of the proposed example.
Equality at the nonidentity roots fixes the occupancies up to a
constant by the finite Fourier inversion formula. Both have one mark
at column zero. Thus every column agrees.

Conversely each proposed example has the given F values. The same
complex identities in reverse give all the required signed triple
comparisons. When one root is 1 the triple product is real so the
signed comparison is automatically zero. Finite Fourier inversion on
the two offsets gives D_X=D_A. The examples have distinct mark counts
and D_A is nonzero, proving the claimed count of mirror pairs.

## Attempts to break the classification

* In `census.csv` enumerate every binary ring up to rotation for
  h=2,…,7. Count both orientations with exactly the reference
  defect or its negative. Require agreement including masks and
  mark counts. No projection test may replace the full comparison
  on a reported match.
* In `examples.csv` test every proposed orientation with D_X=D_A
  through h=20 and at h=24,27,36,45,54,81. Also take m=2, h−2
  when relatively prime to h, and m=5, h−5 when relatively prime,
  for h=162,243. Compare the full integer triple defects. Check
  the projected mask, the center of the partial columns, mark count,
  congruence of pair counts and position of the complement's partner
  under reflection and translation. This includes repeated roots in
  characteristic three of multiplicities 1,3,9,27,81 and 243 and
  products with other prime factors.
* In `controls.csv` allow every subset of full columns outside 0,−1
  for h=2,…,14. Put the singleton at 0 and allow any of the three
  missing slots in column −1. Count matches first under the column
  projection alone, using its full weighted triple defect. Separately
  count agreement on D_X(a,h) for all a. Require only the proposed
  constructions to match the full two-offset defect. Predict that
  misaligning the hole preserves the projected defect of an otherwise
  valid example but breaks the full comparison in every case. Test
  also whether the single-offset slice with b=h can admit a wrong
  aligned subset. Expect at least one such false positive.

Use one program with bit intersections and another with independent
counts, for example from gap triples or packed integer products. Check
the census classes and constructions against the same predictions.
A mismatch in an example or an unpredicted closest pair withdraws
the corresponding classification. These finite checks cannot certify
the formal argument at all lengths. The result concerns the specified
readings, with no claim about winding.
