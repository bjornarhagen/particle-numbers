# 186 · Does doubling a prime create extra closest pairs?

[180](../180-witness/) identified exactly two closest pairs at every
prime length from seven onward. At composite lengths such as fifteen
there can be more. This study asks which change matters. Project each
ring of length n=2p onto p pairs of opposite positions. We predict
exactly two closest pairs for every prime p≥5, with three marks or
three empty slots. The projection is ternary. It can assign zero,
one or two marks to each position. Its values need additional tests
before applying the earlier proof.

## The defect of the readings

Use the paired normalized readings of [172](../172-precision/).
Take any closest pair of different triple tables. By [178](../178-nearest/)
its rings are reflections up to rotation. Multiplying slot numbers by
three and then translating by three sends the three-mark witness to
A={−2,−1,3} modulo 2p. This change of coordinates is invertible.
The distance need not be invariant under it. We use it on both sides
of the known triple identity.

For binary indicators x and a,b modulo 2p put

    D_X(a,b) = Σ_t x_t x_{t+a} x_{t+b} − Σ_t x_t x_{t−a} x_{t−b}.

One orientation of X then satisfies D_X=D_A. Swapping marks and empty
slots negates D since all terms of degree two or lower cancel by
reflection. So we can arrange both D_X=D_A and m≤p, where m is the
number of marks, reflecting again if necessary. We seek only X=A up
to rotation under those restrictions.

## An obstruction seen by the two halves

Let v=Σ_t (−1)^t x_t. Summing D_X(1,b) with weights (−1)^b gives

    v Σ_t (−1)^t x_t (x_{t+1}−x_{t−1})
      = 2v Σ_t (−1)^t x_t x_{t+1}.

The reference has v=−1 and just one directed adjacent pair, starting
at −2. The sum is −2. Thus v=±1 and **m is odd**.

For p≥7 the witness has no opposite pair. Hence D_X(a,p)=0 for all a.
Write y_t=x_t x_{t+p} and Z_j=Σ_t x_t t^j modulo p. Sum the identity
with weight a to obtain

    0=2 [ (Σ_t y_t) Z₁ − m Σ_t t y_t ].

If m=p and some opposite pair is occupied, then 0<Σ y_t<p because
the sum is even. We obtain Z₁=0. If no such pair is occupied, every
residue modulo p must occur once, again giving Z₁=0.

This contradicts a third moment of the defect. Summing a²b D_X(a,b)
modulo p gives

    2 Σ_{u,v,t∈X} (u−t)²(v−t)
      = 2 [−m² Z₃ + 3m Z₁ Z₂ − 2 Z₁³].

At m=p and Z₁=0 this vanishes. For A we have Z₁=0, Z₃=18, m=3 so
the value is −324, nonzero. Thus 0<m<p. The opposite-pair premise
fails at p=5. We check this length directly.

## Recover the occupancy at large primes

Project by setting U_j=x_j+x_{j+p} for j modulo p. The sum of D_X(a,b)
over the four lift choices for a,b gives the analogous weighted
defect D_U. This is the defect of the projected three-mark witness.
For p≥23 the [polynomial proof](../180-witness/PLAN.md) applies to
these weights up to the final binary step. Indeed the formal moment
series, the product identities and the equations for the first
three unknowns are linear in the weights at each individual tap
before multiplication. The total weight m is invertible. The [integer
certificate](../180-witness/certificate.csv) uses only equations through
weight eight, hence degree nineteen. The denominator factor and all
divisions are valid for p≥23.

After centering U modulo p we get a polynomial f of degree at most
three representing

    U_j − (m/3) 1_Y(j)

on all residues, where Y=A or −A modulo p. Off Y the polynomial
f(f−1)(f−2) vanishes at p−3>9 points. It must vanish identically.
Thus U is a constant c off Y. It also has one constant value c+d
on Y since the three possible occupancies remain distinct modulo p.
The integer defect D_U=d³ D_Y forces d=±1. Consequently m=cp+3d.
The case c=1 gives even m. For c=2 the count exceeds p. This leaves
c=0 and m=3. An oriented triple of distinct marks realizing any
nonzero entry of D_A then determines all three positions in X.

## How to test the primes below 23

For 2p=10,14 count all binary rings up to rotation, accepting either
sign of the full defect. Predict exactly four accepted rings, namely
the two three-mark mirrors and their complements. Record `census.csv`.

For p=11,13,17,19 use the following finite reconstruction, independent
of the large-prime certificate. Translate U to have Z₁=0 modulo p.
Try all odd m from one through p−2 and all values of Z₂ and Z₄.
For odd d<p compute

    B(d,r)= Σ_{i=0}^r Σ_{j=0}^{d−r}
             (−1)^(d−i−j) binom(r,i) binom(d−r,j)
             Z_i Z_j Z_{d−i−j}.

Twice this number is the sum of a^r b^(d−r) D_U(a,b). Its value
must agree with A. The equations at r=1 determine the unknown odd
moments Z_d in order at d=3,5,7. The coefficient is −m² and
Z_{d−1} only occurs multiplied by Z₁=0. In particular Z₃=162/m².

For d=9,11,…,p−2 first solve the equation at r=3 minus the equation
at r=1 for Z_{d−3}. The term in Z_d cancels. The divisor is

    m Z₃ [binom(d−3,3)+1−binom(d−1,3)+binom(d−1,2)]
        = −m Z₃ (d−2)(d−7)/2,

nonzero modulo p. Then solve the equation at r=1 for Z_d. Require
all remaining comparisons at this degree as filters. This leaves
known moments through p−5. For each surviving triple (m,Z₂,Z₄)
the polynomial

    F(X) = −Σ_{j=0}^{p−5} Z_j X^(p−1−j)

has those moments by summing field powers. As in 180 all other
possibilities differ from F by an arbitrary cubic. Try each of the
81 assignments of ternary values at 0,1,2,3 to determine this cubic.
Require the result to be ternary everywhere and have integer sum m.
Finally require the full integer D_U=D_A. Predict only A itself
survives at each length. Save counts after filtering in `small.csv`.

Challenge the argument in `controls.csv`. Check the parity-weighted,
opposite-pair and cubic equations at A for p=5,7,11,13,17,19,23,29.
Require the predicted failure of the opposite-pair assumption at five.
For p≥7 take U=1+1_A. This preserves D_U and introduces even total
weight p+3. Lift this U with occupied singletons chosen at the even
member of each opposite pair. Verify that the projected defect alone
cannot reject it but the parity-weighted comparison fails. This tests
the need to go beyond the projected information.

Recheck the small cases by solving for moments via different
polynomial coefficients and reconstructing U through a separate
linear system. Keep any extra projected candidates and test all
their lifts if needed. The large-prime result depends on the
independent verification of 180. The only direct binary enumerations
promised here are the two smallest rings.
