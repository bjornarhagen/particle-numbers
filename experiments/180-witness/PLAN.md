# 180 · Is the closest prime pair always three marks or its complement?

On prime rings through nineteen [178](../178-nearest/) found exactly
two closest pairs in the [paired history](../172-precision/). One
uses three marks, the other all but three. At fifteen slots this
classification already fails, though the two rings are still mirrors.

Predict the two-pair classification for **every prime p≥7**. We will
try a finite system of moment identities to settle all large primes
at once. The rank calculation is a test. Failure to certify full rank
would leave the general claim open.

## Start with the exact defect

For a closest pair, orient the first mask X so its directed triple
table minus that of its reflection equals the signed difference for
the three-point witness of 178. By the [reflection proof](../178-nearest/PLAN.md),
this captures every closest pair. Under the invertible dilation by
three the witness is a translate of

    A={−2,−1,3}.

Apply the same dilation to X. Translate the m marked residues of X to
have mean zero modulo p. This is possible since 0<m<p. All further
arithmetic for a particular prime is in the field of residues modulo p.

Consider the formal series

    M_X(t)=m⁻¹ Σ_{x∈X} exp(xt),     log M_X(t)=Σ_j b_j t^j.

Use only degrees below p, so every factorial and the denominators in
logarithm and exponential series used here are invertible. In the formal
variables x,y,z with x+y+z=0, the product M_X(x)M_X(y)M_X(z) is an
exponential generating function for differences among three marks.
For example the exponent from a triple of marks a,b,c is
(a−c)x+(b−c)y. The differences can be reduced modulo p. Reflection
negates all three variables. Thus equality of the oriented defects
gives equality of **odd parts** of the two products after multiplying
by m³ for X and 27 for A.

Write P_j=x^j+y^j+z^j, U=−xy−xz−yz, V=xyz. The identity

    Σ_{j≥1} P_j t^j/j = −log(1−U t²−V t³)

follows by factoring the cubic. Monomials U^a V^b of the same total
degree 2a+3b are independent after substituting z=−x−y. Their least
powers of y are b, all different. Define E_X=Σ_{j even} b_j P_j and
O_X=Σ_{j odd} b_j P_j. Use subscript A for the witness. Centering
removes the degree-one term. Put ρ=27/m³. The odd-part equation is

    exp(E_X−E_A) sinh(O_X) = ρ sinh(O_A).

The third log coefficient for A is one because its third moment is
six. As P₃=3V, the first term of O_X must be 3ρV. Set

    E = E_X−E_A,     H = sinh(O_A)/(3V),     Z = O_X/(3ρV).

Both H and Z start with one. Apply the inverse of sinh as a formal
series. Its coefficients follow by integrating (1+t²)^(−1/2). Then

    Z = Σ_{j≥0} α_j (9ρ² V²)^j H^(2j+1) exp(−(2j+1)E),
    α_j = (−1)^j binom(2j,j) / (4^j(2j+1)).

After dividing by V, compare terms of degree 2r only for 2r+3<p.
Use weight r, so U has weight one and V² weight three.

## Only three quantities remain free

The terms of weight r in E and Z are multiples u_r L_r and v_r N_r
of the following polynomials (r≥1). Listed coefficients use monomials
U^(r−3i)V^(2i), i=0,…,floor(r/3).

    L_r = P_{2r}/2,             L_{r,i}=r binom(r−i,2i)/(r−i),
    N_r = P_{2r+3}/[(2r+3)V],  N_{r,i}=binom(r−i,2i)/(2i+1).

Both constant-index coefficients equal one. Compute the weight-r
right-hand side of the formula for Z with u_r temporarily zero,
calling the result C_r. The only omitted term is −u_r L_r. Hence

    C_r = v_r N_r + u_r L_r.

At weights 1 and 2 let u₁=a, u₂=b be free. For each r≥3 the
coefficients at i=0 and i=1 uniquely fix u_r and v_r. The divisor
L_{r,1}−N_{r,1}=(2r+1)(r−2)/6 is invertible. For i≥2 we now have
extra equations, starting at r=6. Everything in these equations is
a polynomial in just

    a, b, c=ρ²−1,    of weights 1,2,3.

Each extra equation has weighted degree at most r. Indeed every
factor involving c costs weight three, and the u terms obey the
same weighted bounds by induction. At a=b=c=0, E=0 solves the system
and Z=O_A/(3V). Thus the extra equations have no constant term.

## The rank test

Compute the identities over the rationals first. For a cutoff D,
include every extra equation of weight r≤D multiplied by every
monomial in a,b,c of weight ≤D−r, including 1. Regard these as
linear equations in all **nonconstant** monomials of weight ≤D.
Clear denominators row by row. Check that the denominators cleared
only involve primes at most 2D+3. If dividing out content of integer
rows, divide only by factors with these same small primes.

* Try D=13,14,15,16,17,18 in order, stopping at the first full column
  rank modulo 1009. Predict a success by D=18. For that D take square
  row selections independent modulo 1009. Use forward and reversed
  orders and cyclic shifts by fractions j/8 of the row count, j=1,…,7.
  Stop once the absolute integer determinants have greatest common
  divisor one after all factors ≤2D+3 are removed. Expect the reduced
  gcd to reach one. Save sizes, ranks and determinant data in
  `rank.csv` and selected row indices in `certificate.csv`.
* If a gcd other than one remains, test row selections modulo primes
  dividing it up to 257, and try the remaining cutoffs up to 18 if
  needed. A remaining divisor is an exception to the argument until
  checked. Record failures and retain the scope of any partial bound.
* If full rank is proved for all p>2D+3, then for each such prime
  a=b=c=0. A single invertible minor for each prime suffices. For the
  smaller primes from 23 through 2D+3, and any larger unresolved primes
  through 257, test the system directly over that field. Use
  r≤min(18,(p−5)/2) and only the values of c coming from 1≤m<p.
  Predict the only surviving triple is (0,0,0). Save `primes.csv`.

## How the moments give the marks

When (a,b,c)=(0,0,0), the uniqueness at every higher r continues
through r=(p−5)/2, regardless of the smaller cutoff used to force
these three values. It gives E=0 through total degree p−5 and
O_X=ρ O_A through degree p−2. Since ρ²=1, this identifies M_X
through degree p−5 with M_A or M_{−A}. Call the chosen set Y.
Thus the function on field elements

    f(t) = 1_X(t) − (m/3) 1_Y(t)

has all power sums Σ_t t^j f(t)=0 for 0≤j≤p−5. This forces f to
be a polynomial of degree at most three. Indeed the equations have
rank p−4 by the Vandermonde determinant. The four functions 1,t,t²,t³
satisfy all equations since power sums of the field vanish through
p−2. For a positive exponent below p−1 multiply all arguments by
a nonzero element whose power differs from one. Such an element exists
by the degree bound on polynomial roots.

Outside Y the polynomial f(f−1) vanishes. It has degree at most six
and at least p−3 roots. For p≥11 it is identically zero, forcing f
constant. Thus either X=Y or X is its complement. Undoing the affine
change of slots gives just the three-mark witness and the complement
of its reflection, with the opposite orientation allowed.

## Controls

Use `controls.csv` for the following tests.

* Check every binary ring up to rotation on the small primes 7,11,13,
  17,19 by its oriented triple defect, independently of the field
  argument. Predict one three-mark pair and its complement each.
  At p=7 the polynomial root bound alone is insufficient. At p=2,3
  even the denominators fail and those lengths are outside the problem.
* At 15 slots check the six-mark pair in [178](../178-nearest/examples.csv)
  as a failure of the proposed classification without the prime
  hypothesis. Check that dividing by the mark count modulo 15 fails.
* Challenge the reconstruction by omitting the first extra equations.
  At D=12 there are only 79 rows for 101 columns. Rank alone cannot
  identify a,b,c by solving for all monomials at this cutoff.

The checker should rederive the equations independently, for example
from the original sinh equation without taking its inverse. Those
equations may differ by earlier rows multiplied by polynomials.
Check that the same rank implication holds. Use exact integer
determinants or a separately verifiable integer certificate. No
statistics about larger primes substitute for the rank proof.

## A failed forecast found before scoring

The full-column-rank forecast above fails at **every** cutoff, even
before computing the rows. Keep just the top weighted parts of the
equations. This replaces H with 1, since its terms of positive weight
are constants in a,b,c. It replaces 1+c by c. The leading equations
describe an abstract series whose triple product has only the odd
term proportional to V. An example is

    M(t)=exp(−t)(1+t),    M(x)M(y)M(z)=1−U+V.

The logarithm starts with −t²/2+t³/3−t⁴/4. Thus u₁=−1, u₂=−1/2
and the leading scale is ρ=1/3. Substituting a=−1,b=−1/2,c=1/9
therefore annihilates every highest-weight equation. On the columns
of weight D take these monomial values and on all lower columns
take zero. This is a nonzero vector killed by the rectangular matrix
at every proposed D. It has zero entries at the columns a,b,c, so
it need not prevent recovering those three quantities.

### Revised test, also fixed before scoring

Keep the ranks at D=12,…,18 modulo 1009. Verify the null vector
above exactly. Now test whether the row span contains the three unit
vectors at a,b,c. Forecast that this weaker certificate succeeds at
some D through 18. Failing that, extend up to D=22 at most. Rank
deficiency by itself no longer counts as failure of this revised test.

At a passing cutoff select independent rows and pivot columns modulo
1009. Solve on that square submatrix for rational combinations of
the rows giving each of the three unit vectors. Require exact
verification over the **full** set of columns. Instead of a greatest
common divisor of full-rank minors, use the gcd of the common positive
denominators of the verified certificates. The same prime logic applies.
Save selected row indices, integer multipliers and denominators in
`certificate.csv`. Choose forward order first, then the other orders
above if a large-prime factor remains. For exceptional primes use the
direct finite-field tests above, with the ceiling on r extended to
the chosen cutoff. If a,b,c do not all follow, test separately whether
the available equations force any one of them, or common powers a²,
b²,c², then a³,b³,c³. Over a field a vanishing power implies the
variable vanishes.

If a direct test at a smaller prime admits extra solutions, try to
continue the moments through degree p−5. Reconstruct the possible
indicators as a fixed polynomial plus an arbitrary cubic. Test whether
any binary indicator has those moments. For this last step four
binary values fix the cubic by interpolation. Keep an unresolved
case as a limitation if a necessary condition alone cannot reject it.
A modular rank diagnostic may guide the choice of algorithms. Every
positive result still needs an exact certificate and a separate check.
