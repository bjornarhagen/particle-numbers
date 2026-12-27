# 197 · Do three marks still suffice at prime powers?

At a prime length [180](../180-witness/) found only two closest
pairs under the normalized measurements of [172](../172-precision/).
Each is a reflection pair. One uses three marks and the other uses
three empty slots. At powers of three [188](../188-columns/) found
many more pairs. Does the repeated prime itself cause the exceptions?

**Prediction.** At n=pᵉ for any prime p≥23 and integer e≥1 there are
again exactly two closest pairs, up to rotation. Use

    {0, floor(n/3)−1, floor(2n/3)−1}

and its reflection. Exchange empty and marked slots for the other
pair. We aim for a proof valid at every exponent e. The numerical
tests target a possible finite set of exceptional primes in one
branch of the proof. If any survive, report the exclusion explicitly.
We make no prediction here for powers of smaller primes.

## Reduce the problem to one point

Let X be the marked slots in one ring of a closest pair, m=|X|.
[178](../178-nearest/) shows the second ring is a mirror and the
change in triple counts under reflection is exactly that of the
example above, interchanging the pair if necessary. Multiply the
slot numbers by three, a permutation respecting sums. Up to a shift
by three the example is now A={−2,−1,3} for both residues of n
modulo three. This relabeling is applied to the triple counts
*after* imposing the closest condition.

Use Laurent polynomials X(z)=Σ_{i∈X} zⁱ and similarly A(z). For
v=(zw)⁻¹ define B_X=X(z)X(w)X(v), and use * to invert z,w,v
together. The coefficient of zᵃwᵇ counts marked triples with
offsets a,b, working modulo zⁿ−1,wⁿ−1. Thus

    B_X−B_X* = B_A−B_A*       modulo zⁿ−1,wⁿ−1.             (1)

Work in characteristic p. The moduli become (z−1)ⁿ,(w−1)ⁿ.
So every homogeneous degree below n is available at z=w=1.
At degree n only the pure terms in the two increments can be lost.
Multiplying X(z) by any monomial zⁱ translates the ring and has
no effect on (1).

For low degrees <p use z=exp x, w=exp y and v=exp r with r=−x−y.
We only use formal power series with invertible denominators. Set

    M(t)=A(exp t)/3,     f(t)=odd part of log M(t)=t³+O(t⁵),
    U(t)=f′(t)=3t²+a t⁴+b t⁶+c t⁸+…,
    V=xyr,   P_j=xʲ+yʲ+rʲ,   O=f(x)+f(y)+f(r).

In particular B_A−B_A* has leading term 162V. One useful expression
for U is

    [−3 cosh t +2 cosh(4t)+cosh(5t)] /
    [3+2 cosh t+2 cosh(4t)+2 cosh(5t)].

## First case, the mark count is divisible by p

Now X(1)=0. Write X(exp t)=β t+O(t²). Equation (1) in degree three
requires β³=81, hence β≠0. Define J(t)=X(exp t)/(β t),
L(t)=even part of log(J(t)/M(t)) and g(t)=odd part of log J(t).
Separating even and odd terms in (1) gives

    exp(Σ L) cosh(Σ g) = sinh(O)/(3V)

where Σ runs over x,y,r. The equation is valid through total degree
18, using (1) through 21. At x=0, y=t the right side reduces to
U(t)/(3t²), by comparing coefficients linear in x before division.
Thus exp(2L(t))=U(t)/(3t²).

Eliminate L with this identity. To degree 18,

    R = 3 sinh²(O) / [U(x)U(y)U(r)] − 1 = sinh²(Σ g).
    G = R − R²/3 + 8R³/45 = (Σ g)².

The inverse formula is the series asinh(√R)². The linear term of
g cancels in Σ g, so R must start at degree six or higher. Division
by V in the earlier equation is valid because O vanishes on each
of the lines x=0, y=0, r=0. We can also perform all comparisons
on fixed lines (x,y,r)=t(i,j,k) with ijk≠0 directly.

**Test.** Take the three directions (1,1,−2), (1,2,−3), (1,3,−4).
Form W=G/V² to degree 12. We expect zero lower terms in R through
degree five and a common nonzero W(0)=−5/12 by expansion at x=0.
Take the unique formal square root Z of W/W(0) with constant term
one. It must equal (Σ g)/(3 g₃ V) where g₃ is the cubic coefficient
of g. Thus at every u=3,…,6 the vector of coefficients [t²ᵘ]Z must
be proportional across the three directions to

    (i^(2u+3)+j^(2u+3)+k^(2u+3))/(ijk).

The coefficient test avoids choosing any square root in the field.
Compute every two-row determinant with these two columns over the
rationals. We predict the gcd of the absolute numerators has **no**
prime divisor ≥23 and all denominators are invertible there.
This would exclude the entire first case. A nonzero determinant
modulo p suffices, without dividing by the directional power sum.
Any unexpected lower comparison will be reported separately.

## Second case, the mark count is a unit modulo p

Apply the argument of [180](../180-witness/PLAN.md) up to the
moment comparison, **before** its last use of a binary indicator.
The multiplicities of residues modulo p here may exceed one. The
equations through degree p−2 follow from (1) because they use only
the normalized sums of powers and m≠0. Translate to center the list
by its mean modulo p. As described in [180](../180-witness/), the
integer certificate uses rows of weights at most eight, hence
degrees at most 19. It applies at p≥23. It forces σ=27/m³=±1
and equality of the normalized powers through degree p−5 with
those of A or −A according to σ. Substituting z=exp t preserves
the order of vanishing. Consequently

    λ=m/3,    λ³σ=1,    F(z)=X(z)/(λ A(z^σ))=1+u(z),
    order d of u at 1 ≥ p−4.

These are local series at z=1 since A(1)=3. The step that remains
is to extend the known agreement almost all the way to degree n.

Put H=F(z)F(w)F(v)−1, E=(H+H*)/2, I=(H−H*)/2. From (1),

    I + σ T E = 0,     T=(B_A−B_A*)/(B_A+B_A*).              (2)

Take increments x=z−1,y=w−1 so v−1=r+terms of degree ≥2.
T starts with 3V. Through degree 2d−1 we can replace H by the sum
of u on the three arguments. Stop once d≥n−1.

### Which lower orders can survive?

If d is odd, (2) in degree d forces P_d=0. Thus d is a power of p.
Indeed for odd j, vanishing P_j is the equality
(1+t)ʲ=1+tʲ. Writing j=pᵏ b with p not dividing b, the first
nonconstant coefficient on the left occurs at degree pᵏ.
When d is a power of p, multiply F by z^(−cd), with c the
leading coefficient of u represented by an integer. This translates
X and eliminates that coefficient by the same binomial identity.
Repeat while d is odd and below n−1.

Now take d even, d≤n−3. Split u into its even and odd parts
u₊,u₋ under z↦1/z. Each nonzero part has leading order of its
respective parity. The odd part starts no earlier than d+1.
If it starts there, (2) forces P_{d+1}=0. Use the same translation
to eliminate this coefficient without changing the order-d term.
Then u₋ starts no earlier than d+3.

Equation (2) in degree d+3 thus requires P_{d+3} to be nonzero
and proportional to VP_d. If d=n−3 this fails. In fact P_n=0
and VP_d still has the surviving mixed coefficient −2 at x^(n−1)y.
For smaller d compare the coefficients of y,y³ in

    −P_{d+3} = k (−V) P_d.

They give k=(d+3)/2≠0 and (d+1)(d−4)=0 in the field.
If d≡4, comparison at y⁵ gives 21 against 35/2, impossible
since d>4 and p≥23. If d≡−1 then k=1 and

    −P_{d+3}+V P_d =
        (x²+xy+y²) [(x+y)^(d+1)−x^(d+1)−y^(d+1)].

Thus q=d+1 must be a power of p, with p≤q<n.

### Why the order q−1 fails

Use z=exp x and w=exp y **truncated at degree 12**. This gives
v=exp r to the same accuracy. Substitution in u and inversion
are valid to degree q+8. Indeed an error of order 13 in the
argument first enters u in order at least q−2+13=q+11.
The product term T equals tanh(O) through degree nine. Products
of two u start at degree 2q−2>q+8. No factorial at degree q
is used. Also q+8<n.

Write u(exp t)=b₀ t^q h(t), with b₀ the leading coefficient
and h(t)=1/t+O(1). Take H₀=σ times the even part of h under
t↦−t and J₀ its odd part. Using r^q=−x^q−y^q and odd q, equation
(2) becomes, to degree q+8,

    x^q [ H₀(x)−H₀(r)+T(J₀(x)−J₀(r)) ]
    + y^q [ H₀(y)−H₀(r)+T(J₀(y)−J₀(r)) ] = 0.

The brackets through degree eight have no poles because tanh(O)
is divisible by V. Their terms after multiplication cannot overlap
since q>8. So both brackets vanish through degree eight.
In the first bracket use y=−x−r. The expansion in x is

    T=−U(r)x−U′(r)x²/2 + [1−U″(r)/6+U(r)³/3]x³+….

The constant term forces H₀(r)=H₀(0)−U(r) through degree eight.
The linear term forces U J₀=U′/2 through degree seven. Hence
J₀=1/r+(a/3)r+… . The quadratic term must now satisfy through
degree six in r

    −2−(a/3)U+U′ J₀/2−U″/6+U³/3 = 0.

Multiplying by 12U gives, through degree eight,

    −24 U−4a U²+3 U′²−2 U U″+4 U⁴ = 0.                    (3)

By hand we obtain a=−35/4, b=2401/120, c=−52063/1344.
The degree-eight term on the left is
−84c+36ab−4a³+324=−45. This excludes every p≥23.
The order q−1 at **q=n** escapes this argument, as it should.

### Return to binary rings

After translating, the difference X(z)−λ A(z^σ) has order ≥n−1
at z=1. Modulo zⁿ−1 this leaves only a multiple of

    (z−1)^(n−1)=1+z+…+z^(n−1).

The binary coefficient list is therefore constant away from
three positions and takes the other value on those positions.
Both the example and its complement attain the bound in 172.
Undoing the permutation of the slots recovers exactly the two
predicted unordered pairs.

## Checks and limits

* In `obstructions.csv` record each coefficient of Z and the
  comparison power sum, every pair determinant, their numerator
  gcd, and the form of the gcd after removing factors below 23.
  Require the latter to be one. Record the coefficients of U
  through degree eight and of (3) through degree eight. Verify
  the denominator bound prime by prime by removing only factors
  through 19 from all denominators, including those of W(0) and
  its reciprocal. As a negative control replace Z by a normalized
  sum of odd powers divided by V, with all odd coefficients one
  from degree three to fifteen. Its determinants must all vanish.
* In `small.csv` record at p=5,7,11,13,17,19,23,29,31,37,41,43
  which of the checks are available from degree bounds. Require
  p>19 for the inherited certificate as used here, p>21 for the
  full direction test, p>12 for the local coordinate change above.
  Count possible β and normalized leading square roots 3g₃ from
  β³=81 and (3g₃)²=−5/12 when the latter is a unit. These are
  necessary tests only. Record how many minors survive reduction
  at p>21 and the obstruction (3) at p>12.
* In `controls.csv` test the binomial step for all even
  p−4≤d≤p²−3 at p=23,29. Compare the **full** polynomials modulo p,
  using only the mixed terms when d+3=p². Expect just d=p−1 to
  pass at each size. Include d=4 as a separate control that passes
  the proportionality. At n=p² and p³ also check the actual
  three-mark difference and its complement by counting translated
  triple patterns, including the sign change under complement.
  For this last check evaluate complements by inclusion-exclusion
  at every offset pair in the support of the three-mark table and
  its reflection. Include one off-support pair (0,7) and one
  translated example shifted by p. Check that the complementary
  uniform offset has order n−1 by the geometric series identity.

The driver and checker must use independently derived exact series
and binomial computations. Do not infer an all-exponents result
from the finite controls. A failed determinant, degree or order
argument withdraws the affected claim, even if sampled rings fit
it. This concerns the smallest nonzero distance **between triple
tables** under the readings of 172. It does not give a prediction
of a turn in a wave.
