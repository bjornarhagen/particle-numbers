# 211 · Can small primes produce extra closest pairs?

We predict the [197](../197-powers/) classification holds at
n=pᵉ for each p=5,7,11,13,17,19 and e≥2. Up to rotation there
should again be just the following pair and its complement.

* Put marks at 0, floor(n/3)−1 and floor(2n/3)−1.
* Reflect these three marks for the second ring.

Here closest means attaining the positive lower bound of [172](../172-precision/)
for the distance between different tables of directed triple
counts, as measured there. [178](../178-nearest/) reduced the
question to a difference under reflection and [180](../180-witness/)
covered the first powers. The difficulty with higher powers here is
that the formal series in 197 include division by small primes.
We propose changing coordinates and solving a finite part of the
equation without using any factorials.

## Use a rational coordinate

Follow [the first reduction of 197](../197-powers/PLAN.md#reduce-the-problem-to-one-point).
Multiply the slot labels by three, a permutation, and choose one
of the two orientations. Put A(z)=z⁻²+z⁻¹+z³, and X(z)=Σ zⁱ over
the relabeled marks of the first ring. Write B_X=X(z)X(w)X(v),
v=(zw)⁻¹, and use * for simultaneous inversion. We have

    B_X−B_X* = B_A−B_A*          modulo zⁿ−1, wⁿ−1.          (1)

In characteristic p the moduli are (z−1)ⁿ,(w−1)ⁿ. Set

    z=(1+x)/(1−x),   w=(1+y)/(1−y),   v=(1+r)/(1−r),
    r=−(x+y)/(1+xy),     Y(x)=X(z)=Σ aᵢ xⁱ.

The moduli are now xⁿ,yⁿ up to units, and * sends (x,y,r) to
(−x,−y,−r). Compare every odd homogeneous part of B_X with
the corresponding part of B_A through total degree 23. This is
allowed even at n=25. Use

    V=xy(−x−y),      Pⱼ=xʲ+yʲ+(−x−y)ʲ.

The odd part of B_A starts at degree three with 648V. In fact
A(z)=3+28x²+24x³+… and P₃=3V.

Multiplication of X by zᵇ translates its slots and preserves (1).
In particular z^(j pᵏ)=1+2j x^(pᵏ)+… . If the first nonzero term
of Y is at degree i then we can set a_{i+1} and a_{i+p} to zero
in sequence by translations, keeping that leading coefficient.

## Enumerate all possible initial coefficients

We will start with each possible mark count modulo p, m=a₀.
Compare all coefficients at each odd degree D starting at three,
keeping all possible branches modulo p, with the two translation
choices fixed as above. Reaching a given degree requires agreement
at all earlier odd degrees.

### m nonzero

Set a₁=aₚ=0. In degree three the comparison is m² a₃ P₃=648V.
For D=5,7,…,23 the only new terms to solve for are

    m² a_D P_D + m a₃ a_{D−3} (P_{D−3} P₃ − P_D).         (2)

Indeed an odd coefficient of index D only meets two constants.
The even index D−1 would need a₁. The even index D−3 needs
a₃ and a constant, since a₁=0 and higher terms in r raise the
degree by an even number. Keep every solution of (2), subject
to aₚ=0 when it applies.

### m zero

Degree three gives a₁³=648. For each root set a₂=a_{p+1}=0.
At D≥5 the new odd coefficient is a_{D−2}, with multiplier
a₁² V P_{D−3}. That power sum has a nonzero pure coefficient
since D−3 is positive and even. No larger index can contribute.
An even index D−3 would need a₂, which vanishes. The new even
coefficient is therefore a_{D−5}, first needed at D=9. Try all
its possible values, fixing a_{p+1}=0 if it occurs. Its occurrence
can be quadratic, so we will solve for the odd coefficient only
after fixing the even one.

### Predictions

Expect no survivors for m=0 and exactly the predicted normalized
prefixes through degree 20 for all other m. These come from

    X=λ A(z^σ),    λ=m/3,     σ∈{1,−1},     λ³ σ=1,        (3)

translated to set a₁=aₚ=0. Any difference through degree 20
leaves the corresponding case open, even if no binary examples
are known. A candidate still has to satisfy (1) in higher degrees
and to represent a binary list of slots. Tests will retain the
known higher odd coefficients too, with a separate comparison
projected to degrees 0 through 20.

## Why a short prefix would suffice

Assume the predictions about the prefixes. Undo the translation
of (3) on both sides of the agreement, so that

    F=X/(λ A(z^σ))=1+u,    order d of u in x ≥21.

Write H=F(z)F(w)F(v)−1, I=(H−H*)/2, E=(H+H*)/2,
and T=(B_A−B_A*)/(B_A+B_A*). The denominator has constant
54. Equation (1) gives

    I+σ T E=0.                                            (4)

Here T starts with 24V. Through degree 2d−1 replace H by
u(x)+u(y)+u(r), using the rational coordinate for its arguments.
Stop once d≥n−1.

If d is odd, (4) forces P_d=0, so d is a power of p by the
binomial argument of [197](../197-powers/PLAN.md#which-lower-orders-can-survive).
Then multiplying F by z^(j d) for suitable j eliminates that term
by translating the slots. Repeat until the order is even.

If d is even with d≤n−3, (4) in degree d+1 forces the coefficient
of x^(d+1) in u to vanish unless d+1 is a power of p. In that
case we can again eliminate that next term by translation. Then
degree d+3 requires P_{d+3}=k V P_d for some nonzero k. For
d=n−3 this fails even on the mixed terms, since P_n=0 and
V P_d has coefficient −2 at x^(n−1)y. For d<n−3 compare the
coefficients at y,y³ to get k=(d+3)/2 and (d+1)(d−4)=0
modulo p as in 197. If d≡4 then

* at p=5 this is also d≡−1,
* at p=7 it would give k=0,
* at larger p comparison at y⁵ gives 21 against 35/2, impossible
  since d>4.

For d≡−1 the identity

    −P_{d+3}+V P_d =
        (x²+xy+y²) [(x+y)^(d+1)−x^(d+1)−y^(d+1)]

forces q=d+1 to be a power of p. We have 21<q<n and q≥25.

## The last possible obstruction

Suppose d=q−1 as above. Write u(x)=c x^q h(x), h(x)=1/x+O(1).
Set H₀ equal to σ times the even part of h, and J equal to the odd
part of h. Through degree q+10, below both n and 2d, (4) gives

    x^q [H₀(x)−H₀(r)+T(J(x)−J(r))]
    + y^q [H₀(y)−H₀(r)+T(J(y)−J(r))] = 0.

Indeed r^q=−(x^q+y^q)/(1+x^q y^q) and we may ignore this last
denominator at these orders. T is divisible by xyr since its
numerator vanishes on x=0, y=0 and x+y=0. So the brackets are
ordinary series. After the indicated multiplications their terms
cannot overlap up to degree q+10. Each bracket must vanish
through degree ten.

In the first bracket substitute y=−(x+r)/(1+xr) so x,r are
the new coordinates. Expand T as

    T=α(r)x + β(r)x² + γ(r)x³ + …

where by hand α=−24r²+264r⁴+… and β=−24r+552r³+… .
The constant in x forces H₀(r)=H₀(0)+α(r) to degree ten.
The linear term gives α J=β through degree nine, so
J=1/r−12r+… . The quadratic term requires

    −24 + γ − 12α − β J = 0

through degree eight. Multiplying by α, we need through degree ten

    R=α(−24+γ−12α)−β²=0.                                (5)

Expect [r⁸]R=15360, excluding p≥7, and [r¹⁰]R nonzero
modulo five where the earlier coefficient vanishes.

One check on (5) uses D=z d/dz, now with z=(1+r)/(1−r),
and U=(1/2)D log(A(z)/A(1/z)), interpreted by logarithmic
differentiation. In characteristic zero the following identities
follow by expanding in x through degree three,

    α=−2U,   β=−2DU,
    γ=8−(2/3)U−(4/3)D²U+(8/3)U³.

Indeed log((1+x)/(1−x))=2x+2x³/3+… and T is the hyperbolic
tangent of half the logarithm of B_A/B_A*. Only the first three
Taylor coefficients are needed, with no division by the small
primes under test.

If (5) fails as predicted, the translation steps can stop only
at d≥n−1. Return to z. The difference between X and (3) is
then a multiple of (z−1)^(n−1)=1+z+…+z^(n−1) modulo zⁿ−1.
The coefficients outside the three specified slots all agree,
and the three coefficients on those slots differ from that
common value by the same nonzero λ. Binary entries force the
example or its complement. Both attain the lower bound by 172,
and undoing the permutation gives the original pair or its
complement up to translation.

## Tests and rejection rules

* In `branches.csv` record the number of surviving prefixes by
  p,m and odd comparison degree 3 through 23. Compare the final
  sets through degree 20 to (3), including for all excluded m.
  Record the first degree at which agreement through all known
  positions holds and whether it persists. Never prune a branch
  for failing to match (3). Stop the test for a prime and mark it
  unresolved if more than 100,000 prefixes survive a degree at
  that prime.
* Compare full coefficient lists symbolically. The driver will
  expand the degree-D forms at x=1,y=t, keeping **every**
  coefficient of t. The checker will use the independent basis
  (x+y)^(D−2j)(xy)^j for symmetric forms. These polynomials
  have distinct lowest exponents of y. Testing a few field
  directions could lose a multiple of xᵖy−xyᵖ.
* In `lift.csv` record all four series α,β,γ and R through
  degree ten, checking (5) by both direct division and the
  derivative identities above. Verify all denominators are units
  at the six primes and report the first nonzero order of R at
  each prime. Include p=3 as a control where division by the
  constant term of B_A+B_A* fails.
* In `controls.csv` test the proportionality P_{d+3}=k V P_d
  by complete polynomial comparison for d=4 and all even
  d=6,…,p²−3 at each of the six primes. Use only mixed terms at
  d+3=p². Expect exactly d=4 and d=p−1 to pass (the same
  value when p=5). Include d=p²−1 at n=p³ as a passing
  comparison, showing why (5) is needed. For each predicted
  normalized prefix in (3) test translations by 1 and by p
  through degree 23. Verify that each still obeys (1) and that
  normalization recovers the same prefix. Try adding x² instead.
  Expect failure at degree five.
* Require independent exact checks of all outputs. If the prefix
  tests, lifting obstruction or derivation fails, limit the result
  to primes where all requirements hold. This is a question of
  distinguishability under specified measurements. We infer no
  law of wave evolution or of the distribution of primes.
