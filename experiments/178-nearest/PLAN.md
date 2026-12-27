# 178 · Are the closest pairs forced to be mirrors?

Use [172](../172-precision/)'s equal-weight readings on n≥6 binary
slots. Count all ordered triples including repeated taps,

    T(d,j)=Σ_i x_i x_{i−d} x_{i−j}.

Among two rings with **different** T measure the largest absolute
difference of normalized readings. By 172 the smallest possible distance
is 2/(n K² h), with K=floor(2n/3), h=floor(n/3). Here we ask what
happens **at equality**. The original calculation counted one closest
table pair at n=6 and two at each n from seven through thirteen. Three
marks and their complements explain these counts. [162](../162-history/README.md#one-number-out-of-171)
also supplies six-mark examples at n=6q+3 for q≥2.

Predict that every closest pair is related by reflection and rotation.
Prime n is sufficient, and the argument below predicts the same at every
composite n. The possible vanishing of one Fourier comparison is a
different question from the conclusion about mirrors.

## Just one oriented triangle can change

Write Y for the raw entries of 172, P_s=Y(s,s), C(d)=T(d,0).
Assume two different T tables attain the minimum. Each raw difference
is at most 2s²t/(K²h). Thus the first column agrees for s<K and the
diagonal agrees everywhere, since the difference of mark counts is
zero and 2K/h<6. The first column gives the pair counts through
K−2 by the formula of 172. If that leaves the lag floor(n/2) open,
use C(0)+…+C(n−1)=m² and reflection symmetry C(d)=C(n−d),
where m is the mark count. Now even Y(K,1) agrees by that formula.
This last step matters at h=2.

The pair counts fix the parity of each entry. Apply the cutoff of
[172](../172-precision/PLAN.md#how-to-omit-less-precise-readings).
Of the retained measurements only (K,h) can differ. Indeed the ratio
s²t/(K²h) is strictly below one on the other retained interior
entries. The difference at (K,h) must be ±2 because the retained data
alone determine T.

The three-mark witness A of 172, in one of its two orientations, has
exactly these retained differences against its reflection −A. Hence

    T_X − T_Y = T_A − T_{−A}.

The point needing care is that the two pairs need not have the same
*number* of marks. All reconstruction operations on exact retained
entries in 172 are linear except the marginal using (m−2)C(d).
This marginal has zero difference for either pair. Thus every linear
subtraction in the reconstruction gives identical differences as well.
Conversely this T identity implies equality at the minimum since every
Y is linear in T.

## Frequency test for reflection

For a mark set X write X(k)=Σ_{j∈X} exp(2πi k j/n), with frequencies
modulo n. Here m now denotes a frequency. For k+l+m=0 put B_X(k,l)=X(k) X(l) X(m). The Fourier
transform of T is exactly B_X with the corresponding sign convention.
Equal pair counts give |X(k)|=|Y(k)|. Therefore at every triangle of
frequencies B_X and B_Y have equal absolute value. Their difference
is B_A−conj(B_A), purely imaginary.

Where that difference is nonzero they must be conjugates. If it is
nonzero on k=1 and all l=1,…,n−2, none of the individual Fourier
coefficients vanishes. Put r(k)=Y(k)/conj(X(k)). Then |r(k)|=1
and r(−k)=conj(r(k)). It follows that

    r(1)r(l)=r(l+1)     for 1≤l≤n−2,

giving r(k)=r(1)^k and r(1)^n=1. Thus Y is a shift of the reflection
of X. A zero difference at a few triangles need not obstruct this
argument.

## Where can the frequency test fail?

Only use nonzero k,l,m throughout the comparison below. For
x,y,z on the unit circle with xyz=1 write S=x+y+z. Then

    S−conj(S) = (x−1)(y−1)(z−1).

In particular S has nonzero imaginary part when x,y,z are each
different from 1.

### When 3 divides n

Use A={0,h−1,2h−1} or its reflection and put x=exp(−2πi k/n),
similarly for y,z at l,m. For the displayed orientation A(k)=1+u x,
with u=2 at multiples of three and u=−1 otherwise. The three u's
are all equal or one is 2 and two are −1 since k+l+m=0 modulo
three. Expanding the product gives

    Im B_A = −2 Im S    if all three agree,
    Im B_A =    Im S    otherwise.

So no nonzero frequency triple has a vanishing comparison here.

### When 3 does not divide n

Multiplying all positions by three and translating by five takes
A={0,h−1,K−1} to {0,1,5}. This reindexes the frequencies by an
invertible multiplier and preserves their orders. For the argument
let x=exp(2πi k/n), and similarly y,z, in the new coordinates. Write

    P(t)=1+t+t⁵=(1+t+t²)(1−t²+t³).

In P(x)P(y)P(z) the first factors multiply to a real nonzero number
because 1+t+t²=t(1+2 Re t) and 3 does not divide n. Expansion gives

    Im [(1−x²+x³)(1−y²+y³)(1−z²+z³)] = (|S|²−3) Im S.

For example, the mixed sum Σ_{i≠j} t_i² t_j³ equals
S Σ_i conj(t_i)²−conj(S) with t_i=x,y,z. The only way to lose the
imaginary part is |S|²=3. With a=x/y, b=y/z, c=z/x this is equivalent
to

    (1+a)(1+b)(1+c) = 2,

since abc=1 and the sum of a,b,c and their conjugates is |S|²−3.

### Only eighth roots can cause the loss

All a,b,c are nth roots of unity. Raise all three simultaneously to
each exponent relatively prime to n, then multiply the resulting
identities. These substitutions preserve rational polynomial equalities
at a primitive nth root. One proof uses the monic irreducible factor
F containing that root in t^n−1 over the rationals. By Gauss's lemma
these monic factors have integer coefficients. If raising the root
to a prime p with p not dividing n took it to a root of a different
factor G, then F would divide G(t^p). Reduction modulo p would make
F and G share a nonconstant factor because G(t^p)=G(t)^p there.
But t^n−1 is square-free modulo p. Iterating over prime factors of
the exponent gives the claimed substitutions.

If a has order d, these powers run uniformly through primitive dth
roots. Every unit modulo d lifts to a unit modulo n by the Chinese
remainder theorem, and each fiber has the same size. The product of
the 1+a terms in absolute value is |Φ_d(−1)|^(φ(n)/φ(d)), using the
cyclotomic polynomial Φ and Euler's totient φ. Divide the exponent
of two in this product by φ(n). Its contribution is

* 1 if d=1
* impossible for d=2, because the product vanishes
* 1/2^(j−1) if d=2^j, j≥2
* zero for every other order.

Indeed Φ_{2^j}(t)=1+t^(2^(j−1)) for j≥1. For d with an odd divisor
greater than one, Φ_d(1) is odd since ∏_{r|d,r>1} Φ_r(1)=d and the
powers of two already account for every factor of two. Values at
−1 have the same parity.

The three contributions must add to one. Order one is impossible.
For a=1 we get b+c=−1 with c=conj(b), forcing order three.
Two terms of order four force the third to be 1 or −1. This leaves
only orders 4,8,8. All x,y,z then have order dividing eight, since
x³=(x/y)(x/z), and similarly for y,z, and 3 is invertible modulo n.
Thus 8 divides n. Testing eighth roots gives exactly permutations
of exponents (1,3,4) or (7,5,4) in units of an eighth turn. This list
is invariant under multiplication by three modulo eight.

Consequently at every n>8 the generator chain above contains no
vanishing comparisons. The same holds at n=6,7. At n=8 some frequency
tests vanish and we need a separate check of the reflection claim.

## Independent prime check

For a prime n≥7, A consists of three distinct sites with all three gaps
different. Subtract their mean modulo n to obtain positions u₁,u₂,u₃
summing to zero. None vanishes because no site is the midpoint of
the other two. Suppose B_A(k,l) were real with all three frequencies
k₁,k₂,k₃ nonzero and summing to zero modulo n. Its terms with repeated
sites are real in aggregate, as they depend only on pair counts.
The remaining six terms are nth roots with exponents

    z_π = Σ_i k_i u_{π(i)}    for the six permutations π.

Their sum equals the sum with all exponents negated. Since the minimal
polynomial is 1+t+…+t^(n−1), the exponent multisets agree. Indeed
the difference of their counting polynomials has degree below n and
is zero at 1. Their third power sum must vanish modulo n. But expansion
gives

    Σ_π z_π³ = 81 k₁ k₂ k₃ u₁ u₂ u₃   modulo n.

The identity follows by using k₃=−k₁−k₂ and u₃=−u₁−u₂. Both sides
are symmetric homogeneous cubics separately in k and u, each with
zero sum of arguments, so each is proportional to the two products.
Evaluating at k=u=(1,1,−2) gives the coefficient 81. This contradicts
the nonzero factors. This argument uses primality in an essential step
even though the mirror property itself extends to composite lengths.

## Tests and controls

Use exact integer and polynomial arithmetic.

1. Save `census.csv` and `examples.csv`. Compare **all** binary rotation
   classes at lengths 6 through 19. Also compare all six-mark rotation
   classes at lengths 20 through 31. For each size and mark count report
   pairs at the minimum distance from 172, their masks and whether one is
   a reflection of the other. Count unordered ring pairs separately
   from unordered T-table pairs. No prediction that they agree is needed.
   One calculation can test differences of T against the unique defect.
   Another should use actual paired readings and recover the closest
   pairs without assuming reflection. Include the n=8 exhaustive check.
   We expect only three marks and complements through thirteen as already
   suggested by the counts. Predict exactly those also at primes through
   nineteen. Expect additional six-mark examples at 15,21,27 and their
   complements wherever tested. Challenge this by retaining any other
   examples.
2. In `roots.csv` compare all nonzero frequency triples summing to zero
   at n=6,…,80 and n=137. Evaluate the original three-site polynomial
   against its conjugate by cyclotomic reduction. Check the exact
   exception list. Predict twelve lost comparisons precisely when 8
   divides n and 3 does not. Expect the k=1 chain to lose two entries
   at n=8 alone. Include checks of the prime cubic formula, the eighth
   roots, the products over primitive roots and the two expansion
   identities. A checker can independently compare the imaginary
   parts through integer sums over primitive roots.
3. The tests do not classify all possible cardinalities or prove that
   larger primes must have the same list of examples. A larger example
   disproving that extrapolation would leave the reflection conclusion
   intact.
