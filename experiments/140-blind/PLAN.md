# 140 · What makes a cubic memory go blind?

The pair that spoiled the tuning prediction in [135](../135-margins/) gave the
exact blind retention in [137](../137-optimum/). This follow-up starts from
the cyclic gaps of that pair. It asks whether changing those gaps gives a
whole family, whether anything else produces such a tie, and what a second
observation would buy.

## Rearrange three gaps

Take positive integers a < b < c. Set d = b+c−a and n = 3(b+c). Start with
a mark at zero and use these successive clockwise gaps, including the return
to zero.

    X    c a d a b d
    Y    a d c a b d

For a,b,c = 3,4,5 these are the orientations of 137. In the new examples
both rings have the same multiset of single gaps and the same multiset of
sums of two neighboring gaps. Of the three distances to opposite marks,
one is a+c+d on each ring. The other two on X are 2a+d and a+b+d. On Y
they are a+b+c and a+c+d. The first entries agree and the second entries
are complements about n. Thus every ordered pair count agrees.

Let C(w) count marked starts with another mark w slots ahead. Let T(j,w)
also require a mark j slots ahead. Write Δ for X minus Y. At each slot
take the current bit plus r times the preceding bit and continue through
t taps with weights 1,r,…,r^(t−1). Sum the cubes over the ring to get Pₜ.
Set P₀ = 0. For 0 < r < 1, equal normalized readings and equal raw sums
are equivalent. Using the endpoint cancellation of [134](../134-six/),

    ΔP_{w+1} − (1+r³)ΔP_w + r³ΔP_{w−1} = 3r^w E_w(r),
    E_w(r) = ΔC(w)(1+r^w) + 2 Σ_{0<j<w} ΔT(j,w) r^(w−j).

Both rings have ΔP₁=0. Hence equality through K readings is exactly the
vanishing of E₁ through E_{K−1}. For any six-mark pair at w=mn+u, 0<u<n,
grouping repeated positions gives

    E_w = (1+r^n+…+r^(mn)) E_u
          + r^u (1+r^n+…+r^((m−1)n)) E_{n−u}.

The second sum is empty for m=0. Positions congruent to either endpoint
give the repeated C terms in the displayed expansion. At a multiple of n
the endpoints coincide. Then E_n = 2 Σ_{0<j<n} ΔC(j) r^(n−j) and
E_{mn} = (1+r^n+…+r^((m−1)n)) E_n. We will check whether all C agree
for the tied pairs. In that case every E_{mn} vanishes automatically.

## Factor all the triples at once

Following [137](../137-optimum/PLAN.md), define the homogeneous polynomial

    F(x,y,z) = Σ_{u,v,s>0, u+v+s=n} ΔT(u,u+v) x^u y^v z^s.

Predict the identity

    f(x,y) = x^d − x^c y^(b−a) − x^(c−a) y^b + y^d,
    F(x,y,z) = (xyz)^a f(x,y) f(y,z) f(z,x).

Check the expansion with symbolic exponent triples in a,b,c. Independently
specialize to a=1,b=31,c=31². This checks the symbolic identity because each
gap sum on the left uses at most four gaps, each contributing at most one
in absolute value to each exponent coordinate. On the right each variable
uses the initial a and two factors, so the corresponding bound is three.
For vectors with coordinates from −4 to 4, base 31 substitution is injective
by successively reducing modulo 31.

For w<n the coefficient of z^(n−w) in F(1,r,z) equals E_w/2. The highest
power of z is a+2d, with coefficient r^a f(1,r). Consequently the first
possible difference in P occurs at

    t = a+b+c+1,    ΔPₜ = 6 r^(2a+b+c) (1−r^(b−a)−r^b+r^d).

This nonzero polynomial proves X and Y are distinct up to rotation.
If f(1,r) vanishes then every E_w vanishes and all future readings agree.
This is a statement about a fixed r used at every step.

## Predictions about the roots

Write k=b−a and l=c−a. The equation f(1,r)=0 on (0,1) becomes

    (1−r^k)/(1−r^l) = r^b.

The left side decreases strictly from 1 to k/l. It is the fraction of the
weight 1,r,…,r^(l−1) in its first k places. Increasing r shifts weight to
later places, as is also seen by comparing every later-to-earlier weight
ratio. The right side increases strictly from 0 to 1. There is exactly one
root β, irrational by the rational root test. Three predictions follow.

* β exceeds (√5−1)/2. Indeed 1 = β^k+β^b−β^d < β+β². For a=1,b=2 and
  c tending to infinity the roots decrease to that limit. Increasing c
  decreases the left side at every interior r, so the roots stay bounded
  above by the c=3 root below one. Then β^(c+1) tends to zero. This claims a
  sharp lower limit for **this family**.
* Read the first t values again using r². The exceptional β is the only
  interior root, so the second reading at t breaks the tie. Reversing the
  reading direction instead at the original β also works. Then the relevant
  factor is f(r,1) = r^d−r^c−r^(c−a)+1, strictly positive since
  d < c+(c−a) and (1−r^c)(1−r^(c−a))>0.
* With a=1,b=c=2 the forward factor becomes (1−r)(1−r²). Predict no interior
  tie. Multiplying a,b,c by two in the example of 137 instead replaces β
  by its square root. Both controls change n.

## Exhaustive attempt to break the explanation

For every n from 6 through 30 take all oriented rotation classes of six marks,
using the smallest bit mask among rotations. Set K=floor(2n/3). This is the
width for recovery from words in [129](../129-recovery/). It gives a fixed
deadline that includes t above. It need not suffice for an arbitrary scalar
reading.

1. Compare **all** pairs, including unequal C. Form the primitive polynomial
   gcd G of the nonzero E_w for w<K, stripping powers of r and 1−r and
   choosing positive leading coefficient. A zero G means a tie at every
   retention. The roots of G in (0,1) are precisely the other ties.
   Extend each surviving comparison through w<n. Check C before inferring
   permanence. If unequal C survives, check E_n and continue the recurrence
   without dropping the pair terms.
2. Predict every tie through K is either a structural triple tie from 134
   or a pair in the displayed gap family at its β, in the stated orientation
   up to rotation and exchange. In particular at n=27 predict six such pairs.
   A single additional pair or interior root rejects this prediction. The
   family identity stands or falls separately. For each survivor check
   whether a second run at r² or reading backwards at r leaves any common
   interior root through K. Predict only structural ties survive either
   remedy. These controls use entire histories in both runs.
3. Separate pairs with unequal polynomials at a first w by grouping identical
   prefixes. A branch can be discarded when its first unequal polynomial
   has no root in the interval, or when new equations exclude every such
   root. Check the counts with an independent enumeration and root test.
   Use integer and rational arithmetic throughout. No threshold on a
   floating-point gap can reject or certify an exact tie.
4. Write the aggregate census to `sizes.csv` and every surviving K pair to
   `pairs.csv`, including polynomial coefficients and outcomes of both
   countertests. Save outward brackets at multiples of 10⁻¹² in `limits.csv`
   for a,b=1,2 and c=3,5,7,13,21,55,137, plus the 137 example and its
   doubled version. Check the c=2 control separately.

No finite census implies exhaustiveness for larger n. All statements concern
exact scalar observations of binary inputs with six marks. They do not imply
good separation with finite precision or predict the dynamics of a wave.
