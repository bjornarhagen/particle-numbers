# 222 · What can one small prime tell us about a larger ring?

The [216 projection theorem](../216-products/) uses a prime-power
factor M≥23. Can a single factor of 17 or 19 already work? We
predict exactly two closest pairs at every length n coprime to
three and divisible by 17 or 19. This includes 34 and 38, already
known in [186](../186-opposite/), and reaches arbitrary cofactors.
We will also test what breaks at 7, 11 and 13. The small-prime
test is in the finite field. A new solution there need not be
a genuine binary ring giving a closest pair.

The distance and pair conventions are those of [172](../172-precision/).
Use the largest difference in paired readings through width
floor(2n/3), comparing rings with distinct directed triple
tables. The two predicted pairs use three marks or three empty
slots at positions

    0, floor(n/3)−1, floor(2n/3)−1

and their reflections. As always identify rotations.

## Why the first power needs a separate test

Assume p is a prime divisor of n with p² not dividing n and
p in {7,11,13,17,19}. By [178](../178-nearest/), permute the
positions by multiplication by three after imposing the closest
condition. Translate and orient so the change of all triple counts
on reflection equals that of A={0,1,5}. Group positions of the
same remainder modulo p into columns and add over the two other
offsets modulo h=n/p. With C_i the column counts, we have

    Δ_C = Δ_A       on p slots,

where Δ is the change on reflection of the directed triple
table weighted by the entries. We know from 216 that if

    C_i=b+λ 1_{σ A}(i)       after a shift modulo p,
    σ=±1,    λ³ σ=1,                                    (1)

then the remaining steps work at p≥17. Indeed 15<p suffices
for the unwrapped polynomial identities. The support check below
covers all smaller finite sets needed for the argument. Higher
powers of 17 and 19 already meet 216's hypotheses, and prime n
is covered by [180](../180-witness/).

The issue is whether Δ_C=Δ_A only **modulo p** still forces
(1). Unlike 211, the expansion stops at xᵖ=yᵖ=0. We cannot
compare every term of a homogeneous polynomial of total degree
p or larger. But many mixed coefficients do survive.

## Enumerate all weighted solutions

As in [211](../211-smallpowers/PLAN.md), translate the target to
{−2,−1,3}, put z=(1+x)/(1−x), w=(1+y)/(1−y), and set

    r=−(x+y)/(1+xy),     Y(x)=Σ Cᵢ zⁱ=Σ aᵢ xⁱ,

working modulo xᵖ,yᵖ in characteristic p. In particular rᵖ=0.
The transformed identity compares the odd part of Y(x)Y(y)Y(r)
to that of the target. Use each odd total degree D=3,5,…,2p−3
and all coefficients at x^(D−j)yʲ with both exponents below p.
No higher comparison is needed, since the maximum total degree
is even, 2p−2.

Adding any constant vector to C changes neither side of the
defect comparison. In these coordinates the uniform vector has
polynomial (z−1)^(p−1)=x^(p−1) since 2^(p−1)=1 modulo p.
So always set a_{p−1}=0. Shifts give the other normalizations.

* For each nonzero m=a₀ set a₁=0 by a translation. Degree
  three imposes a₃=216/m². At each D from 5 through p try
  a_{D−3} and a_D, omitting the latter at D=p. These are
  the only new coefficients by the parity argument of 211.
  At D=p the only discarded coefficients are the two pure
  terms, both zero by reflection symmetry. All coefficients of
  Y have now been assigned.
* For m=0 try all a₁ with a₁³=648, necessarily nonzero.
  Use translation to set a₂=0. At D=5 through p+2 include
  the new odd coefficient a_{D−2} only when D≤p, and the
  new even coefficient a_{D−5} only at D≥9. In particular
  a_{p−3} must still be tried at D=p+2 if this branch is
  alive. An unassigned even index D−3 could only meet a₁
  with a₂, since a₀ vanishes. This is the same reasoning as
  [the zero case of 211](../211-smallpowers/PLAN.md#m-zero).

After the last new coefficient, keep comparing every surviving
mixed term. A change of coordinate does not lose any low powers,
since z−1 has leading coefficient two and all variables are
truncated modulo their p-th powers. These comparisons and
normalizations enumerate exactly one representative of each
weighted solution up to translations and adding a constant.
Indeed each prescribed translation is unique, and clearing the
highest order changes none of the lower normalizations. There
are no constant solutions since 648 is nonzero at the primes
under test.

## Which parts of the second projection survive?

The rank argument of 216 needs S={±1,±4,±5} to have six
distinct positions and uses B=5+S. For p=17,19 the ordinary
polynomial identities of degree at most 15 remain available.
Explicitly test the following conditions at every prime here.

1. The missing-coordinate intersections
   (S+1)∩(S+5), S∩(S+5), S∩(S+1) are respectively
   {0,6}, {1,4}, {−4,5} modulo p.
2. The corresponding extra rows ±3,±6,±9 are all distinct and
   disjoint from S∪{0}, with another row outside all thirteen
   positions. This suffices for the row comparison of 216.
3. In the common-root branch use (B∪(B+1))∩(B−4) and check the
   result is exactly {0,2,5,6}. Alternatively 15<p permits the
   degree check in [218](../218-evenpowers/PLAN.md#from-residues-to-binary-columns).
4. The three target comparisons at (5,−4), (4,−5) and (1,−5)
   still have nonzero signed values, with factors α,α⁻¹,α⁻⁴
   for the diagonal scaling in 216. All roots in that argument
   are in a splitting field in characteristic p. No restriction
   on the size of h relative to p is needed.

For p=17,19 predict all these prerequisites hold, allowing
the general proof of 216 word for word with M=p and (1).
For smaller primes we expect the unwrapped degree argument or
at least one support condition to fail. Make no inference
from that failure alone about the truth of the classification.

## Exact tests and rejection rules

* In `weighted.csv` keep every prime p=7,11,13,17,19, m,
  odd comparison degree and surviving candidate count. Test
  **all** surviving normalized vectors at the last degree
  against (1) and record all extra or missing counts, including
  m=0. Expect exactly the six normalized solutions of (1) at
  19 and two at 17, with no extras. The tests at smaller primes
  are exploratory. Stop for a prime if more than 100,000
  candidates survive any degree, reporting the case unresolved.
* In `supports.csv` check conditions 1–4. Also test all
  p²+p+1 possible nonzero directions up to scaling in the prime
  field as in [216](../216-products/PLAN.md#checks-and-rejection).
  For an unknown signal f, require the row
  (f_u,f_{u+1},f_{u+5}) to lie on that line at every u outside
  S, including zero. Record the dimension and support of the
  resulting space. At p=17,19 expect the same answers as 216.
  Record differences at smaller primes. The general proof
  uses the full rank and support argument because some roots
  may require an extension field.
* In `controls.csv` record every final solution normalized
  by translation and addition of a constant. Convert back to
  slot values. Check the entire weighted triple difference
  directly in the prime field and record whether the lifted
  integer entries from 0 to p−1 give the same exact difference.
  As a control force binary entries up to addition of constants.
  Compare to all binary masks with matching signed differences
  at each prime under rotations and the same normalizations.
  Expect exactly two normalized binary profiles per prime.
  Record an explicit extra vector at each prime if one exists.
  A modular solution alone cannot give a full counterexample.

The driver and checker use independent computations of the
mixed coefficients, support ranks and inverse coordinates.
The checker may replace the remaining odd comparisons by
a direct profile test once all coefficients are assigned if
it also verifies the recorded intermediate counts. Any failed
finite comparison in the claimed range withdraws its dependent
assertion. Keep the shorter projection question separate from
independent upper bounds on measurement errors or predictions
of winding.
