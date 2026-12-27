# 159 · How many marks does a permanent histogram tie need?

Fix an n-slot ring. At each site sum the current bit plus r times the
previous bit and so on through width t, with fixed 0<r<1. At every t
observe the complete list of sums over all sites, keeping repetitions
but losing the relation between different sites and times. Compare rings
up to rotation. Let M(n) be the smallest number of marks permitting two
distinct rings to give identical histograms at every width for **some**
retention r. The two rings must have the same number by the first reading.

## Prediction

| n | M(n) |
|---|---:|
| 1 through 14, also 16 | No example |
| 19 or 28 | 8 |
| Every remaining multiple of three | 6 |
| Every other length | 7 |

This would make seven marks minimal at every prime n≥17 except 19. The
claim is specific to full histograms, fixed retention and exact equality.
The exception at 28 was noticed while checking a provisional claim that
every nonmultiple of three from 20 onward could use seven marks.

## The lower bound for an arbitrary size

The [marked-level argument](../152-weights/PLAN.md) used six marks.
For observations at **every** width the same reduction works with any
number of marks. At a lag l compare widths t=l+jn for j=0,1,… . The
endpoint subtraction gives the projections A−r^t B of all marked pairs
of steady levels A,B at that lag. These are infinitely many different
directions. A finite point multiset is determined by them, by the same
partner-count argument as in 152. Thus all ordered marked-level lag
counts agree. This has two consequences.

* A level occurring just once anchors the whole ring. There can be no
  such level in an ambiguous pair.
* Consecutive marked levels U,V and the positive integer gap g between
  them satisfy V−r^g U=1. The gap is uniquely determined, and the
  ordered adjacent level counts agree on both rings.

With at most five marks a single level gives uniform spacing. Otherwise
the only possible multiplicities are 2+2 and 3+2. With two copies of
a minority label they either occur together or separately. In the
second case the other label has two nonempty runs of total length two
or three. Their lengths are fixed up to exchange, which is a rotation
of the label list. Thus ordered adjacent counts suffice in both cases.
No distinct pair exists. For six marks [152](../152-weights/) proves
that precisely the multiples of three from fifteen upward can work.

Complementing both bit strings reflects every histogram around a known
center because the weights sum to the same value at every site.
Consequently sizes with no example up to half the slots have no example
at all. This settles n≤13.

### Why nineteen can need an extra mark

On any odd ring, a level occurring exactly twice also suffices to anchor
a reconstruction. Use the two occurrences' mutual lag h to align the two
sites at 0,h by rotation. The difference f of the two bit masks then
satisfies f(i)+f(i+h)=0 at every i by the ordered lag counts from that
level to all marks. The shift h has odd order, forcing f=0.

On nineteen slots with seven marks this leaves only multiplicities
3+4. If either label always occurs in isolation it must be the minority.
The other label then has three positive runs of lengths 1,1,2 up to
rotation, giving a unique ring of labels. Otherwise both types have
self-transitions. Name the levels in increasing order, as 0 and 1.
The four gaps on 00,11,01,10 are c,b,a,d as in [152](../152-weights/),
so a<b<c and a+d=b+c. Hence either 3c+4b=19 or 4c+3b=19. Neither
is possible with integers c>b≥2.

## Constructions

Use [157](../157-necklaces/) with labels 0^(u−1) 1^(v−1) 0 1 and
its reversal. Set a=1. Use gaps c,1,c+b−1,b for 00,01,10,11. The
rings have u+v marks on n=cu+bv slots. The retention is the interior
root for that choice of a,b,c. We allow it to vary with n.

| Lengths | u | v | b | c |
|---|---:|---:|---:|---:|
| Multiples of three from 15 | 3 | 3 | 2 | n/3−2 |
| n≡2 modulo 3 from 17 | 3 | 4 | 2 | (n−8)/3 |
| n≡1 modulo 3 from 31 | 3 | 4 | 4 | (n−16)/3 |
| 22 | 4 | 3 | 2 | 4 |
| 25 | 4 | 3 | 3 | 4 |
| 19 | 3 | 5 | 2 | 3 |
| 28 | 4 | 4 | 2 | 5 |

## Finite challenges

To settle the remaining lower bounds, test **every** rotation class for
(n,marks)=(14,7),(16,7),(16,8),(28,7). Include (19,7) to challenge the
odd-ring argument. Preserve reflections when distinct. The retention is
unknown. Use integer polynomials for necessary conditions valid throughout
(0,1). We predict no pair survives.

1. Group rings by all ordered pair counts and the multiset of successive
   gaps. The marked-level argument gives both. A direct alternative reads
   pair counts from the numbers of 11 endpoint words and gap counts from
   the number of these with value one in the endpoint subtraction.
2. For the first elimination, let P_i(r) be the width-n register at mark i.
   It is the steady level multiplied by 1−r^n. At each lag l sum
   P_i(r)^s over marked pairs i,i−l. For every s these polynomials
   must agree between the rings at the shared retention. Start with
   s=1 and try through the number of marks as needed. Intersect the
   polynomial root conditions by greatest common divisors.
3. Independently test ordinary binary words. At each width cancel
   identical words including their multiplicities. Each extra word
   must match some extra word on the other ring after weighting. This
   gives a union of polynomial root conditions. Intersect these across
   words and successive widths as needed through 2n. Alternatively, any
   survivor can be checked by requiring equal power sums of the registers
   up to order n at each width.
4. Remove factors r and 1−r. To reject an interior root use a constant
   nonzero polynomial, a signed coefficient test on (0,1), or an exact
   real-root count. Retain any unresolved candidate as a failure of the
   proposed elimination. The methods need only give necessary conditions
   if they rule out every pair.

Save counts for the five comparisons in `small.csv`. In `examples.csv`
record parameters for every predicted finite minimum through n=200.
Verify distinctness and all marked-type lag counts at each length.
The proofs of the constructions use 157. The numerical checks alone
cannot rule out additional examples at larger lengths.
