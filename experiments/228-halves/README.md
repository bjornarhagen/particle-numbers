# 228 · Exactly two closest pairs whenever three does not divide n

**For every binary ring of length n≥6 there is now a count.**
Compare the [normalized paired readings](../172-precision/) through
width K=floor(2n/3). Consider rings with different directed triple
tables. The smallest possible maximum difference of the readings
is 2/(n K² h), where h=floor(n/3). Count each unordered pair at
this distance once and identify rotations.

* If three does not divide n there are **exactly two pairs**.
  Compare marks at 0,h−1,K−1 with their mirror. Exchange marks
  and empty slots to obtain the second pair.
* If n=3h the earlier [column classification](../188-columns/)
  gives **exactly φ(h) pairs**. Each m from 1 to h−1 coprime to
  h gives one pair containing 3m marks on each ring.

This describes the closest **distinct tables**. It does not say
how many rings can have identical triple counts. The result uses
the [earlier arguments](PLAN.md) as well as the final search
here. See the [roadmap](../../PRIME_SHADOWS.md).

## Why a finite search can finish an infinite claim

For n coprime to three, any prime power with prime at least five
and value at least 23 suffices by [216](../216-products/). This
leaves primes at most 19, none of the odd ones repeated. Earlier
proofs also cover lengths divisible by [16](../218-evenpowers/),
[17 and 19](../222-shortpowers/) and [7, 11 and 13](../224-mixedroots/).
The remaining lengths divide 40. With n≥6 this means 8,10,20,40.

## How to avoid checking a trillion rings

After the [relabeling of 178](../178-nearest/), choose the
orientation so the change of each triple count on reflection
matches the three marks at 0,1,5. One alternating sum shows
that even and odd sites have mark counts differing by one.
Swap marks and empty sites together with a reflection if needed
to keep at most half the ring marked. Rotate so the odd sites
have one more mark.

1. List the marks at even sites as one shorter ring E and the
   odd ones as O. A triple using only even offsets stays inside
   one of them. The target has no such triple of distinct marks.
   So E and O must have opposite changes in their triple counts
   on reflection.
2. Match only such pairs of half-sized rings and try all distinct
   relative shifts. Test every alternating sum from odd offsets.
   This is a comparison of pair counts from even sites to odd
   ones in the two directions.
3. Finally test all changes in triple counts. At 40 slots, five
   of the six candidates left by the preceding step fail here.
   Four of those five have 13 marks. The other has five.

| n | Before testing even offsets | After even offsets | After alternating sums | Full test |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 7 | 7 | 1 | 1 |
| 10 | 31 | 31 | 3 | 1 |
| 14 | 302 | 162 | 4 | 1 |
| 16 | 715 | 227 | 2 | 1 |
| 20 | 8,398 | 1,054 | 3 | 1 |
| 40 | 3,282,060,210 | 1,894,878 | 6 | 1 |

The first column of counts already imposes the size, sign and
rotation conventions. The [one survivor](pairs.csv) at each n
is 0,1,5 up to rotation. Restoring the choices gives four distinct
rings yielding the two pairs above. At 40 slots the [measured
distance](controls.csv) after reversing the relabeling is 1/175,760.
At 8 slots the smallest integer representative of 0,1,5 is 25,
with marks 0,3,4. At the other tested lengths it is 35.

## Recheck

Run `python -B experiments/228-halves/check.py`. The driver
generates rotation classes by growing prefixes and counts
triangles with shifted bit masks. The checker enumerates all
half-sized masks and sorts the gaps of every triple of marks.
Both also tested all binary masks directly at 8,10,14 and 16,
without the parity reduction. The [table by mark count](buckets.csv)
lists how many pairs of shorter rings shared a suitable table and
how many distinct relative shifts this allowed.

The first checker disagreed on the alternating count at eight
slots, giving three instead of one. Its zero-shift test modified
the same list used for later shifts. With one even mark, place it
at zero. The target already forces the two odd marks by the
alternating count, so one is correct. The checker now copies the
list for every shift. It verified all 28 size and mark-count cases
against the unchanged driver output.
