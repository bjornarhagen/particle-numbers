# 211 · What changes for the small prime powers?

**At every power of a prime p≥5 with length at least seven,
there are just two closest pairs.** One pair has three marks.
The other has three empty slots. This includes 25 and 49 slots,
even though earlier arguments needed larger primes.

Compare rings whose directed triple counts differ, grouping
rotations together. The readings are those of [172](../172-precision/),
using two windows ending at the same slot, through width
floor(2n/3). Distance means the largest absolute difference
between corresponding readings. The smallest positive distance
is 2/(n K² h), where K=floor(2n/3) and h=floor(n/3).
Put marks at

    0, h−1, K−1

and reflect to get the other ring. Exchanging marks and empty
slots on both rings gives the second pair.

[180](../180-witness/) covers primes and [197](../197-powers/)
covers all powers of primes from 23 onward. Here we treat
p=5,7,11,13,17,19 and every exponent from two onward. We needed
a correction after seeing the results for 17 and 19. The
[original plan](PLAN.md) by itself covers only the first four.

The size condition matters. At multiples of three, [188](../188-columns/)
gives a different classification. This distance between tables
does not tell us the winding of a wave, or whether another
measurement can identify every arrangement.

## Why looking near one point works

Write a polynomial X(z) with a term zⁱ for each mark at slot i.
Multiplying by z shifts all the marks. We let powers wrap
after n positions, so zⁿ=1. In arithmetic modulo p, for n=pᵉ,

    zⁿ−1 = (z−1)ⁿ.

Thus one expansion at z=1 tells us about **all** the slots.
The old approach used divisions that can fail for small p.
Here we use z=(1+x)/(1−x). Reversing direction replaces x by
−x, so differences under reflection involve only odd degrees.

By [178](../178-nearest/) the closest rings must be a mirror
pair, with a specified change in triple counts on reflection.
This gives a polynomial equation in **two** variables. After a
permutation of the slots its model solution has marks at
−2,−1,3. The [low-degree calculation](PLAN.md#enumerate-all-possible-initial-coefficients)
tries all possible coefficients consistent with this equation
through total degree 23. Shifting a pattern removes irrelevant
choices of where the ring begins.

## Two misses in the original predictions

The comparison fixes coefficients through degree 20 in the
expansion of X, except where several choices survive. We predicted
that only the model solutions of [equation (3)](PLAN.md#predictions)
would survive. The count of these solutions modulo p can exceed two
because scaling by a cube root of one leaves all triple products
unchanged. We have yet to require every slot to be binary.

| Prime p | Expected prefixes | Surviving prefixes | Earliest extra difference |
| ---: | ---: | ---: | ---: |
| 5 | 2 | 2 | — |
| 7 | 6 | 6 | — |
| 11 | 2 | 2 | — |
| 13 | 6 | 6 | — |
| 17 | 2 | 34 | 16 |
| 19 | 6 | 114 | 18 |

We also predicted that a separate proportionality test would pass
at order four for every prime listed. At p=7 the comparison
requires the multiplier to be zero, which is forbidden. Indeed
P₇=x⁷+y⁷−(x+y)⁷ vanishes modulo seven while V P₄ does not.
The subsequent proof uses orders larger than four.

## What happens at the exceptional order

Suppose the first difference from a model occurs at degree d.
The [translation argument](PLAN.md#why-a-short-prefix-would-suffice)
either removes that difference or leaves a potential problem at
an even order d=q−1, where q is a power of p.

Why q−1? A difference in even degree first affects the odd
comparison three degrees later. A neighboring odd coefficient
can cancel it at this stage precisely when two polynomials are
proportional. The identity (x+y)ᑫ=xᑫ+yᑫ modulo p gives that
proportionality at d=q−1.

The [higher degree comparison](PLAN.md#the-last-possible-obstruction)
forces a series R to vanish through degree ten, once we have
examined the original equation through degree q+10. The
[computed series](lift.csv) starts

    R = 15360 r⁸ − 397312 r¹⁰ + …

The eighth coefficient already gives a contradiction except
at p=5. There 15360 vanishes modulo five, but −397312 remains
nonzero. Going two degrees further matters.

## Separate repair after seeing the data

At p=17 and 19 we had stopped at degree 23. Even the order-eight
obstruction at q=p uses a comparison through p+8, which exceeds
23 in both cases. After the initial count failed, we checked
the first differing coefficient. This is the exploratory last
comparison in [the prefix data](branches.csv), recorded in
`exploratory_order`.

For each predicted solution, the extra prefixes cover all other
possible values of its coefficient at order p−1, and agree at
every lower order. Thus we can start the lifting proof at d≥16
for both primes. The plan had used d≥21. Here are the conditions
for that change.

* d>4 and p≥17 still suffice for all the proportionality tests.
* If q=d+1 is a power of p below n then q≥17. Hence
  q+10<2q−2=2d and q+10<n. The products of two differences
  are still too high in degree to contribute.
* Since q>10, the terms multiplying xᑫ and yᑫ in the final
  comparison still occupy disjoint sets of powers.

This excludes the exceptional order for 17 and 19 too. After
translations, agreement extends through order n−2. The only
remaining difference can be a constant added to **every** slot,
because (z−1)ⁿ⁻¹=1+z+…+zⁿ⁻¹ modulo p. The binary restriction
now gives the two pairs stated above.

## Checks

[smallpowers.py](smallpowers.py) keeps all coefficients of the
homogeneous polynomial at x=1 and symbolic y. [check.py](check.py)
instead uses x+y and xy, enumerates the allowed assignments and
checks agreement at every lower order for the final survivors.
They compute R using direct series division and derivatives,
respectively. Both compare every coefficient in the [proportionality
controls](controls.csv). The driver uses exact integers and
fractions throughout.

Each of the 792 rows in the prefix data is for a prime, a mark
count modulo that prime and an odd degree. `first` is the first
degree with the expected set for that count. `persists` indicates
whether agreement then lasts. The degree-23 rows also compare
the projections through degree 20. A zero in `result` for an
order control means no nonzero multiplier worked. For a shift
row one means the equation survived translation, and for a
change row five means the added x² term failed in degree five.

Run `python run.py 211` to regenerate and
`python -B experiments/211-smallpowers/check.py --details`
to verify the saved tables. The proof for unbounded exponents
uses the lifting argument. A finite search alone would leave
that part open.
