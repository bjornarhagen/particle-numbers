# 126 · How long can six marks hide their order?

The seven-slot example of [102](../102-windows/) starts with a particular pair. What happens to the **hardest** pair if we keep exactly six marks and allow the ring length n to change?

For two distinct oriented rings, up to rotation, write h for the largest k at which all cyclic counts of consecutive k-bit words agree. They first separate at width h+1. We predict, for every n ≥ 12,

    max h = floor(2n/3) − 2 + [n ≡ 3 modulo 6].

The same maximum holds with all directed pair counts also required to match. The long ties come from reflection. If we exclude reflected copies, every pair splits by width floor(n/2). This second bound is sharp even with matched pair counts whenever n is divisible by three.

This plan predates inspection of the geometry results of [122](../122-visibility/). It grew out of deriving the possibilities on six symbols by hand, then checking the differing runs in the eleven proposed cases. A separate reviewer enumerated the symbolic classes. At n = 27 we predict exactly one tie at 17, none at 18 and no tie except mirrors at 13. We predict a nonmirror tie at 12 with equal pair counts, for instance clockwise gaps (3,4,6,5,4,5) and (3,4,5,4,6,5).

For background on reconstruction from circular substring frequencies see [Ota and Manada](https://www.jstage.jst.go.jp/article/transfun/E107.A/3/E107.A_2023TAP0015/_article/-char/en). For identities relating counts of four consecutive binary symbols see [Arnoux](https://www.numdam.org/item/ITA_2016__50_2_167_0/). The argument here is specific to six marks. We make no claim of novelty.

## Replace positions by six positive distances

Go clockwise from mark to mark. The six gaps sum to n. Rotating this list merely chooses a different starting mark. Reversing it reflects the ring.

For k ≤ n, equality of all k-word counts is equivalent to equality of all counts of consecutive gap lists with sum **less than k**, keeping order. A list with sum w specifies the exact word from its first mark through its last, with all the intervening marks and zeros. This word has length w+1. The k-word counts give its count by summing over extensions. For the converse, start with the known count of one-bit words. At each next length, counts of words beginning and ending in 1 are known by the gap lists. For each fixed interior string the two shorter margins then give the other three counts by subtraction. This proves the equivalence by induction.

For k ≥ floor(n/2), the six gaps and the multiset of **ordered adjacent pairs of gaps** can both be recovered. At most one gap can be ≥ k, since the other four gaps in a list with two such gaps would take at least four more slots. A missing gap follows from the sum. Two disjoint hidden adjacent pairs would require at least 2k+2 slots. Hence there are at most two hidden pairs, and if two, they share a position. The missing counts of each first and each second symbol are determined by subtracting the visible counts from the single-gap counts. Two hidden pairs x→b and b→y can only be replaced by x→y and b→b. A genuine change requires x,y both different from b and at least two occurrences of b. Then x,y,b,b occupy four distinct positions, even if x=y. Their sum is at least 2k from the original hidden pairs, again impossible.

## The finite classification

Use symbols 0,1,2,3 for distinct positive distances a,b,c,d as needed. The following table gives all proposed pairs up to rotation, common renaming of symbols and exchanging X and Y. Both lists have the same directed adjacent counts. Columns X only and Y only are the extra consecutive runs on subtracting common occurrences, at the first differing **number of gaps**. Only the last row needs four gaps. The labels count symbols starting at zero.

| Row | X | Y | Mirrors | X only | Y only |
|---:|---|---|---|---|---|
| 1 | 000101 | 001001 | no | 000 101 | 001 100 |
| 2 | 000102 | 001002 | no | 000 102 | 002 100 |
| 3 | 000102 | 000201 | yes | 001 102 200 | 002 100 201 |
| 4 | 001012 | 001201 | no | 101 200 | 100 201 |
| 5 | 001021 | 002101 | no | 001 102 | 002 101 |
| 6 | 001102 | 002011 | yes | 001 102 200 | 002 100 201 |
| 7 | 001023 | 002301 | no | 001 102 300 | 002 100 301 |
| 8 | 010212 | 012021 | no | 010 102 201 212 | 012 101 202 210 |
| 9 | 010213 | 013021 | no | 010 102 213 301 | 013 101 210 302 |
| 10 | 010203 | 010302 | yes | 102 203 301 | 103 201 302 |
| 11 | 001101 | 001011 | yes | 0011 0100 1010 1101 | 0010 0101 1011 1100 |

This is a finite part of the proof. Check completeness twice. Generate all cyclic arrangements for each partition of six into multiplicities, group by adjacent counts and quotient by simultaneous symbol relabeling. Independently generate all equality patterns of six positions and follow all orders using exactly the same adjacent counts. Save the resulting classes and the changed runs.

### Why the first nine rows cannot last past half a lap

Each has a pair of changed runs with weights totaling n. In row order, examples are (000,101), (000,102), (001,200), (101,200), (001,102), (001,102), (102,300), (010,212), (010,213). Each gives h ≤ n/2.

In the seven nonmirror rows, even a tie at t = floor(n/2) is impossible. Any two changed runs with complementary weights would both have to cost t for even n, or one t and one t+1 for odd n.

* In rows 1 and 8, n is even. The two complementary weights just listed differ since the letters have different values.
* In row 2, the three costs 3a, 2a+b and 2a+c all have complements. Three distinct numbers cannot fit.
* In rows 4 and 5, 2a+b and a+2b both have complements and are distinct. They must sum to n, forcing b=c since n=3a+2b+c.
* In row 7, 2a+c and 2a+d likewise must sum to n, forcing a=b.
* In row 9, 2a+b and a+2b must sum to n. Thus c+d=a+b. Also a+b+c and a+b+d have complements. All four costs must belong to the same two-element set despite being distinct.

For sharpness with equal pair counts use row 8 when n=6q, with a=q−1, b=q+1, c=q. Use row 9 when n=6q+3, with a=q, b=q+1, c=q−1, d=q+2. In each case the shortest changed run costs t−1, and even the four smallest gaps together cost more. The multisets of costs of the changed triples match between X and Y by substitution. The one- and two-gap costs already match, so four- and five-gap costs match by complements. These are every nonzero ordered lag.

### The two longer possibilities

In row 10 we may assume b<c<d by a cyclic change and exchange. The shortest changed run costs h=a+b+c. Every longer run contains at least two of b,c,d and at least one a. Since d ≥ ceil(n/3)−a+1, the value h=n−2a−d is at most floor(2n/3)−2. For n=3q, 3q+1, 3q+2 attain this with a=1 and (b,c,d) respectively (q−2,q−1,q), (q−2,q−1,q+1), (q−2,q,q+1).

In row 11 assume a<b. The shortest changed run costs h=3a+b. Every longer run costs more. Since n=3(a+b), the maximum is 2n/3−1 if n/3 is odd and 2n/3−2 if n/3 is even. Take a and b as close as possible while distinct. For n≥12 the larger of the two constructions is at least floor(n/2). Both use reflected copies, so all pair counts agree. The n=27 maximum requires row 11 with a=4 and b=5.

## Does a directional memory see the first available word?

In [102's cubic history](../102-windows/README.md#what-a-history-of-cubic-readings-measures), let P be the sum of cubes before normalization. At the first differing width w+1 of a pair with matching lags,

    ΔP = 6 Σⱼ ΔT(j,w) r^(2w−j).

Here T(j,w) counts marked triples at offsets 0,j,w and r is the geometric retention. At w=h the only changed endpoint words are given by the shortest differing gap runs. Read their interior marks. In row 10 this gives positions b,b+a in X against c,c+a in Y. In row 11 it gives a+b against 2a after canceling common positions. The two lists have strict coordinatewise order. Thus **every** positive r other than one detects the first available difference on these two families. At r=1 reflection forces equality at every tick. Averaging the two directions has the same blindness. Complementing both bit strings reverses the cubic contrast because the lower powers cancel by the equal pair counts.

### Retention and attenuation

At n=6q+3 take row 11 with a=q, b=q+1. The separating width is m=2n/3. The raw gap is 6r^(n−2)(1−r). Over 0<r<1 it peaks at r=(n−2)/(n−1) by differentiation. At this retention the attenuation r^(n−2) tends to 1/e by the usual exponential limit. This constant comes from optimizing a geometric weight.

[99](../99-memory-ring/) divides the sum by n(1+r+…+r^(m−1))³. Put s=−log r. The actual **normalized** gap is

    G = 6 r^(n−2) (1−r)^4 / [n (1−r^m)³]
      = 12 sinh⁴(s/2) / [n sinh³(ns/3)].

It tends to zero at both ends of the retention interval. Its unique maximum solves 2 tanh(ns/3) = n tanh(s/2). This follows by the logarithmic derivative. The ratio tanh(ns/3)/tanh(s/2) decreases from 2n/3 to 1 because the logarithmic derivative of tanh(xs) is 2x/sinh(2xs), decreasing in positive x.

At this solution cₙ=ns is bounded above by 2n atanh(2/n) and exceeds 1 since 2 tanh(1/3)>1/2. Every subsequential limit solves 4 tanh(c/3)=c. Strict concavity on the positive axis gives a unique positive root c. Consequently cₙ→c and n⁵ max G→3c⁴/[4 sinh³(c/3)]. Even tuned retention loses signal as size grows. At fixed 0<r<1 the decay here is exponential.

## Numerical and exact challenges

* At each n from 12 through 30 generate every six-mark ring up to rotation. Measure the longest tied width among all pairs, among nonmirrors, and among nonmirrors with equal lag counts. Count all ties at the maximum and at half a lap. Reconstruct every tie strictly beyond half a lap from rows 10 and 11. Require exact agreement of the actual pairs, including orientation and count. Verify the special n=27 examples separately.
* At these sizes and 31,37,41,53,61,97,137,271 and 1000, check the extremal constructions directly. At the predicted separation verify the triple differences, complement and folded controls. Check the raw memory with rational retention 1/2 against a direct integer sum of cubes. Use exact counts for all identifications. Testing a sample of large sizes does not prove the general formulas.
* At n=15,21,27,33,63,123,243,483,963 check the normalized optimum by the root equation, test the two distinct optima against each other and compare the scaled maxima to the limits. Use a separate numerical maximization on the original finite geometric sum for the audit. These decimal checks illustrate the analytic result.

Use `classes.csv` for the symbolic cases and `sizes.csv` for the enumerations, construction tests and gain calculations. Keep missing entries distinct from zero. These are observations about local word counts and a specified memory. They imply no wave dynamics or statement about the prevalence of long ties for typical inputs.
