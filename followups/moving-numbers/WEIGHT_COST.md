# Why six is the smallest letter value in this model

Experimental theorem with explicit construction · [Underlying structure](THREE_READINGS.md) · [Earlier example](WHOLE_WORD.md) · [Certificate](weight_cost.py) · [Independent search](small_weights.py)

**Six is the smallest possible ordinary weight of a letter under the following conditions.** This is a lower bound within a specific model. It does not make six a universal physical constant.

* Four species I,A,B,C with nonnegative integer output counts, a supplied identity I, associativity and one-step mixing on both sides.
* A and B are single species, indistinguishable under every real unital arithmetic reading.
* Every finite word in A and B can be recovered from the packet alone. In particular, all words of any one length must give distinct packets.

The ordinary weight W means the unique strictly positive reading of A or B, normalized at I. The other real readings may be signed.

## A rule attaining six

Each cell lists the counts in I,A,B,C order.

| Left times right | A | B | C |
| --- | --- | --- | --- |
| A | (3,2,1,1) | (3,3,0,1) | (0,0,5,4) |
| B | (3,0,3,1) | (3,1,2,1) | (0,5,0,4) |
| C | (0,3,2,4) | (0,2,3,4) | (15,10,10,6) |

Four coordinate rows are

    w = (1, 6, 6,15)      u = (1,−1,−1, 1)
    v = (1, 2, 2,−5)      h = (0, 1,−1, 0).

The determinant is 168. Checking the sixteen products verifies [the triangular multiplication rule](THREE_READINGS.md). Both pooled actions mix. At length k the scalar readings are (6ᵏ,(−1)ᵏ,2ᵏ). The difference h between A and B counts uses exactly the [alternating binary code](WHOLE_WORD.md). Thus w gives the length and h gives every letter. This is a designed realization.

## Lower bound

Complete storage requires AB≠BA. By the [four-species structure](THREE_READINGS.md), the line killed by all three scalar readings is spanned by D=B−A. It has D²=0. Write AD=pD and DA=qD. These are integer actions, and p,q are the two signed readings of either letter. In a word of length k, changing letter j from A to B contributes pʲ⁻¹ qᵏ⁻ʲ D, independently of the other letters. Neither p nor q can vanish. Equal absolute values allow at most k+1 different sums, so |p|≠|q|.

Collapse the difference line to zero. Call the common image of A,B now X and that of C now Y. All coefficients below are nonnegative integers.

    X²=mI+nX+rY,      XY=aI+bX+dY.

If AA contains j copies of B, then AB, BA and BB contain j+p, j+q and j+p+q respectively. These four integers are in [0,n], so n≥|p|+|q|≥3. Similarly the two signed readings of C have absolute values at most b, by comparing the B counts of CA,CB and AC,BC. The quotient commutes, so the same b applies on both sides.

If r=0, p and q both solve z²=m+nz. Their sum would be n and their product −m. As both are nonzero they have opposite signs, contradicting n≥|p|+|q|. Hence r≥1 and W²=m+nW+r w(C) gives W>n. The three roots W,p,q are distinct. Expanding X³ and comparing its monic cubic to the one with these roots gives

    d = W+p+q−n,     ra = dm+Wpq,     rb = dn−W(p+q)−pq−m.

In particular W is integer. Suppose W≤5 and put t=W−n, so t is one or two.

* Both signed readings negative would imply t≥|p|+|q| by d≥0.
* Both positive give rb=t(n−p−q)−pq−m<0, since n≤4, n−p−q≤1 and pq≥2. If n=4 then t=1, and if n=3 then n−p−q=0.
* For opposite signs write x and −y with x,y positive. We need dm≥Wxy and m<Wt, hence dt>xy. Equivalently (t−y)(t+x)>0, so t>y. Since n≥x+y, W≥x+2y+1. The only possibility is W=5, x=2, y=1, n=3, t=2. Then d=3 and 3m≥10. The Y reading at x=2 is (−2−m)/r. Its magnitude cannot exceed b=(6−m)/r. This forces m≤2, a contradiction.

These cases exhaust W≤5. Two programs also check the inequalities and independently enumerate the possible small quotient products. Neither enumeration is needed for the proof.

## Physical cost

The six-weight table gives exactly (3·6ᵏ+7·2ᵏ+11(−1)ᵏ)/21 particles by expressing the total count as (3w+7v+11u)/21. At length twelve it gives 310,970,271 particles for 4,096 possible strings. For any eligible table, w(C)≤W(W−3) since r≥1. Every species weighs at most that much. A length-k packet therefore has at least Wᵏ⁻¹/(W−3) particles, which is at least 6ᵏ/18 for k≥3 by monotonicity on W≥6. This proves the optimal exponential growth base. A [further finite check and bound](EXACT_COST.md) also settles the exact minimum at every length from three onwards. The implementation aggregates counts.
