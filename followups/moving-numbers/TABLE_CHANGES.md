# How often do different collision laws give the same arithmetic?

Experimental · [Small census](BLIND_TABLES.md) · [Positive reading](POSITIVE_VIEW.md) · [Exact test](table_changes.py) · [Second enumeration](tables_ternary.py)

**In the larger grid, 33 of 5,356 pairs of surviving laws share an arithmetic reading. Seven of those pairs only exchange the names of two species.** This compares every pair after a structural filter. The matches are rare under this explicit choice of counts.

## What was varied

Use the [three-species census](BLIND_TABLES.md). Fix the identity and allow all twelve other output coefficients independently to be integers from zero through the cap. Require associativity and one-step mixing on both sides. Choose no weights in this filter. Compare unordered pairs of distinct survivors in the **same** coordinates. A match means the normalized positive reader for one works unchanged on all products of the other.

| Coefficient cap | Tables before filtering | Surviving tables | Distinct weight vectors | Matching pairs | Matches beyond exchanging A and B |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 4,096 | 13 | 12 | 1 of 78 | 0 |
| 2 | 531,441 | 104 | 84 | 33 of 5,356 | 26 |

At cap two there are 73 singleton weight classes, six pairs, one triple and four groups of four. The 26 count is a count of labeled pairs after removing exact species swaps. It does not quotient by more general changes of basis.

## Exact comparison with integers

For one survivor let L multiply a column packet on the left by one of every species pooled together. This positive matrix has the unique positive reading w as its left Perron vector up to normalization. For every output difference v between tables generate v,Lv,L²v. Let U span all these columns. A shared reading must vanish on U.

Conversely suppose a strictly positive row h vanishes on U. The Cayley–Hamilton identity makes U invariant under L. Then hLⁿ also vanishes there for every n. After positive normalization these rows converge to w, by positivity of L. Thus w annihilates every product difference and works for both laws.

This is an integer decision. In dimension three a zero space admits every positive row. A line admits one precisely if its generator has opposite signs somewhere. A plane requires a normal with all entries strictly of the same sign. Full dimension precludes one. The independent program enumerates the grid in ternary blocks, checks associativity by full tensor contraction and cross-checks the resulting decisions with numerical iterations. No approximate equality is used to accept a match.

## Two examples

At cap one the matching rules have AA=I+B and BB=I+A. Both mixed products give I+B in one and I+A in the other. Interchanging A,B identifies the tables. The common weights satisfy a=b and a²=1+a, giving the golden ratio. This occurrence follows from a specific feedback relation and the tiny coefficient grid.

At cap two take AA=I, AB=BA=B and choose BB=I+A+B or BB=2I+2A. Both tables force A to count as one and B as two. The B pair releases three particles in one case and four in the other. The unchanged weighted answer is four. Changing the second BB to I+A preserves associativity and mixing but moves the weight of B to √2. This is a structural control in the same family.

The positive reading of an individual survivor follows from [established mathematics](POSITIVE_VIEW.md). Choosing only the matched pairs to illustrate robustness would hide the base rate. A shared view is a further property of the changes we permit.
