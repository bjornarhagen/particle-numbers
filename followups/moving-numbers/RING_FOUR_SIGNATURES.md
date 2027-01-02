# Exactly what can four lights reveal?

Experimental · [Two labels](RING_PLACED_RULES.md) · [Verifier](ring_four_signatures.py) · [Control](ring_four_signatures_check.py)

Allow any finite number of light types. The **unordered** table T gives the distribution of a single light U from x,y. If the output matches a parent, keep a matching parent's persistent direction with common probability p, breaking ties fairly. Otherwise use an independent fair direction. All labels have weight one. Positions and labels are controlled, initial signs independent and fair, and the only observation is total weight. Hop and co-located pair reaction rates α,κ are known, positive and common.

For every x,y,z consider the three arrays

    d(x,y) = p Tₓᵧ(x)/(1 + 1{x=y})
    M(x,y,z) = E d(U,z)       with U drawn from Tₓᵧ
    N(x,y,z) = E d(z,U).

**Two such models agree on all weight histories with up to four lights exactly when these arrays agree.** One direction uses a few selected placements on rings of at least four sites. The converse holds for all placements.

## How to read the arrays

Brackets denote a site, adjacent brackets consecutive sites. For m lights occupying three consecutive sites let L be four times the derivative of order m+1 at zero of the chance of reaching one particle, divided by α²κ^(m−1). Then

    L([x][y][x]) = 10 + 2d(x,y)
    L([xy][z][q]) = 20 + 6d(q,z) + M(x,y,z)
    L([z][xy][z]) = 76 + 4d(z,x)d(z,y) + 4N(x,y,z).

At least two hops and m−1 joins are needed. At minimum order all operations are positive. Each hop must remove one endpoint of the occupied interval. Going the other way around the ring would require more edges. With independent directions the chance of both required steps is 1/4. Only a lineage that moves twice can change it. Each transmitted heading multiplies the extra contribution by its donation probability.

For the left stack [xy], the counts by final site from left to right are 6,13,1. Only a walk across the middle moves twice. Going left, q must pass z in all six histories. Going right, the initial stack must merge before moving, leaving one history with donation averaged over U. For the middle stack [xy], the counts are 4,68,4. For each crossing direction there are two ways for x and y to merge first, before or after the incoming step. The other two ways require z to keep its heading through x and y in either order. The control counts the base histories by allowing all directions and all pairs, including paths that fail. The [triple count](RING_PLACED_RULES.md) gives the first formula.

## Why these are enough

Until the last merger only two earlier contacts can matter. At the first one the probabilities of retaining the two parent directions are d(x,y) and d(y,x). If a parent donates, its label is the product. For a fresh direction the remaining output masses are

    Tₓᵧ(u) − d(x,y) 1{u=x} − d(y,x) 1{u=y}.

For a second contact of this survivor with z, multiply these masses by either directed donation probability and sum. The answers use just M or N minus the known donated parts. Divide by the fresh probability when positive. On this branch the trajectory used to select the next pair is independent of the unresolved output label. Disjoint contacts need only d. Hence both models can share all directions, hops, contact times and weight changes. The final output cannot affect weight.

## A unit makes another measurement possible

If E is an identity, d(x,E) = p for x ≠ E and d(E,E) = p/2. So at p > 0 the probability Gₓᵧ of producing the unit is

    Gₓᵧ = 2(1 − M(x,y,E)/p).

This uses the unit as a known test particle. No associativity is assumed in any of the three readings. All results here concern exact laws and the declared contact model.
