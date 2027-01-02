# Can a random output be separated from a forgotten heading?

Experimental · [Contact histories](RING_MERGER_TREE.md) · [Deterministic comparison](RING_FIVE_RULES.md) · [Verifier](ring_random_rule.py) · [Control](ring_random_rule_check.py)

**Yes, in this two-light model with positive retention and exact time distributions.** Use just three known preparations, IIIA, IAAA and IIIAA, with uniform independent starting sites and fair persistent headings. The hop and contact rates are known and common. Let f,g,q be the chances of A from II, AA and a mixed contact, and p the chance of keeping a matching heading.

If p = 0 every heading after a contact is fresh. The complete weight law is independent of f,g,q. The distinction also becomes hard to measure as p approaches zero.

## Use a lower derivative first

For each preparation take the fifth derivative at zero of the chance of **exactly two losses**. Subtract its all-fresh value and multiply by n²/(α²κ³). Call the three numbers R,S,U in preparation order.

This contrast sums the [three-light T values](RING_MERGER_TREE.md) over all original triples. Two positive joins, one contact diagonal and two hops exhaust the five factors. The diagonal endpoints must eventually join each other to impose a redundant constraint. Transferring a heading between the hops needs another merger on that path. This uses both joins on a connected triple. Disjoint joins and spectators cannot contribute. The same reasoning about independent origins applies to a forest.

Put x = T(III) = 3p(1−f)/2 and y = T(AAA) = 3pg/2. Also T(IIA) = p + x/3 and T(IAA) = p + y/3. Adding those values gives

    R = 2x + 3p,   S = 2y + 3p,   U = 3x + y + 9p.
    p = (2U−3R−S)/6,   f = 1−(R−3p)/(3p),   g = (S−3p)/(3p).

## Recover the mixed rule

Here T always uses the probability of reaching one light with the scaling appropriate to its own packet size. With f,g,p now fixed put D(q) = T(IIIA)−T(IAAA).

    D(q) − D(0) = 3p(3+p)(1+f−g)q.

Compute D(0) from the known parameters. This determines q except when f = 0 and g = 1. In that case identical inputs always return their own label. Then

    T(IIIA) = 57p + 15p²/4 − 3p²q(1−q).

This gives q up to the reflection q ↔ 1−q. On the **same** five-light preparation the two predictions satisfy

    T(IIIAA, q) − T(IIIAA, 1−q) = 3p²(3+p)(2q−1)³/2.

They differ unless the two candidates coincide. The cubic dependence warns of poor resolution near a fair mixed output.

## Why the algebra checks extend off the grid

A history of m lights needs only m−2 output choices before the last reaction. The transmission path uses at most m−2 edges. Thus the polynomial degree in each of f,g,q,p separately is at most m−2. The verifier checks the identities exactly on a three-point grid in each variable for the four-light formulas and a four-point grid in p,q for the five-light corner. Successive univariate interpolation proves each identity. The control recovers two sets of parameters off those grids from the full spatial generator.

The mixed probability averages over order. No inference here recovers an unobserved order coin or validates a law outside the specified family.
