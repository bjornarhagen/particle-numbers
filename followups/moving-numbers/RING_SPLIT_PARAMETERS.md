# Why those fractions occur in the five-type example

Experimental · [Hidden family](RING_HIDDEN_FAMILY.md) · [Verifier](ring_split_parameters.py) · [Control](ring_split_parameters_check.py)

The denominator 240 is convenient bookkeeping. **The ambiguity persists when the visible parameters change.** The following construction explains which coefficients can vary and why others move together.

## Change coordinates

Average each pair of names and take half its difference. Write

    Xᵢ = X + iU,    Yⱼ = Y + jV,    i,j ∈ {−1,1}.

The symbols U and V are signed directions in the vector space of mixtures. They need not be probability distributions. Choose 0 < a,c < 1. Put r = a/(1−a), L = a+(1−a)c. Start with a unit E and an X satisfying

    X(X−E)(X+LE) = 0,      Y = (X²−aE)/(1−a).

Concretely, multiply polynomials and take the remainder by this monic cubic. This gives a three-dimensional commutative associative algebra. Reduction gives

    X² = aE + (1−a)Y
    XY = a(1−c)E + cX + (1−a)(1−c)Y
    Y² = mE + hX + kY
    m = rc + a(1−c)²,    h = (r+c)(1−c),    k = c+(1−a)(1−c)²−r.

Let every polynomial act on U and V by its value at X = 0. This is compatible with multiplication since zero is a root. In particular X kills both directions and Y multiplies each by −r. Finally set

    U² = UV = 0,    V² = vU.

All triple products within the two added directions vanish. The scalar action respects their products, so every bracketing agrees. The factor −r is forced once X kills the two directions and X² = aE + (1−a)Y.

## Return to the five named particles

Recover X₊, X₋, Y₊, Y₋ by adding or subtracting U,V. A mass bX + eU splits as (b+e)/2 and (b−e)/2, and likewise for Y. The entries are nonnegative and sum to one whenever

    c ≥ r,    k ≥ 2r,    |v| ≤ h.

Indeed XᵢXⱼ has no X mass, XᵢYⱼ has X mass c with signed part −ri, and YᵢYⱼ has Y mass k with signed part −r(i+j) and X mass h with signed part vij. Only this last split varies with v. It can never select a parent of a Y pair. The [same coupling](RING_HIDDEN_FAMILY.md) therefore works for every v with a,c held fixed. The choice a = 1/6, c = 1/2, v = s/10 reproduces the earlier numbers exactly. The checks include 36 tables with nine choices of a,c.

## Which zeroes matter?

This particular way of merging two names has a restriction. For two names x,y in one **two-member** class, suppose donor probabilities and output class masses agree on all pairs within the class. At positive p let the common directed donation probability divided by p be b. Then xy has mass b on each name. The total class mass is 2b. The xx product must already give x mass 2b by the tie rule, leaving no mass for y. Likewise yy cannot produce x. Strictly positive entries on all non-unit pairs would exclude this mechanism. This argument leaves other forms of observational equivalence open.
