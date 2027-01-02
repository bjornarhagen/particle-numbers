# Eight names suffice to hide a change in the rule

Experimental construction · [Seven-name lower bound](RING_POSITIVE_SEVEN.md) · [Observation criterion](RING_TABLE_EQUIVALENCE.md) · [Verifier](ring_positive_eight.py) · [Control](ring_positive_eight_check.py)

**The minimum is eight in this model.** Imagine being able to prepare any collection of named particles and watch every change on a scale. You can repeat an experiment as often as you want. Two possible rules for the names after collisions give exactly the same probability distribution for everything the scale can record. Even when every nonunit pair can produce every name, one output probability differs by **1 in 2,000**.

This uses commutative associative stochastic products with the same known identity E. It assumes the specified motion and matching rule, common positive rates and retention, fair independent starting headings, and full control of names and placements on arbitrarily large rings. The linked exclusion through seven is a written proof. The existence result below also has an exact rational certificate. The threshold counts names including the identity, not particles in a trial or dimensions of space.

## Two ways to multiply

The names are E, X₁,…,X₄, Y₅,Y₆ and Z. A mixture is a column of eight weights. Use linear coordinates (m,l,p,q,u,a,h,v). Here p is an algebra coordinate. We write ρ for heading retention. The verifier gives the invertible conversion explicitly. To convert back, at N = 1000, set

    x = 3(m−l)/(N−1) + (15N/8−3)l + Np/8 + (3−2N)q
    e = 10(m−l)/N² − 10(N−1)(l−q)/N² + q
    y = N(p−e) + 7x + (m−e−x)/2
    c = u + N(7l+p−8q)/16

The weights in name order are

    e, (x+2c−2a)/4, (x+2c+2a)/4, (x−2c−2h)/4, (x−2c+2h)/4,
    (y−v)/2, (y+v)/2, m−e−x−y.

Multiply independently in the following factors, using primes for the second input.

| Coordinates | Output |
| --- | --- |
| m | mm′ |
| l,u,v | ll′, lu′+ul′+wvv′, lv′+vl′ |
| p,a | pp′+64aa′/N², pa′+ap′ |
| q,h | qq′−2hh′/(N(N−3)), qh′+hq′ |

Set w to 0 or 1/1000. This gives associative products. The last two factors are ordinary quadratic algebras. In the second factor the only possible nonzero product of two basis directions u,v is v² = w u and all triple products of these directions vanish. The common unit has m = l = p = q = 1 and other coordinates zero. The coordinate m reads total mass, so products of probability distributions have mass one.

The programs solve for the named inputs, independently encode them using fixed fractions and check all 8,192 ordered associativity coordinates across the endpoints. The minimum probability for a nonunit pair is 158801/19940000000 > 0 in both. The inputs with nonzero v are exactly the two Y names, with v = −1,+1. For Y₅Y₆ the X₁ probability drops by 1/2000. All intermediate w also work by affine dependence.

## Why the scale misses the difference

Changing w only adds a multiple of H = X₁+X₂−X₃−X₄. The u direction is H/2. Its line has zero total mass and is an ideal since multiplication on it is just scaling by l. The donation matrix Dᵢⱼ = Tᵢⱼ(i)/(1+[i=j]) stays fixed since only Y pairs change and their Y probabilities stay fixed. The four X rows are identical, so diagonal donation preserves the line. The four X columns are identical, so reverse donation kills the difference. By the linked criterion this proves equality of every weight history. The full observation calculation gives rank seven at both endpoints, leaving exactly this one hidden line.

Even a change of linear coordinates cannot identify the endpoint algebras. In the two quadratic factors, one splits into two real copies and the other is complex. Neither has nonzero elements whose powers vanish. The full set of such elements is the u,v plane. Its products span dimension zero at w = 0 and one at w = 1/1000. This dimension survives every algebra isomorphism.

## Change a single sign

As a control, delete the negative hh′ term in the last factor, or make it positive, keeping the conversion fixed. Both modified pairs remain strictly positive. Their two endpoints still agree on individual donation probabilities. Within each table X₁ and X₃ now have different donor rows. In the [middle-stack reading](RING_MIDDLE_STACK.md) at [X₃][Y₅ Y₆][X₃], the normalized difference for w = 0 minus w = 1/1000 is respectively −ρ/2000000 or −ρ/1000000. Four particles can distinguish the rules. These are differences in a leading timing coefficient, not event probabilities.

This example uses a designed coordinate system and a particular observer. It neither establishes a unique underlying number system nor provides evidence for eight physical dimensions.
