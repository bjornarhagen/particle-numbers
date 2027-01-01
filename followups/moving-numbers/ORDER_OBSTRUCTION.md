# Four species can remember order without remembering grouping

Experimental · [Three species](DROP_ASSOCIATIVITY.md) · [Exhaustive search](order_obstruction.py) · [Explicit example](four_species.py)

**Four species are necessary and sufficient for a nonnegative associative table with a unit, one-step mixing on both sides and a product that depends on order.** This is a minimum for these hypotheses. It says nothing about the dimensionality of nature or a universal numerical system.

## One rule

Write U=I+A+B+C. I is a supplied identity. Every ordered pair produces the listed packet.

| Left times right | A | B | C |
| --- | --- | --- | --- |
| A | I | C | B |
| B | B | I+A+C | I+A+C |
| C | C | I+A+B | I+A+B |

AB=C and BA=B. The direct program checks all 64 basis triples for associativity. Multiplying any species by U on either side gives U, U, 2U, 2U in I,A,B,C order. Thus a single bath supplies the positive reading (1,1,2,2) by comparison with I. Associativity also proves multiplicativity by multiplying U through any two factors.

Every word of length n≥1 using only B and C has ordinary value 2ⁿ and retains exactly its first letter X. Its packet is

    ((2ⁿ⁻¹ + (−1)ⁿ)/3) U + (−1)ⁿ⁻¹ X.

Indeed X times either letter is U−X and U times either is 2U. Induction gives the formula. The two possible results differ by one particle changing species. A bath exposes the ordinary reading by erasing that very distinction.

## Why three species cannot do this

Here is an elementary argument. With just I,A,B, suppose AB≠BA. Comparing (AA)A and A(AA) forces the B coefficient of AA to vanish. Similarly BB has no A term. Write AA=aI+bA, BB=dI+fB, AB=gI+hA+iB. Mixing with A on the left requires i>0. Mixing with B on the right requires h>0. Comparing the A coefficient of (AA)B and A(AB) gives bh=g+hb+ih, impossible for nonnegative yields. With fewer species there is no pair of distinct nonidentity basis elements.

## Count the four-species rules

For this count only, allow zero or one of each species in each nonunit product. There are 2³⁶ possibilities. A valid table must commute as operators between each left multiplication and each right multiplication, precisely the associativity equations.

First enumerate all 2,744 possible mixing left actions of A. For each, construct right actions of A, B and C that agree with the unit and the known A row, cover all species and commute with that left action. Combining these choices leaves 48,970 tables. Requiring coverage for the other left actions leaves 38,746. Testing the remaining commutations leaves 118 associative tables, including six that depend on order. All six are obtained from the displayed one by renaming the nonidentities and possibly reversing every product.

This exact enumeration uses small integer arrays. The separate check constructs the example independently and compares its orbit with the search results. The counts are for labeled tables. They are not probabilities for a physical collision process.
