# Six strictly positive types can be distinguished with seven particles

Experimental proof · [Five names and notation](RING_POSITIVE_FIVE.md) · [Ten-name example](RING_POSITIVE.md) · [Verifier](ring_positive_six.py) · [Control](ring_positive_six_check.py)

Assume the same known identity, controlled initial names and sites, commutative associative product, positive common retention p, and exact weight laws as in the five-name proof. Every pair of nonunits can output every name with positive probability. **With six names, equality of all laws through seven particles forces equality of tables.** Together with the ten-name construction this originally placed the minimum between seven and ten. The [seven-name exclusion](RING_POSITIVE_SEVEN.md) and [eight-name construction](RING_POSITIVE_EIGHT.md) now give the exact threshold. Seven here is a sufficient launch size for identification, without a claim of minimality or finite precision.

## The information supplied by stacks

Group the five nonunit names by equal rows of D, where Dᵢⱼ = Tᵢⱼ(i)/(1+[i=j]). Keep E separate. Let Q record the mass of each group including E. Write k for the number of nonunit groups. The unit row of D measures half the unit mass.

The [middle stack method](RING_MIDDLE_STACK.md) recovers DW and QW for each product W of m prepared names with at most m+max(1,k−1)+1 particles. First get DW from [z][W][z]. For QW compare [W][B][E] with [Eᵐ][B][E]. The crossing left stack merges before it moves. Its Hₘ possible merger sequences all produce W by associativity. The singleton partition for a middle stack B of size j contributes Hₘ j! pʲ times the corresponding moment of D rows, after restoring the known unit reference. Other partitions use lower moments of known linear combinations of D columns. Subtract them by induction as in the linked calculation. Remove the already known E contribution and recover the k masses from moments through degree k−1 of a linear combination separating the k rows.

For k = 5 the pair tests already identify the table. For k ≤ 4 the budget covers pairs and triples. The control enumerates shortest histories at the two largest sizes on a simple table. The programs check combinatorics. The exclusion below is analytical.

## A common unseen space

Work in the first algebra A. Define

    K = {h : D(ht) = Q(ht) = 0 for all t in A}.

It is an ideal by associativity. Every pair difference Δᵢⱼ = Tᵢⱼ−T′ᵢⱼ belongs to K. Indeed in the triple comparison replace the second rule's last products by those of the first rule inside the linear readings using the pair equalities. This leaves D(Δᵢⱼ t) = Q(Δᵢⱼ t) = 0. Taking t = E gives DK = QK = 0.

As in the [squares-only argument](RING_POSITIVE_FIVE.md), if the rules differ some mixed difference h is nonzero. The E and two input coordinates vanish. Thus h has at most three nonzero coordinates. Since every group sum vanishes, h is supported inside one group C.

For u in K recall (Lᵢu)ᵢ = bᵢuᵢ and trace Lᵤ = b·u with bᵢ=Dᵢᵢ. If u has just one negative coordinate j, then (u²)ⱼ > 0. Terms involving j cancel by Du = 0, and the terms from the remaining nonnegative entries give a strictly positive sum. The same holds with signs reversed. Thus **any nonzero square-zero vector in K needs at least four nonzero coordinates**. In particular h² is nonzero.

## When b vanishes on K

This includes the case of only one nonsingleton group. Its common row restricted to that group is b restricted to the group. It also includes K equal to the whole space of within-group differences, since one can apply this reasoning separately within each group.

Every u in K is then nilpotent. All positive powers of Lᵤ have trace zero because uʲ lies in K. The eigenvalues must all vanish by the power-sum identities. Apply a power of Lᵤ to E.

Split K into real invariant pieces as follows. For each nonunit i split every current piece by the kernel and image of (Lᵢ−bᵢI) raised to dim K. These are complementary because the ranks stabilize by that power. The operators commute, so all pieces remain ideals. On each final piece M each Lᵢ−bᵢI is nilpotent or invertible. Wherever some vector in M has a nonzero i coordinate, the coordinate equation excludes invertibility.

A nonzero M contains a square-zero vector by taking a last nonzero power. Its support, meaning the union of coordinates used by M, therefore has size at least four. All five nonunit coordinates are impossible. Otherwise every Lᵢ on M equals bᵢI plus a nilpotent. These nilpotents commute, so comparing the scalar terms in Lᵢ² = Σⱼ Tᵢᵢ(j)Lⱼ gives

    bᵢ² = Tᵢᵢ(E) + Σ_{j≠E} Tᵢᵢ(j)bⱼ ≥ 2bᵢ²,

impossible since bᵢ > 0. Thus each nonzero M uses exactly four coordinates.

* Dimension three would give the full space of differences on those four names. Since Q and D kill it, the donor rows there agree and the four-by-four donor block is constant b. For i among the four, the corresponding multiplication block has trace 5b, with 3b on M. It preserves the zero-sum space. The quotient reads the common total output mass on those four names, therefore 2b. That is already used by the i output of ii, contradicting strict positivity.
* In dimension two, if some v² is nonzero then v,v² form a basis and v³ = 0 by nilpotence. Every Lᵢ on M has form aI+cLᵥ because it commutes with the cyclic Lᵥ. For all four active coordinates, (v²)ᵢ is nonzero by the support bound. Applying the coordinate equation to v² gives a=bᵢ and then applying it to v gives c=0. This makes Lᵥ scalar, a contradiction.
* A one-dimensional nilpotent ideal has zero product.

Thus every piece has zero product by polarization. Distinct pieces multiply to zero because they are disjoint ideals. This contradicts h² ≠ 0.

## The only remaining partition

Assume b does not vanish on K. For any mixed difference h the common row on its group gives b·h=0. Its square cannot be a multiple c h. Otherwise Lₕ²=c Lₕ, and c≠0 since h²≠0. There would be a nonzero eigenvalue c but no other nonzero eigenvalue, contradicting trace zero. So dim K ≥ 2. It is smaller than the full within-group dimension. At least two groups have size greater than one. For five nonunits this leaves just **three plus two**, with dim K = 2.

Write C for the triple and S for the pair. No nonzero vector of K can be supported on S alone since its square would have both S coordinates positive. Thus h lies in C. Its square must reach S, since otherwise K = span(h,h²) would consist of differences within C, with b zero on K.

If h uses only two names of C, its square has positive coordinates on both. Its coordinate at the third name k is then nonzero by the group sum. As above, Lₖ on K is aI+cLₕ. Apply the coordinate equation at k to h to get c=0, hence a=bₖ. But at the negative coordinate j of h,

    ((Lₖ−bₖI)h)ⱼ > 0.

Indeed the term involving hⱼ cancels because Dⱼₖ=bₖ and the other nonzero term is strictly positive. This rules out two-name support.

Every differing mixed pair must therefore be the two members x,y of S, with h supported on all of C. All square differences at x and y vanish on S by their own coordinate and the group sums. For distinct a,b in C subtract (ab)x=a(bx) between the two rules and project onto S. The only surviving term is T_bx(a) times the S projection of Δₐₐ. Strict positivity forces that projection to vanish. Now every pair difference vanishes on S. Finally subtract (xy)t=x(yt) for t in C, projecting again onto S. This gives (ht) restricted to S equal to zero. By linearity h² also vanishes on S, a contradiction.

The proof uses strict positivity in several places. A small positive probability can still lead to extremely poor conditioning.
