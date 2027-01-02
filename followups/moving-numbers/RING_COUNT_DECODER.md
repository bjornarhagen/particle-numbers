# Recover all the readings without knowing the product table

Experimental method · [Support test](RING_SUPPORT_TEST.md) · [Five-particle proof](RING_COUNT_MEASURE.md) · [Verifier](ring_count_decoder.py) · [Control](ring_count_decoder_check.py)

We know that [five particles can be necessary](RING_FIVE_NEEDED.md). Here is a procedure using only the measured quantities. For n names it needs **at most (n−1)(n−2)/2 additional five-particle settings** after the smaller tests. One setting can include a controlled draw of a known random input. We count distinct designs, not repetitions.

Use exact weight laws, positive known rates and retention, independent fair headings and the same finite unital associative commutative stochastic model. The verifier does rational elimination, then uses NumPy for the leading eigenvector. Its floating point stage illustrates the exact construction and is not certified for poorly conditioned data.

## Smaller tests give a coordinate system

Read D(a,i) from three particles and Bₐ(i,j) = D(a,ij) from four, averaging over the product. Use the support test to list pairs (S,C) of positive support and terminal group. Each pair gives one reading. For full support return ordinary count. For any other pair choose a in C and put

    W[i,j] = Bₐ(i,j),    i any name, j in C.

Discard outputs outside S. The row D(a,·) kills these outputs and they cannot return. Multiplication by any name maps C into C after discarding. Thus a column of W evaluates one member of C against every possible partner.

Choose independent rows I including E, then columns J giving an invertible square minor A = W[I,J] of size r. The row of E is nonzero by the positive denominator in the five-particle proof. The matrix L = W[:,J] A⁻¹ restores all rows of any vector in the column space from its I entries.

## The larger test supplies one operator

Let M be a uniform draw from C. Its retained multiplication matrix P on C has all entries strictly positive. To go from i to j within C, choose a returning pair x,y in C with an output z in C. Take a partner b carrying i to x and d carrying z to j. Then i(byd) can reach j. Each contributing output of byd must be in C since it starts from y and cannot leave S and return. Thus some single member of C works.

Form the symmetric matrix H[i,j] = D(a,ijM) on all names. Every column belongs to the column space of W, because jM stays in C or is discarded. Symmetry therefore gives

    H = L H[I,I] Lᵀ,     H[:,C] = W P.

The E row of H is known by averaging Bₐ over C. Only r(r−1)/2 entries of H[I,I] remain, including the diagonal other than E. Each is measured by the five-particle middle stack with one input drawn from C. Terminal groups are disjoint. The full-support group needs no measurement and occupies at least one name. Hence the sum of the r values used is at most n−1, giving the claimed bound.

## Extract the reading

The kernel of W is invariant under P. Indeed a signed mixture killed by every row is still killed after multiplying by M, since the other partner can first be multiplied by M. Consequently the action in the r observed coordinates is exactly

    H[I,J] A⁻¹.

Its leading eigenvalue is simple and strictly dominant. To see this, P is positive, its Perron vector v is strictly positive and Wv survives since its E entry is positive. The remaining eigenvalues of the quotient come from P by taking a basis adapted to the invariant kernel. Thus the leading eigenvector y in measured coordinates is proportional to (Wv)[I].

Return Ly normalized by its E entry. Its i entry is D(a,iv)/D(a,v) = c(i) by the five-particle proof. For r = 1 the direction is already fixed. The control verifies exact eigenvector equations in three examples. The ten-name counterexample has r = 3 on its nontrivial support and requires three additional settings in this procedure. No claim that this number of settings is optimal follows.
