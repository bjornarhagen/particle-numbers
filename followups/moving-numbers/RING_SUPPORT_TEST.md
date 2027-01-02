# Four particles determine which names can count

Experimental proof · [Classification](RING_COUNT_COMPONENTS.md) · [Five-particle result](RING_COUNT_MEASURE.md) · [Verifier](ring_support_test.py) · [Control](ring_support_test_check.py)

For each possible nonnegative arithmetic reading, ask only which names receive nonzero values. **Four particles per launch always determine the complete list of these supports. Three can miss a support and can even miss a continuously varying value.**

Assume the same exact weight model and unital associative commutative stochastic products. Use D before retention. The [four-particle formulas](RING_FOUR_SIGNATURES.md) give the entries Bₐ(x,y) = D(a,xy), averaging over the product.

## How to recover the list

For each name a form Fₐ = {x for which some y has Bₐ(x,y)>0}. Keep Fₐ only when it contains a. Remove duplicates. The distinct remaining sets are exactly the supports. The names a giving one such set form its terminal group C.

To see this, Bₐ(x,y)>0 means that (xy)a can give a, hence x can reach a. If a belongs to Fₐ, take t with (at)a able to give a. Then any x able to reach a with a partner z can also contribute to ((xz)t)a giving a. Regroup zt into a mixture of y. This proves Fₐ equals the set reaching a in the retained cases.

The condition a in Fₐ means exactly that a belongs to a mutual-reachability group having an internal product. In one direction, some output of at must be able to produce a with a, and thus belongs to its group. Conversely, a can reach each member of an internal pair. Follow their product by a return to a. Regroup all other factors into a single mixture t to see that a²t can give a. The classification now applies.

## Why three can fail

Use E, A, B, Z and x. E is the unit and Z absorbs. A,B multiply as a two-element group with local identity A and B² = A. In nonunit products replace each x independently by B with probability t or Z otherwise. Multiplication closes in the group with zero adjoined, so this is associative.

The reading (1,1,1,0,t) respects multiplication. Every D entry is independent of t because no nonunit product produces x, and B acting on the replacement gives only A or Z. The [three-particle argument](RING_FOUR_SIGNATURES.md) thus gives the same laws through three. But at full retention

    L([A][B x][A]) = 76 + 2t.

At zero the reading loses x from its support. Even when t stays positive and the supports stay fixed, the numerical reading varies freely.

## When do four give the values too?

Here are two sufficient conditions for transfer between tables with identical four-particle observations.

**One table is deterministic.** In the first table every x in S maps C onto C. Its image is nonempty and closed under multiplying by S, and any member of C can reach every other using S. Thus the translations permute C. In particular C is a group. For example take a power of a fixed member which acts as identity on C and then use surjectivity to get inverses.

Let t be that local identity. For x in S choose y in C with xy = t. If C has another member z, then B_z(x,y) = 1. The second rule must have D(z,j) = 1 at every possible output j of xy, so zj = z there. Its corresponding reading d has d(z)>0 and hence d(j) = 1. Therefore d(x)d(y) = 1. Every value is at most one, forcing d(x) = 1. If C consists only of t, the individual donors already force tx = t for all x in S, including the half tie when x = t. Outside S the reading is zero.

**The donor matrix restricted to C has nullity at most one.** Discard outputs outside S as in the classification. Let c,d be the corresponding readings, and v,w their positive eigenvectors on C in the first and second tables. For rows indexed by a in C, write D_C for the C-by-C block. Evaluating the common B on (v,w) gives

    c(w) D_C v = d(v) D_C w.

Normalize the vectors so D_C v = D_C w = α, strictly positive in every entry. Then (cᵢ−Dᵢᵢ)vᵢ = αᵢ = (dᵢ−Dᵢᵢ)wᵢ for each i in C by the diagonal tie identity.

If v differs from w at i, every product difference for i times a member of C, restricted to C, lies in the kernel of D_C and vanishes at i. It must be zero since v−w spans that kernel and is nonzero at i. Thus multiplication by i on C is the same nonnegative matrix with two strictly positive eigenvectors. Their eigenvalues agree by comparing the largest and smallest component ratios. But cᵢ = dᵢ forces vᵢ = wᵢ by the preceding identity, a contradiction. Hence v = w. The common B on (x,v) now gives c(x)α = d(x)α for all x.

These arguments leave room for [a counterexample with two missing donor directions](RING_FIVE_NEEDED.md). In general five particles really are needed.
