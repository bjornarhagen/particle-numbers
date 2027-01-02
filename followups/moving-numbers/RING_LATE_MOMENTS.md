# How long can two tables agree before a larger launch separates them?

Experimental proof · [Finite upper bound](RING_TABLE_EQUIVALENCE.md) · [Middle stack formula](RING_MIDDLE_STACK.md) · [Verifier](ring_late_moments.py) · [Control](ring_late_moments_check.py)

**There is no fixed particle budget that works for every number of names.** For each n ≥ 7 we can make two different n-name tables whose weight histories agree for all launches of at most n−4 particles. One placement of n−3 particles separates them. With n = 9, that means every five-particle experiment fails and a six-particle experiment succeeds.

These tables are commutative, associative and stochastic with a common identity. They allow zero probabilities. The result is separate from the [strict positivity question](RING_POSITIVE_SIX.md). We assume the usual full histories, controlled initial names, independent fair headings, positive retention p and common positive rates. No change to the reaction or observation is allowed.

## Give the labels progressively different donation probabilities

Take r = n−5, so r ≥ 2. Use E, a, Y₊, Y₋, Z and X₀,…,X_(r−1). Define S = r(r+1)/2 and

    vᵢ = (i+1)/S
    hᵢ = (−1)ⁱ binom(r−1,i)
    ε = 1/(2S maxᵢ |hᵢ|).

The weighted sums Σ hᵢ vᵢʲ vanish through j = r−2. They are finite differences of lower-degree polynomials. At j = r−1 the sum is (−1)^(r−1)(r−1)!/S^(r−1). Thus v and v+εh are different probability distributions on the X names. The chosen ε keeps both signs of the perturbation positive.

Use s = 0 or 1. E acts as identity and Z absorbs every product.

* aa returns a. With a, either Y gives an equal mixture of the two Y names and any X gives the distribution v.
* Y with signs σ,τ gives the distribution v + στ s ε h on X.
* X with X or Y gives Z.

Inserting a twice has the same effect as once. Applying it to a Y pair gives v whether it acts before or after the pair merges. Triples of X and Y always yield Z. The remaining triples follow from the unit, absorption and the displayed reset rules. This verifies associativity. The programs also check all coordinates for r = 2 through 8.

## Why smaller launches cannot distinguish the tables

Condition on an indexed sequence of hops, contacts and donor or fresh branches, retaining its unnormalized probability. Compare the two products by replacing one merger operation at a time in its tree. Each difference comes from two Y inputs. Their output never matches either parent. The only difference is a multiple of h in the fresh branch.

Follow this signed X vector toward the final merger. For a vector u with zero mass, a partner a has three possible branch outputs.

    X donates     p diag(v) u
    a donates     0
    fresh         −p diag(v) u

Indeed the ordinary product with a is v times the total mass, and only X can match. A unit preserves the vector up to a scalar. Any different named partner sends each branch to zero when the vector has mass zero. This reasoning extends to any independent partner mixture by linearity. Thus each later merger before the last can increase the power of v by at most one. No hop, wait or label-independent rate can increase it.

There are at most m−3 further mergers before the last in a launch of m ≥ 3 that has already formed a Y product at a nonfinal step. If m ≤ r+1 this gives at most r−2 powers, still zero mass. The last output is summed without testing its heading. A difference created at the last step is itself zero in total. Summing histories proves equality for the whole weight process. Disjoint branches, repeated inputs and time-dependent encounter order do not alter this bound.

## How to separate them

Place [Y₊ Y₊][r−1 copies of a][E] at three consecutive sites. In the normalized shortest-history reading, only the all-singleton crossing can see degree r−1. Every larger block of a still gives a, hence contributes only one factor. The singleton coefficient is (r−1)!, and the difference in L is

    ε (−1)^(r−1) ((r−1)!)² (p/S)^(r−1).

It is nonzero. For nine names at full retention the difference is −3/5000. For thirteen it is −35/272097792. A later exact distinction can be very small.

## An unknown source instead of two tables

Remove both Y names and supply one draw from v or v+εh on X. The same argument starts one merger earlier. It takes exactly r+1 particles including the sample, now with r+3 available names. For r = 4, **all four-particle tests fail and a five-particle test succeeds**. The control uses the same X-only products of the larger table to check the distinguishing placements directly.

The construction gives a linear lower bound on worst-case launch size. The general timing calculation gives a linear upper bound. Neither determines the best constant in that upper bound or the number of repeated trials.
