# A finite test for two tables at every launch size

Experimental proof · [What a single source reveals](RING_OBSERVABLE_IDEAL.md) · [How the timing tests work](RING_INTERVAL_WORDS.md) · [Verifier](ring_table_equivalence.py) · [Control](ring_table_equivalence_check.py)

Consider two commutative associative stochastic tables T and S on the same n names, with a common identity. Use the same positive hop, reaction and retention parameters, independent fair headings, and arbitrary controlled stacks and sufficiently large rings as in the linked reports.

**All total-weight histories agree at every finite size if and only if both of the following tests pass.**

1. All named donation probabilities d(i,j) coincide.
2. For every named pair i,j, the signed difference Tᵢⱼ−Sᵢⱼ lies in the invisible subspace K computed for T alone.

Compute K by the linked finite row closure. No search over continuous times, arbitrary ring sizes or arbitrary products is needed when the two tables are given. The verifier assumes the stated algebraic hypotheses.

## Why a pass suffices

The two donation operations coincide. In the space obtained by discarding K the products also coincide, by bilinearity. All three branches preserve K under T. Subtracting the pair differences shows that this holds under S too. Thus the projected stochastic calculations agree on every merger tree. Motion and total mass need no further information.

## Why a failure is observable

The three-particle reading gives d. For the second condition let r be a row from the timing construction for T, before allowing the initial multiplier. It is a mass or reverse-donor row after a specified sequence of singleton and doubleton operators. Let r′ use the same recipe for S. Recovering these readings from the joint waiting times only uses the common rates and placement, so equality on all named initial singletons gives r=r′.

Repeat with initial pairs. This gives r Tᵢⱼ = r Sᵢⱼ. With three initial particles i,j,t we also know r Tₜ Tᵢⱼ = r Sₜ Sᵢⱼ, where Tₜ is multiplication by name t. The pair equality applied to t and every partner gives r Tₜ = r Sₜ. Subtract to obtain

    r Tₜ (Tᵢⱼ−Sᵢⱼ) = 0.

These are precisely the tests defining membership in K. It is enough to use a spanning set of rows for T. Full equality of all longer recipes under S need never be assumed.

If the initial mass and reverse-donor rows have rank r₀, words of length at most n−r₀ suffice. Counting three starting particles, two per word position, one possible reverse-donor particle and one terminal unit gives **2(n−r₀)+5 particles per launch**. This is an upper bound for exact laws over a collection of experiments. The number of settings and the sensitivity to small errors are separate questions.

## Checks and background

The five- and ten-name hidden families pass. The [positive perturbation](RING_POSITIVE_FIVE.md) gives equal donor probabilities but fails the second condition. A change in an individual donor fails immediately. The control compares all 45 pairs with repetition among the nine three-name deterministic commutative monoids with a fixed unit.

Closing a space of rows under operators is standard finite-dimensional reasoning. Compare [Kiefer, Marušić and Worrell on multiplicity tree automata](https://archive.model.in.tum.de/um/bibdb/kiefer/15KMW-FOSSACS.pdf). An extra step needed here is proving that the rows can actually be recovered when only the times of weight changes, and no merger trees, are observed. The linked timing argument supplies that step. We have not established novelty.
