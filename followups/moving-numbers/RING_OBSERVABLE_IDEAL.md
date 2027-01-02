# Which part of an unknown mixture can weights ever reveal?

Experimental proof · [Timing derivation](RING_INTERVAL_WORDS.md) · [Ten-name example](RING_FIXED_VIEW.md) · [Verifier](ring_observable_ideal.py) · [Control](ring_observable_ideal_check.py)

In a finite associative particle table, the invisible differences between source mixtures form an **ideal**. In plain language, if every possible weight experiment gives the same law for two mixtures, multiplying each by a known input still leaves them indistinguishable. There is a strongest version of this statement that also handles every direction choice. It gives a finite calculation of all the information the observer can recover.

Assume the [specified motion and matching rules](RING_FOUR_SIGNATURES.md), a commutative table with a named identity, common positive rates and retention, exact joint laws of weight histories and control of names and sites on arbitrarily large rings. Each test uses one independent draw of a particle from the unknown source and other prepared particles. A signed vector h represents a difference of mixtures. The table stays fixed.

## A finite procedure

Use Tₐ for multiplication by a, Pₐ for the diagonal map with entries d(i,a), and qₐ for the row with entries d(a,i). Here d includes retention. Extend in a by linearity. Combine the operators as in the [waiting-time derivation](RING_INTERVAL_WORDS.md).

    Bₐ = Tₐ + Pₐ
    Cₐᵦ = T_(ab) + (P_(ab) + 2PₐPᵦ)/3

1. Begin with the total mass row and the qₐ rows. Keep a basis.
2. Multiply these rows on the right by all B and C and add any independent rows. Continue until the span stops changing. Call the resulting space S.
3. Take all rows r Tₜ for r in S and every named t. Their span is exactly the visible space. The invisible differences K are the vectors these rows annihilate.

With n names and initial rank r₀, words of length at most n−r₀ suffice. Every strict growth increases dimension. One step without growth implies stability. The timing derivation shows how to measure each generated row. To measure r Tₜ start the unknown and t together. A word of length k costs at most 2k control particles, plus at most one extra for a reverse donor and one terminal particle. Thus **2(n−r₀)+4 particles per launch suffice**. This bound uses a family of placements and potentially high derivatives. No finite precision or small sample guarantee follows.

## Why the procedure misses nothing

Let N be the space annihilated by S. Then

    K = {h : Tₜ h lies in N for all t}.

Taking t equal to the identity gives K contained in N. Associativity makes K an ideal because TₜTₐ = T_(ta). The space N is invariant under B and C by construction. Hence it is invariant under

    PₐPᵦ − P_(ab) = (3/2)(Cₐᵦ−B_(ab)).

For h in K, Pₐ h = Bₐ h−Tₐ h lies in N. This works for every a, including the product ab. Using the displayed identity now gives PᵦPₐ h in N. Thus TᵦPₐ h = BᵦPₐ h−PᵦPₐ h is in N for all b. This proves Pₐ h belongs to K.

The unnormalized first-parent branch is exactly Pₐ. The other parent donates an output a with mass qₐh = 0 on K. The fresh branch is the full product minus these two branches. All three preserve K in both inputs by symmetry. This means the whole stochastic process can be calculated after discarding K. Along each fixed history of encounters, hops and direction choices, the surviving labels arise from disjoint merger trees. Their unnormalized vectors are formed by these branch operations. Final masses annihilate K. Summing over histories changes nothing. Thus every difference in K is invisible, at every size. Conversely the timing tests detect every difference outside K.

Equivalently K is the largest zero-mass subspace preserved by all three branches in either input. The independent control computes it this way, by closing the mass row under the three individual operations, and compares with the timing procedure.

## What this does and does not settle

On the five-name example the initial row space has dimension four. On the ten-name example its dimension grows from five to nine. Both results agree with the earlier special constructions. The control also checks every commutative three-name deterministic table with identity and associativity.

The observation quotient supports addition and multiplication. It need not contain all the information a purely algebraic observer could be designed to retain. The match between those two requirements in the ten-name family needs its own argument. This is a model result about a particular type of experiment, with no claim about actual particle physics.
