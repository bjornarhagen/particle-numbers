# Reading a sequence of operations from weight-loss times

Experimental derivation · [Basic observation rule](RING_FOUR_SIGNATURES.md) · [Verifier](ring_interval_words.py) · [Control](ring_interval_words_check.py)

A launch shows only a decreasing count. The successive waiting times between losses nevertheless contain information about products and direction choices. Here is a way to extract specific linear readings without seeing names or headings. The argument requires exact joint laws and the ability to prepare arbitrary named stacks on sufficiently large rings. It makes no efficiency claim.

Assume a finite commutative associative stochastic table, a known unit, independent fair initial headings, a common positive hop rate α, reaction rate κ per co-located pair and retention p > 0. A reaction returns one label. Matching and tie-breaking follow the linked rule. Use d(i,a) = p Tᵢₐ(i)/(1+[i=a]). Let Tₐ multiply by a, Pₐ multiply coordinate i by d(i,a), and qₐ be the row with entries d(a,i). Extend all three linearly in a. Write 1ᵀ for total mass.

## What we can read

For a sequence of one- and two-particle stacks define a word W by applying the following operators in travel order.

    Bₐ = Tₐ + Pₐ
    Cₐᵦ = T_(ab) + (P_(ab) + 2 PₐPᵦ)/3

Here ab denotes the product distribution. For a starting product x we can recover **1ᵀ W x and qₐ W x** for each name a. A starting stack of m names gives their ordinary mixture product x. The same formula works if one initial particle is randomly sampled. The empty word is allowed.

## Why waiting times give these coefficients

The density of successive losses is formed by alternating motion without a reaction and a reaction. In a finite state space the first operator for elapsed time t is exp(tS), where S keeps all hop entries and the full negative rate diagonal, including the rate of reactions that would end the wait. Differentiate j times at t = 0 to obtain Sʲ. Each order pays for one hop or one diagonal insertion. At the end of each interval take exactly one reaction, summing all possible pairs and outputs. This uses the **joint density**, without factorials.

Put the starting stack at 0 and k control stacks at positions 2,4,…,L = 2k. Place one extra unit at L+d, where d > L. Use circumference greater than 2(L+d+1). Take the following derivative orders.

* Start with m−1 intervals of order zero.
* At each control take order two, followed by one order zero if it is a doubleton.
* Finish at order d. We also use d+1 at the same placement when the last control is a singleton.

Before the last interval two particles survive. The distant unit cannot have merged because all earlier orders together supply just L hops. Joining all other particles needs at least L hops. Thus there are no earlier diagonal insertions or distant-unit hops. Each of the L edges must be traversed exactly once towards the surviving site. The large circumference excludes wraparound at these orders.

## First force a sweep to the right

At final order d, the survivor must be at L. Every earlier hop goes right. A site must finish merging before its occupant can leave, since its outgoing edge can be used just once. The cumulative hop count at each control boundary is precisely its site coordinate. An early merger at a future doubleton would leave an unfinished site that could not supply the next two hops. At the final boundary all prefix mergers must already have occurred. Hence the starting stack and successive controls merge on schedule. This explains why only their internal orders are averaged.

The starting stack has Hₘ = ∏ binom(i,2), i = 2,…,m, possible rankings. Its survivor has distribution x and a fair heading even conditional on its label, by symmetry. A positive incoming particle facing singleton a at the next site gives total output Tₐ and positive-heading output Bₐ/2. Indeed only retention of the incoming heading changes the fair average. Donation keeps its label. At a doubleton the incoming particle can first face the completed product ab, or it can face a and b in either order. With three equally weighted merger rankings the positive-heading output is Cₐᵦ/2. Associativity supplies the same total product for all rankings.

Divide the derivative by Hₘ, by three per doubleton, by κ per reaction and by α^(L+d). Write M for total mass arriving at the final wait and R for its positive-heading mass after the prefix. Then

    R = 1ᵀ W x / 2^(k+1)
    F_d = M/2 + 2^(d−1) R.

For the terminal formula, if only the distant unit hops, its required heading costs 1/2. If only the prefix hops, the contribution is R. For all other interleavings the factor is R/2, with 2ᵈ−2 such paths. Repeat with the distant unit one site farther away at its own minimum order. These two readings recover M and R separately.

## Read the other donor

Append a last singleton a after W. Recompute k,L,d including that singleton. The vector reaching it is v = W x / 2ᵏ, with M = 1ᵀv and R = (M+1ᵀPₐv)/2. At terminal order d+1 the earlier survivor can now finish at L or at L−1.

* At L, parity requires one negative diagonal insertion among the d hops. There are d+1 insertion positions with total hop rate 2α. Only the last position has a reaction hazard κ.
* At L−1, the last singleton made exactly one left hop. All other prefix hops went right. At an earlier control boundary s, if that left hop had occurred already, at most s−1 right hops had occurred. The unfinished control would allow at most one more hop before a required reaction. This cannot fill the next order-two interval. The left hop therefore occurs in the final control interval, in either order with the incoming right hop. Its fair heading costs 1/2, cancelling that factor of two. The contact now has opposite headings and positive mass R−qₐv/2.

With the **same normalization** as F_d the result is

    −[2α(d+1)+κ] F_d + α [M/2 + 2ᵈ(R−qₐv/2)].

All terms except qₐv are known, so this recovers qₐ W x. The control expands the motion matrix, rate diagonals and all joins independently on 44 small cases. It includes competing doubletons, two choices of clock rates, different retention probabilities and initial stacks of up to three. It uses positions on the line, valid under the stated circumference bound.
