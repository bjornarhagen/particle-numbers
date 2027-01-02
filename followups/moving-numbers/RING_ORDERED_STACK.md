# Recover a product before assuming regrouping

Experimental · [Unit-return test](RING_UNIT_RETURN.md) · [Four-light arrays](RING_FOUR_SIGNATURES.md) · [Verifier](ring_ordered_stack.py) · [Control](ring_ordered_stack_check.py)

Suppose the stochastic table is symmetric and has a known unit E. **We can remove the associativity premise** from the five-light recovery theorem. Keep positive retention and an invertible matrix G of probabilities of returning E. Use at least five sites and the same controlled preparation, known rates and exact weight laws.

The issue is that a stack of three may merge in any order. Instead, place the particles at four consecutive sites.

    [xy] [z] [E] [E]

Let U be the product of x,y. We want Cxyz = E[G(U,z)], where the expectation averages over U. This reads the **specified** bracketing (xy)z. From each quantity subtract the value with the first stack replaced by EE and call the result Δ. Let P be the probability of reaching one light. Then

    8 ΔP⁽⁷⁾(0)/(α³ κ⁴)
        = (27+p) ΔM(x,y,z) − (p/2)(ΔCxyz + d(E,z) ΔGxy).

The [four-particle readings](RING_FOUR_SIGNATURES.md) already give p, d, M and G. The reference C is G(E,z). Solve for C, then solve the same linear system as in the unit-return test. Now associativity can be checked on the recovered table.

## Why the coefficient is 27+p

Seven operations leave room for precisely three hops and four contacts. Each hop shrinks the occupied interval. Any alternative route around the ring needs at least four edges. Endings at sites 0 and 1 have no dependence on x,y. At site 1, the product U only has to move once before it reaches the final site.

* **Ending at site 2.** The left stack merges, moves, meets z and moves again. The rightmost E moves in from the right. There are 15 histories with both arrivals before a local merger (five placements of the right step and three choices of first local pair), one with the left arrival merging before the right step and ten with the right arrival merging first (choose its two operations among the five before the last arrival). Each contributes ΔM, for 26 in all.
* **Ending at site 3.** There is one history. The left product passes z and then E. Conditional on a given U = u, sum over the intermediate output v of u with z. After removing the baseline factor 1/8, the rightward step factors are 1 plus the conditional probability of transmission at that merger. They multiply since the donor coins are independent given the labels. The last factor is 1+p−(p/2)1{v=E}. Averaging gives

      (1+p)(1+d(u,z)) − (p/2)(G(u,z)+1{u=E}d(E,z)).

Average over U and subtract the reference. Adding the two endpoint contributions yields the stated identity.

The verifier recovers a table where the probability of returning the unit from (11)2 is 13/36 and from 1(12) is 5/36. The control counts all shortest histories on a five-site ring and recovers a second table. Order **within** an unordered contact remains inaccessible.
