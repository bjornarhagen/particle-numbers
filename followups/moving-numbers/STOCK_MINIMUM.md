# Is the three-particle calibration arbitrary?

Experimental lower bound · [Two preparations](BLIND_COMPARISON.md) · [Verifier](stock_minimum.py) · [Control](stock_collisions.py)

**The choice of stocks is flexible. The worst-case count of three contacts per input particle is forced in a restricted circuit.** The result concerns one preparation of a single signed comparison, before any local reduction.

## Scope

Each unknown input occurs once. Mix it with fixed nonnegative packets using sums and ordinary products. No product joins the two unknown inputs. Charge one contact for each cross-pair. Require d=b−a of the prepared packet to separate equality from inequality for all lengths, including distinct lengths. Allow a common unknown integer t≥2.

By distributivity and associativity the signal from each input has the form LXR, plus terms independent of that input. Pooling both branches before a shared multiplication does not change this description. Every basis product contains at least one particle, so a multiplication by a k-particle constant along a branch uses at least k contacts per original particle from that branch, even after earlier contacts or pooling.

## Exhaust the cheaper possibilities

Take t=2, so v(X)=1, u(X)=2ⁿ and d(X)=z ranging from 0 to 2ⁿ−1. Then

    d(LXR)=u(L) v(R) z + u(L) d(R) 2ⁿ + d(L) v(R).

A zero coefficient on z loses words of equal length. Otherwise this is an affine rescaling of z+r 2ⁿ with r=d(R)/v(R). With fewer than three contacts per input particle, the right factor is the unit, one packet of size at most two, or a product of two single particles. There are sixteen distinct right packets in the union. Direct enumeration leaves just three ratios when v(R) is nonzero.

| Ratio | Repeated value at different positive lengths |
| --- | --- |
| 0 | z=0 gives zero |
| −1 | z=2ⁿ−1 gives −1 |
| −1/2 | z=2^(n−1) gives zero |

Hold the other input equal to one member of a colliding pair. A match and a mismatch then have identical d. Both branches therefore need at least three contacts per input particle. The stocks 2I+B and A+2C attain this price with r=1. The control also tests all left packets with each count at most two against the sixteen right packets on actual short words.

If t≥3 is guaranteed, the [one-contact preparation](BLIND_COMPARISON.md) suffices. Zero contacts on either branch would leave z alone, which loses all-R lengths. The sharp change comes from including t=2. It is specific to this interface. For example with free copies the first universal product can be written as two copies of X plus XB. The second can share a computed YC. Counting only multiplication after allowing copying gives a different price.
