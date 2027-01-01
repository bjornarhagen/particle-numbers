# What if a pulse is a change of distance?

Experimental · [Program](gaps.py) · [Pulse trains](TRAINS.md)

**The same update can support denser collisions if we put a unit in the distance between neighbors.** This changes what an input is. A localized extra gap displaces every site to its right by one unit unless we choose a different reference point. It is a step in position.

Write x for positions and let

    hᵢ = (xᵢ₊₁−xᵢ−H)/M
    f(v) = [F(H+Mv)−F(H)]/M.

Here H is the prepared spacing and M>0 is one gap unit. Subtracting the two adjacent position equations gives Δₜh=Δₓ f(h) in the interior. For nonnegative integer heights we want f(v)=min(1,v). The rank construction in [the train study](TRAINS.md) already supplies such a solution for two incoming groups, without a separation condition inside either group beyond distinct starts. It describes the original gaps through any update for which the candidate heights stay in the specified range.

| H | M | Cap setting | Guaranteed nonnegative heights |
|---:|---:|---:|---|
| 45 | 1 | 20 | 0 to 2 |
| 2 | 1 | 20 | 0 to 6 |
| 47 | 1 | 2 | All |
| 71 | 1 | 3 | All |
| 479 | 50 | 20 | All |
| 0 | 8080 | 20 | All |

For example, at H=2 the next six integer distances have force one. At H=47 and cap two, the force increases by one at 48 and then stays fixed. The final two rows leave the original cap at 20. The law stops changing at distance 480, where it gives 80+8000=8080. From H=479 the remaining increase is 50. From zero it is 8080. Choose M to equal this remaining increase with H+M at least 480. All positive heights then give one normalized impulse.

The large calibrated spacing increment deliberately uses the hard cap. The simpler rule sending one unit for every positive normalized gap gives the entire response on these inputs. Nothing here points to a universal constant, a new force of nature or integrability of the unrestricted model.

## Independent failure checks

Using adjacent differences of the actual free-chain positions, [gaps.py](gaps.py) tests 507 short train pairs. Of these, 223 agree throughout at H=45 and M=1, and all 507 do at H=2 and M=1. The maximum possible stack in that sample is six. Two packed trains of four reach height eight and defeat the second setting. With H=47 and cap two, packed trains of 32 reach height 64 and agree.

For these plateau settings the failure criterion is exact. On the first candidate row exceeding a finite plateau, the excess of the actual force over the clipped response is nonzero and has finite support. Such a sequence cannot have zero second difference everywhere. The next row must disagree somewhere. Everything is checked before any boundary disturbance can reach the measured region.

An early conjecture that H=2 uniquely gave six had missed signed spacings. H=−9 does too. Only H=2 is nonnegative.
