# A change of parentheses can erase the entire record

Experimental · [What is stored](FIBONACCI_MEMORY.md) · [Other emission counts](CONSTANT_FAMILY.md) · [Cancellation test](model_forgetting.py) · [Write and erase](erase_controls.py)

**Take all 145 packets representing the same twelve-letter value. Applying (xA)B leaves 145 different answers at packet level. Applying x(AB) leaves just one.** The ordinary answer agrees in both experiments. We used the same two extra particles and the same table.

Write the counts as (p,t,h) with p identities, t nonidentities and h=A count minus B count. In every member of the [emission family](CONSTANT_FAMILY.md), a packet on the right with counts (q,u,k) gives

    h_out = p k + (q−u) h.

Two left inputs differing only in h become equal precisely when q=u. Two right inputs differing only in k become equal precisely when p=0. All comparisons are exact. If one unknown subtree is used once, multiply the corresponding factors along its path to the root. A single zero erases its whole split. Otherwise all its distinct splits survive for fixed siblings. Reusing the same unknown subtree in multiple places can allow cancellation across paths.

## Which words erase?

At c=1 a right word of length j has q−u=Fⱼ₋₁−Fⱼ. Only length two works. Sequential right letters each multiply differences by −1, so a pair of sequential letters preserves differences. A single letter on the left always loses the split of its right partner.

At c≥2 no pure right word works. By the recurrence Tⱼ is one modulo c, whereas the identity count is zero modulo c. A supplied right packet I+A still works. Erasure depends on which packets can be prepared.

## Where did it go?

If only the final packet is retained, its prior split cannot be recovered after erasure. A reversible implementation on a promised set of M alternatives must leave at least M distinct external states when the output is identical. Otherwise two starting states would have the same complete successor. Saving just the original A count suffices on that set. For M=145 the record needs eight bits in a fixed-width binary register. Neither erasure nor storing this register establishes an energy cost. Sound, heat and trajectories were not modeled.
