# A delay can replace the shared heading

Experimental bound · [Three copies](RING_NO_STOCK.md) · [Shared heading](RING_SHARED_LIGHT.md) · [Verifier](ring_delay_gap.py) · [Control](ring_delay_geometry.py)

Take an unknown light, three identical copies, no other particles. Every heading is an **independent fair sign**, including the heading of any new particle with no matching parent. Keep the heading of a matching parent, choosing fairly between ties. No label is assigned a direction. Motion has unit hop rate and contact rate K=10⁶ per pair at the same site.

A carefully timed weight measurement can tell III and AAA apart. Even the **sign** of the useful decision changes from the shared-heading experiment. Here a weight of one favors I.

| Sites n | Initial sites | Deadline T | P(weight one given I) | P(weight one given A) |
| ---: | --- | --- | ---: | ---: |
| 10¹⁴ | 0, 100,000, n/2 | n/4 + 10⁸ | 0.375 ± 0.010 | 0.250 ± 0.010 |

These are analytic intervals. With 840 independent launches, report I if the fraction at weight one exceeds 5/16. Both error bounds are below 1% by Hoeffding, since 2·840·0.0525² exceeds log(100). This uses 2,520 copies. The scale of this sufficient construction is a substantial limitation. No such large simulation was run.

## Which histories carry the difference?

Call the first two particles the near pair, initial separation d. To reach weight one, all three must have combined. The first reaction is II or AA, producing I in both cases. The second reaction needs no label information. Divide the initial directions into three cases.

| Directions of the near pair | Frequency | Conditional success for I | For A |
| --- | ---: | ---: | ---: |
| Same | 1/2 | 1/2 | 1/4 |
| Toward each other | 1/4 | 1/2 | 1/2 |
| Away from each other | 1/4 | 0 | 0 |

The table describes the ideal decisions with exceptions whose probabilities we bound in the next section. If the near pair heads the same way, its gap changes only by fluctuations. **Time passes before they meet.** With I they keep their direction. An opposing third particle can then meet the survivor near time n/4. With A the direction is drawn afresh. Reversing when the outsider originally travelled with them loses too much time to make up half a lap. Reversing when it travelled against them leaves parallel motion. Only an opposing outsider and an unchanged direction succeed.

If they approach, the first contact is early and both outputs have a fair sign. If they separate, by the time either can react with the distant particle, the remaining particle is still about half a lap away.

## Error accounting

First use instantaneous reaction on encounter. Set B=30,000,000 and S=400,000,000. Couple the three original free Poisson clocks and one survivor clock. Except on a set of probability below 0.00000034, each stays within B of elapsed time up to T. For one sign and one clock the maximal exponential bound is exp[T(exp(r)−1−r)−rB] with r=0.0000012. This dominates the negative sign too. Use eight times that bound. Clocks for unused continuations can be sampled in advance.

For a same-heading near pair, the gap walk has rate one in each direction. Except with conditional probability below 0.00195+0.01698, its first meeting time τ is between S and n/8. For an early crossing use exp[S(exp(u)+exp(−u)−2)−u d] with u=1/8000, adding the term with n−d for the other way around. For a late crossing use the [two-tag survival bound](RING_MERGE.md) at n/8. Requiring immediate contact only shortens that time. This exception is charged with factor 1/2 for the initial signs.

Here are the deterministic margins. Unwrap the ring, using the third particle's initial position as the half-lap target. Write u for the first sign, w for the outsider sign and z for the product sign. After a same-heading merger the relative advance is

    uτ + z(t−τ) − wt,  within d+3B.

For approaching signs replace uτ by zero within the same tolerance, since the meeting site is between zero and d and τ≤d/2+B. For each fixed sign choice this expression is affine. Check at the extreme delays and times τ,T. A successful path has crossed a half lap by T−2. A failed path stays strictly between the two half-lap targets. Integer steps cannot skip the meeting. For separating signs, the first possible encounter is after n/4−d−B. The near pair is then too far apart for a second encounter before T. The control enumerates all corners and sign choices.

Finally, insert the two contact races. At each first encounter draw a reaction wait and the competing hops. Charge failure if a hop wins or the wait exceeds one. Otherwise all positions stay fixed during the delay. Restart the independent paths from that state by memorylessness. The two delays consume at most the reserved two units. The cost is bounded by 5/K+2 exp(−K). Using the unrounded terms in the verifier, the total probability of any exception is below 0.00947. No independence between the clock margins and the early or late meeting event is needed.

The gain is created by placement and timing together with a supplied memory rule. Waiting until the end always gives one light. Drawing fresh headings for every output makes the two whole weight histories identical in law.
