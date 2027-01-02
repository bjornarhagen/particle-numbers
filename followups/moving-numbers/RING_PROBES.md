# Two equal-weight probes recover all four counts

Experimental · [Survivor memory](RING_MEMORY.md) · [Verifier](ring_probes.py) · [Control](ring_probe_check.py)

Use the same ring, independent uniform starts, fair persistent headings and known positive rates. We can replicate an unknown packet X and supply calibrated stock. No species has a favored direction. Read total weight only, across independent repetitions with specified preparation and observation time.

| Preparation | Add to X | Extra weight |
| --- | --- | ---: |
| U | I and B | 3 |
| V | A and C | 3 |

Write L=i+a, H=b+c and N=L+H for the original counts. Both preparations start at w=L+2H+3. The initial no-loss derivative satisfies

    −n S₁ / κ = (L+1)(w−1)/2.

This counts unordered light pairs and light-heavy pairs. Recover L and H. If both are zero, stop. For positive N subtract U from V. With D=α²κ³/n², and J the mean weight minus the no-loss probability, the [triple calculation](RING_MEMORY.md) gives

    (S₅(V)−S₅(U))/D = N(c−b)/2
    (J₅(V)−J₅(U))/D = [2Na + (H+1)(L−4H)]/4.

Both preparations have the same light and heavy totals, so their common baseline cancels. Solve the first equation for c, the second for a, then use the totals for b and i. For example (i,a,b,c)=(2,3,5,7) gives w=32, scaled initial loss 93 and fifth differences 17 and −457/4. Singleton I and A have identical initial rates, but the last reading is 1/4 versus 3/4.

These are derivatives of an ensemble law. Estimating them from independent terminal weights could be very costly. The proof also spends two distinct preparations and known stock of both heavy species. Their labels set a reference even though their headings are fair. The verifier checks all 35,960 packets of size at most 28. The control uses the full transition generator up to original size two on two rings.
