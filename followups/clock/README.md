# Can the same launch data hide every winding in an interval?

[Follow-up guide](../../FOLLOWUPS.md) · [Sources](../../SOURCES.md#follow-up-methods)

*Particle Numbers · AI-assisted project follow-up. A [separate Lean proof](../shared/) verifies the qualitative interval theorem. The specific construction, estimates and numerical examples here are outside that proof.*

**The written argument gives a family for each requested interval.** Fix the wait $t$ first. Unless $t$ is an integer multiple of $\pi$, for every positive integer $N$ one finite family can give every integer from $-N$ to $N$ at that wait. All launches have zero winding, identical brightness at every marked position and identical power at every signed frequency. Both band edges can be occupied. The project reviewed the [original proof](../waves/CLOCKS.md) and developed a [second proof with a bandwidth bound](PROOF.md).

The family can depend on $t$ and $N$. A reading requires a curve that misses zero. Passing through zero between reads is allowed and necessary for a change in winding. At $t\in\pi\mathbb Z$ the free multiplier $e^{-ij^2t}$ merely translates the launch. Only zero is possible then.

## How the information stays hidden

Think of two arrays available to a program. One lists the brightness at each point, the other lists the power at each signed frequency. Neither gives the angles of the complex coefficients. Even the two arrays together can leave several choices of those angles. A single deterministic update of the full complex array can reveal which choice was made.

The second proof places would-be zeros on a fixed grid. A finite Fourier transform makes one hidden sign control each group of sites. A negative sign adds the group size to the turn count. The same frequency shift subtracts a fixed number from every answer. Only the signs vary. The schedule, waves used as factors and read rule are fixed before launch.

For example at $\pi/2$, groups of sizes 1 and 2 with a shift of $-1$ give the following [exact example](exact.json) at $K=50$.

| Signs | Sites counted | Final winding |
| --- | ---: | ---: |
| ++ | 0 | −1 |
| +− | 2 | 1 |
| −+ | 1 | 0 |
| −− | 3 | 2 |

## Three separate claims

* **Small examples.** The earlier $K=2,3,5$ classes have exactly 2, 4 and 4 launches up to global phase. They give respectively 2, 3 and 4 distinct answers at their selected waits. Independent integer checks confirm both the outcomes and completeness. Three answers first become possible at $K=3$. I make no optimality claim for four.
* **Fixed band.** At any fixed $K>0$ a class cannot contain both $-K$ and $+K$ as outcomes. The product of the root radii would have to be both above and below one. The interval theorem allows a larger band.
* **General theorem.** In the second proof, set $d=2N+3$, $n=\lceil\log_2(d+1)\rceil$ for an upper bound. One may take $K\le(((2n+1)d+2)3^n-1)/2$ for every allowed wait. The proof may use a smaller $d$. This is a sufficient bound, with no claim that the required precision is practical.

## Where the claim stops

The original proof's main risks hold up, including the real limiting phase, the common choice of sites, the inward root sign and the single small amplitude. Larger amplitudes can lose an answer. At fixed bandwidth and normalized power, both read margins must tend to zero near a translation if the winding changes. Even joining 6,144 samples by lines can report −1 for a launch that winds zero. No universal noise tolerance, completeness for the large families or laboratory realization follows.

[Audit, counterchecks and replay instructions](AUDIT.md) · [Second proof and precision limit](PROOF.md) · [Integer windings](exact.json) · [Small classes](classes.json) · [Phase tests](stress.json) · [Full wave diagnostics](spectra.json)

**Sources.** Particle Numbers studies 201, 675 and 677, and the previous [report](../waves/README.md), [proofs](../waves/PROOFS.md) and [clock construction](../waves/CLOCKS.md). The small examples and moving-site argument belong to those sources. The fixed-grid construction, estimates and check programs here are independent derivations for this audit.
