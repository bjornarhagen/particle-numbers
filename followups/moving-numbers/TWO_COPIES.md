# Two copies, four ordinary readings and a finish signal

Experimental · [Restricted lower bound](SOURCE_GENERATION.md) · [Different routing constraints](HEAVY_LIGHT.md) · [Verifier](two_copies.py) · [Control](two_rooms.py)

**Two prepared input weights suffice to recover every count and say when to look.** The design spends an extra resource. It lets the kind of contact determine where products go.

Load a complete packet X=(i,a,b,c) of N particles and its right product XA=(a,i,b,c) in two chambers. Their ordinary positive weights are both W=i+a+2b+2c. Keep two empty output rooms L and R. Use M≥max(1,N) slots, with one extra I for each genuine blank.

| Original | First chamber | Second chamber | What happens | Four final weight contributions |
| --- | --- | --- | --- | --- |
| I | I | A | Collect the first I | 0,1,0,0 |
| A | A | I | Collect the second I | 1,0,0,0 |
| B | B | B | BB releases I, sends A+C to L | 0,0,3,0 |
| C | C | C | CC releases I, sends A+B to R | 0,0,0,3 |

Only cross-chamber BB and CC contacts are allowed on heavy particles. No matching of individual identities is required. The two copies have equal counts of each heavy type. Every maximal schedule therefore uses exactly b+c such contacts. A contact deposits its products atomically. No product in L or R can react again.

The final weights are **(a,i,3b,3c)**. For example (1,2,3,4) has W=17. At M=10 the 18 contacts leave weights (2,1,9,12). The observer reads only the ordinary positive weight in each room. It still needs four places and the conversion rule. The factor three is the weight 1+2 of the residue, fixed by this table and this routing.

## An irreversible indication

All I from either chamber, the heavy contacts and the blanks are unit particles. There are exactly M, counting unreleased units. Put h=max(1,ceil(log₂ M)). At each set bit j of 2^h−M put a spare I at level j. Allow any two I of equal level to undergo II → I one level up, from level zero to h. A top I is the signal.

The sum of 2^j per I at level j plus pending heavy contacts remains 2^h. A top I therefore excludes unfinished work. Without it, a terminal state would have no heavy contacts and at most one I at every lower level, worth at most 2^h−1. All runs terminate because a heavy contact removes one pending pair and a carry removes one active particle. Work is b+c+M+popcount(2^h−M)−1. The padding avoids treating an untouched sample I as the flag when M=1.

## What is paid for

The complete initial weight is 2W + (M−N) + popcount(2^h−M). The input-dependent multiplier two attains the [identity-release lower bound](SOURCE_GENERATION.md) on full trays. It is **not** a universal minimum for measurement. The earlier [nine-weight minimum](HEAVY_LIGHT.md) requires all four outputs to be the original sample rooms, with no selective new residue outlets. Directly sorting every incoming species into its own bin would make the task trivial.

The device certifies processing after correct loading. If the A from a light pair is delayed, its I alone can already fund the signal. At M=1 the reading then imitates a genuine empty packet. The wiring, copy operation and blank markers are all supplied. Ordinary arithmetic itself has not selected this experiment.

The verifier checks 118,754 packets through M=24 and visits 4,346,417 states when grouped by M,b,c. The control applies the actual table at each contact with explicit addresses for 1,024 schedules through M=64.
