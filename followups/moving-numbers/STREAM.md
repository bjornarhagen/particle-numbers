# Can one moving network keep adding?

**Experimental follow-up · 1 January 2027** · [Moving numbers](README.md) · [Code](stream.py) · [Probe test](probe.py) · [Sources](../../SOURCES.md#driving-a-stream)

**Yes, for small signed inputs with a designed drive.** Give each sender only its own sequence. Two updates after each submission, the position of a site that receives no external pushes equals the sum. The next result follows one tick later. This works for arbitrary sequences from the specified alphabet without stopping or clearing the motion.

The earlier [multiplier](REPEAT.md) struggles with repeated launches. This experiment keeps its rounded force rule and changes the wiring and input schedule. It handles addition. It has no multiplier.

## Three ways to see zero

Each sender of an ordinary number uses two sites. Positive and negative contributions have separate places. A silent input sends (0,0). A real zero sends (1,−1). The two other allowed values are 1 as (1,0) and −1 as (0,−1).

| Inputs in order | Position showing the sum | Positive contributions | Negative contributions |
|---|---:|---:|---:|
| Silence | 0 | 0 | 0 |
| 0 and 0 | 0 | 2 | −2 |
| 0 and 0 again | 0 | 2 | −2 |
| Silence | 0 | 0 | 0 |
| 1 and −1 | 0 | 1 | −1 |
| −1 and −1 | −2 | 0 | −2 |
| 1 and 0 | 1 | 2 | −1 |
| 1 and 1 | 2 | 2 | 0 |

Each column of readings comes from a different position in the same run. The first gives the ordinary answer directly. The others together distinguish an empty slot from any occupied slot. The observer need not subtract the previous answer. Two zero jobs in a row can hold the same positions for two ticks. Knowing the tick boundaries is essential. A held value does not announce a new event on its own.

## What each sender does

There are four driven sites and eleven passive sites. Nine passive sites each connect to all four senders. One connects to the two positive senders and one to the two negative senders. These are all 40 links. Each driven site has ten neighbors. Every link acts in both directions.

Let s[n] be the sequence at one driven site. It always belongs to {0,1} or always to {0,−1}, with zero before the start. Begin at rest. At update n to n+1, add the following integer to that site's velocity, along with the usual link impulses.

    b[n] = s[n] − 2s[n−1] + s[n−2]
    J[n] = 5 ( b[n] + b[n−2] )

This is a filter with coefficients 5, −10, 10, −10, 5. Each sender needs four past symbols or equivalent memory. A zero after a submission can still require a nonzero push. The sender must finish those pushes even at the end of a run. The two equal contributions spaced two ticks apart are related to [input shaping](../../SOURCES.md#driving-a-stream).

## Why every tick works

Write F for [edge_kick](bounded.py) with scale 24 and cap 20. The positions x of any sender and y of any passive site obey

    xᵢ[n+1] = 5 bᵢ[n]
    yⱼ[n+2] = sum of sᵢ[n] over its connected senders.

The proof also works for any bipartite graph in which every sender has ten neighbors and each passive site connects to at most two senders of each sign.

First assume these formulas hold through a given tick. Consider a positive sender at position 5b. The connected passive position Y is the sum of the **middle** symbols of the triples used to compute b. If b is positive the sender's middle symbol must be zero. The other sites can contribute −2 through 1. If b is negative the middle symbol must be one. Negating all signs covers negative senders.

| b | Possible distance 5b−Y | F on those distances |
|---:|---:|---:|
| 0 | −2 through 2 | 0 |
| 1 | 4 through 7 | 1 |
| 2 | 9 through 12 | 2 |

Negative b gives the reflected rows. Thus at tick n each receiver gets the sum of its neighbors' b[n−1]. This is exactly the second difference required by the formula for y. Each sender feels the opposite impulse ten times. Its net velocity change is

    J[n] − 10 b[n−1] = 5 ( b[n] − 2b[n−1] + b[n−2] ).

That gives the formula for x at the next tick. The zero prehistory starts the induction. Sender positions stay within ±10 and receiver positions within ±2 in grid steps. Four trailing silent slots restore all positions and velocities to zero. No trailing slots are needed between jobs.

## Why five and ten?

Keep the same pulse pattern with positive integer gain g and sender degree k. Require each edge to deliver b exactly across all allowed inputs. That gives candidate sender position g times the two outside bits of the triple, added together, minus k times the middle bit. This follows by integrating the net impulse twice from rest.

On the full four-input receiver, triple (1,0,1) requires F to equal 2 from 2g−1 through 2g+2. The full positive interval for force 2 is 9 through 13, so g=5. Triple (0,1,0) gives k−1 through k+2 in magnitude, hence k is 10 or 11. Triple (1,1,1) with passive position 2 requires |10−k−2|≤2. That leaves ten. This uniqueness concerns this particular edge condition, input alphabet and filter family.

**The cubic term is unnecessary here.** Rounding the distance divided by six to the nearest integer, with ties away from zero, gives exactly the same impulses on every reachable gap. Even a slope from 1/6 inclusive to 5/24 exclusive works in that rounded linear rule. This is a designed digital sum using a range of the force law where its response is simple. Two ordinary registers and an adder cost less.

## Can the answer move another site?

This is the main limitation. F vanishes from −2 through 2. Any network starting at zero and connected to this adder only through the passive outputs stays at zero under these links. By induction every crossing edge exerts zero impulse and both networks keep following their separate trajectories. Even all eleven outputs together cannot move one resting site.

[The probe experiment](probe.py) places one new site at −2 linked to the positive output and another at +2 linked to the negative output. Both start at zero velocity. A first positive reading of 1 or 2 changes the gap to 3 or 4. The new site moves by one on the following tick. The other sign works by reflection. This detects the first occupied slot from rest using stored offsets. The reaction also changes the network.

On two successive jobs of 0 and 0, the positive contact gives 2 then 1 with the probes attached, instead of 2 twice. A negative input on one wire, a blank, the same input and then silence eventually produces a false sum of 1 at tick nine. An external readout and a further physical operation have different requirements.

## Replay

Run `python3 -B stream.py` and `python3 -B probe.py` here. Both use the Python standard library. The first runs all 4,096 three-frame blocks concatenated without resets and a seeded 20,000-frame stream. Controls change the gain, degree, sign counts and timing. The second checks 75 first arrivals and reproduces the disturbance.

These are internal tests of the discrete update. The timing, filter, sign convention and zero code are supplied. We have no continuous-time or efficiency claim.
