# Reusing the packet without reading it

Experimental · [Single gate](PACKET_SHEAR.md) · [Whole-packet calculation](packet_chain.py) · [Individual crossings](packet_crossings.py)

**Eight moving packets with fixed connections calculate (a+b)(a−b)+c.** The sum and difference use the very same two inputs. Neither intermediate result is observed, rounded or prepared again. We read the final vertical first moment once. Time and distance separate the operations.

## Fixed tracks

Give each packet its own track with propagation speed σᵢ equal to +1 or −1. Each track has one packet. A connection j→i adds the term 2m(ρⱼ)X·∇ᵤᵥρᵢ on the left of the transport equation for track i. Here m is the local vertical first moment and X the [fixed translation or shear field](PACKET_SHEAR.md). No control turns a connection on or off.

Every initial longitudinal profile has width at most one, centered at −σᵢτᵢ with τᵢ=4(i+1). For two connected tracks of opposite speeds the overlap interval lies within half a time unit of (τᵢ+τⱼ)/2. The equations never change the longitudinal speed. Internal transport cannot broaden this interval.

| Track | Speed | Prepared state | Drivers in order | Vertical moment after crossing |
|---|---:|---|---|---:|
| 0 | +1 | a | None | a |
| 1 | +1 | b | None | b |
| 2 | −1 | c | None | c |
| 3 | −1 | Blank | 0 up, 1 up | a+b |
| 4 | −1 | Blank | 0 up, 1 down | a−b |
| 5 | +1 | Blank | 3 across, 4 shear | (a+b)(a−b) |
| 6 | +1 | Blank | 2 up | c |
| 7 | −1 | Blank | 5 up, 6 up | (a+b)(a−b)+c |

A blank is a centered unit cloud, so it is already a physical resource. The copy of c aligns the directions. All connections are specified by the table. Two packets that pass without a connection do nothing to one another.

## Why it works

Every packet finishes receiving before its first use as a driver. Two encounters sharing a track have centers at least two time units apart. Along each receiving ray the driver therefore presents exactly its finished profile, possibly deformed by earlier operations. Integrating its local moment over that crossing gives its full vertical moment. The [one-gate identities](PACKET_SHEAR.md) apply successively. In particular the sum and difference are used directly by track 5. The graph is acyclic, so the transport equations can also be solved in track order by characteristics.

All nine crossings are complete at time 30.5. The calculation uses three inputs, five fresh blanks, separate channels and a directional coupling. Every original input is still present. The squared field norm on each track is conserved because internal motion preserves area. This is a property of the ideal transported density. It does not establish the energy cost of a physical actuator measuring the internal moment.

## Independent checks and failure

One program moves whole lobes with exact signed centers, checking 1,029 triples and spellings. A second program solves for every individual meeting of four narrow lobes per packet, sorting by the actual spacetime crossing. Its 27 signed cases agree with the independently expanded reference a²−b²+c. The second check has no intermediate summation into a single driver value. Each receiving lobe encounters each driving lobe separately.

Change only the spacing of the τ values to 1/11. All 27 point-lobe controls now disagree. For (−2,−2,−2) the final value is −13515/8192 instead of −2. The program checks that no two events on the same lobe tie. Sufficiently narrow smooth longitudinal lobes preserve that order. A partly prepared answer can be used too early.

The numerical ordering in the check is a way to solve the specified motion. The number of fields, connection graph, initial separations and prepared internal directions are part of the computation.
