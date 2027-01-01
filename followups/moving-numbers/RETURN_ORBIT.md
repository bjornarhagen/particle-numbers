# One pass to calculate, one pass to restore

Experimental · [Internal interactions](DRIVER_RECOIL.md) · [Copy](CLEAN_COPY.md) · [Return program](return_orbit.py) · [Distance checks](orbit_roots.py) · [Finite widths](RETURN_MARGIN.md) · [Energy](RETURN_ENERGY.md)

**A periodic path for the work packets and one straight exit for an answer can schedule the entire calculation.** Every internal operation is undone by the second crossing of the same tracks. The result leaves before that second pass. This construction uses fixed geometry and an interaction that depends on the direction of crossing.

## Build the tracks

Take any [compiled program](PACKET_CAPACITY.md), or the [eight-track example](PACKET_CHAIN.md). Number the n work tracks from zero. Write σᵢ for the initial direction ±1, τᵢ=4(i+1) and H=4n+8. Place their centers at

    xᵢ(t) = σᵢ(H sin(t/H) − τᵢ).

Each is an unforced harmonic oscillator about −σᵢτᵢ with period 2πH and initial speed one in magnitude. For a connection j→i define r=σⱼ(xⱼ−xᵢ). The directions are opposite, so r=2H sin(t/H)−τⱼ−τᵢ. On the first quarter of the period it increases through zero. The second quarter traces those crossings in reverse. There is no crossing in the other half. The sum of the labels orders the meetings just as on the original straight tracks.

## Which operation does a crossing perform?

Use the [reciprocal internal maps](DRIVER_RECOIL.md). Multiply the specified interaction by k(r) dr/dt, where k is a smooth unit-integral function of compact support near zero. An increasing complete crossing integrates to +1. A decreasing crossing integrates to −1. The inverted sign comes from relative velocity. The same exposure with absolute speed would apply the operation twice.

At time T=πH/2 the outgoing copy crosses the final work track f=n−1. Give the new packet the straight path

    x_out(t) = σ_f (H − τ_f − 2(t−T)).

Its signed separation from the last work packet, taken as σ_f(x_f−x_out), increases at rate 2+cos(t/H)≥1 throughout. It has exactly one encounter. Only those two tracks are connected at this port. A fresh, centered copy receives the vertical mean of the result. The [copy rule](CLEAN_COPY.md) leaves the source's complete internal state unchanged.

The second pass applies the inverse maps in reverse order. Simultaneous disjoint operations commute. Thus all work packets regain their initial internal states. At the full period the work coordinates and velocities have returned as well. The escaping copy is a new resource for every output. For m original encounters there are 2m+1 complete encounters and one extra track.

## Control

For (a+b)(a−b)+c the eight work packets plus one output require 19 encounters. All 343 signed cases restored every work packet. Leaving the interaction sign unchanged gave the same 343 correct answers and 343 incorrect final work states. With inputs 2,1,4 the answer was seven either way. The five work blanks read 6,2,6,8,14 in the failed return.

One program calculates event times. The second solves the distance equations and checks orientation and period. The claim so far concerns prescribed orbits and internal contact maps. The [finite support argument](RETURN_MARGIN.md) and [Hamiltonian calculation](RETURN_ENERGY.md) address which assumptions can follow from motion. Delays within an interaction require further tests.
