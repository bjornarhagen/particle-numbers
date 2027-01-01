# Can a moving multiplier detect a second zero?

Experimental study · 1 January 2027 · [Checker](repeat.py) · [Moving numbers](README.md) · [A separate continuous adder](STREAM.md)

**A second message can be completely invisible at every nonlaunch site for dozens of ticks.** In one special case, a fixed set of seven positions later distinguishes silence from a second zero and recovers both new factors, even without knowing the exact gap. The seven-site result needs an all-zero first payload. The receiver may either know the original release time or monitor a calibrated site from rest. It says nothing about correct processing by the final cells.

## Protocol

Keep the unmodified capped spring network moving. Launch A, B and C from the previous box with D=0 and both references one. After g complete updates apply a second velocity kick at the same sources without clearing any old position or velocity. All new operands are zero, both references one. Compare against an otherwise identical launch with no second kick.

We expected the capped links to hide some launches. The seven-site recovery and tick 53 emerged during exploration.

The [first-arrival experiment](ARRIVAL.md) starts from rest. Here the first launch is A,B,C in {−2,…,2}² and D=(0,0), both references one. The second zero is a second launch with all four pairs zero and both references one. It adds 24 times the corresponding signed reference pattern to the existing velocities after update g, before update g+1. Nothing else changes. The new signal first affects positions at the launch sites at absolute tick g+1.

## How long can the second zero be invisible?

Use the same launch with and without the second kick. At each delay compare the complete vectors of exact positions seen by each specified set of sensors. This comparison grants knowledge of the exact earlier launch and its unperturbed continuation. Matching traces rule out any detector restricted to those positions over that interval. A difference does not by itself provide a practical detector.

| Monitored sites | First difference at delay 2 | First difference at delays 3–12 | No difference through delay 12 |
|---|---:|---:|---:|
| Four sites 360,361,439,368 | 18,298 | 49,307 | 119,895 |
| Sixteen signed rows from the first negative bank | 22,289 | 72,296 | 92,915 |
| All 812 sites outside the launch layer | 43,218 | 84,600 | 59,682 |

The denominator is 187,500 in each row. The three sets are nested. At gap one all four-sensor vectors differ at delay two. At gap three, 4,281 launches still have identical traces across all 812 sites after 12 more ticks. With all six first cells −2 and gap 12, the first difference even across all 812 sites comes **123 ticks after the second kick**. For first cells (−2,−2,−2,−2,−2,−1) at gap three a difference occurs at delay 22 on the large set and 28 on the four. The disconnected source copy 296 always changes at delay one. It records a reference directly, which is a different measurement.

## A controlled case with a delayed read

Start with all-zero operands and both references one. After a gap of 3 through 20 updates, optionally send any of 625 second ordered factor pairs A,B, with C=D=0 and both references one. Include no second message as a separate possibility. All times below measure absolute ticks from the original release.

| Tick | What becomes observable |
|---|---|
| Through 37 | Every nonlaunch position agrees across silence and every message at every tested gap. |
| 38 | Site 961 separates every second message from silence. Its value depends on the gap. |
| Through 52 | At the same gap, all second factor pairs give the same entire history on all 812 nonlaunch sites. |
| 53 | Six positions distinguish the second factors. A seventh distinguishes no second message from a genuine second zero. All four original first-arrival positions still agree with silence. |

For the specific gap three, the original four positions have no difference between silence and another zero through **192 updates after the second kick**. This is a finite observation.

## Why the signal waits

Each force clips beyond distance 480 and then remains at ±8,080. Two states that differ only in a source velocity can have identical impulses if the affected links stay on the same saturated side. When that happens the velocity difference persists, the position difference grows linearly, and every other site remains identical.

Fix a gap and compare against a second zero sent at that gap. At an operand source with signed slot multiplier s, after k further updates the difference is 24 k s times a new cell, provided there has been no impulse difference yet. The checker verifies, for every affected link in the baseline with separation d, that

    |d| − 480 − 48 k |s| ≥ 263

at all force evaluations after source displacement up to and including tick 51. The bound covers all cells in −2…2. Induction therefore gives identical nonlaunch positions through tick 52. The separate silence comparison includes reference changes and was enumerated directly.

At tick 52 the A and B launch sites in the zero baseline are back at position zero. The three sites 364,365,366 have positions −1986,1986,1986. Sites 372,373,374 repeat the pattern. The new operands have accumulated a drift of L = 24(52−g) per unit slot and per unit input.

Let K denote the actual clipped, rounded impulse from [bounded.py](bounded.py). A positive signed tap of cell z has eight slots at +z and one at −2z. Its contribution at baseline separation D is

    F(D,z) = 8 K(D+Lz) + K(D−2Lz).
    G(z) = F(1986,z) + F(−1986,z).

At tick 53 write (a,b,c) for positions at 364,365,366. The opposite baseline positions cancel. The B terms cancel in a+b and the A terms cancel in −a−c by oddness. Consequently

    a+b = G(A₀),     −a−c = G(B₀).

Repeat using 372,373,374 for the second cells. The code builds one inverse for G across all 18 allowed gaps from the impulse law. The 73 distinct values never give conflicting cells. For gap three, the five values in increasing input order are −77344, 11688, 0, −11688, 77344. The force curve is nonmonotone after combining taps. A digital observer uses one shared table, two sums per cell pair, and the known reference calibration.

The seventh site, 961, reads −17,196 at tick 53 under silence and a different value for every tested second launch. Use this exact equality first. The rest of the rule returns both factors for all 11,250 message cases. Gap 21 is a counterexample to extending the result. At that gap the whole nonlaunch snapshot has just 81 distinct vectors across 625 second factor pairs. This remains a test of a particular prepared trajectory. It assumes either timing information or prior arming, exact positions, integer clocks, synchronized input sources and a known range of gaps. It requires no clearing between the two launches.

## A way to find the reading time

The absolute tick does not have to be supplied to a receiver armed before the first release. Monitor site 961 every tick from rest. The union of its tick-53 values for silence and the 18 allowed gaps has just 13 values. None appeared earlier at that site in any of the tested runs. The smallest distance from this set to an earlier position was 338 units. Check membership in the explicit 13-value set in the checker. At the first hit, read the other six sites simultaneously, or use their buffered samples from that same tick. The silent label means no second kick in the admitted gap range. This test cannot rule out a future launch.

This is an additional exploratory calibration. It assumes a fresh start, known first payload, exact integer sampling and the bounded gap contract. The minimum below concerns snapshot identification, not the preceding monitoring protocol.

## Why seven here

At gap three only 32 grouped positions vary with the second factors. Each one gives identical values on silence and a second zero. They induce 16 distinct partitions of the 625 messages. For each partition the checker marks all input pairs that collide. Every five-partition intersection has a collision. There are 368 sets of six partitions whose intersection is empty. Thus six varying coordinates are necessary to recover the factors. A further coordinate is necessary to separate zero from silence. The lower bound concerns raw individual nonlaunch positions at tick 53, with no earlier readings, no adaptive sampling and no extra measurement types.

## Replay and scope

Run `python3 -B repeat.py` here with NumPy and assertions enabled. The exhaustive sweep takes longer than the other moving-number checks. The checker uses the original network's identical-neighborhood grouping, which remains valid because all members share the extra velocity kick. The sweep compares each perturbed continuation against the earlier unperturbed trajectory in batches. The check uses integer bounds for the long-arithmetic arrays and checks additional trajectories through ungrouped individual-edge updates. The inverse uses the impulse law and the observed geometry at tick 52. The choice of sites, delays and calibration was made after exploring this system. All checks are internal.
