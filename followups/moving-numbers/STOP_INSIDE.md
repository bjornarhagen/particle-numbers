# Can the readout tell us when to look?

Experimental · [Source preparation](HEAVY_LIGHT.md) · [Collector](SIGNAL_COST.md) · [Exact count](EVEN_TARGETS.md) · [Verifier](stop_inside.py) · [Control](literal_stations.py)

**One I at a designated location means the four samples are ready to read.** Only BB → I+A+C and II → I are used after preparation. Spatial addresses, selective contact permissions and a fully loaded sample remain essential inputs.

Load X, 2XA, 2X and 2XC as in the source experiment. For capacity M≥1 and N particles put three I in a fifth location for each of the M−N unused slots. Each I in the five locations counts as a unit. The last two sample locations may also perform BB locally.

Give each larger denomination of the [binary collector](SIGNAL_COST.md) a separate station, up to T=3M. Permit two I particles whose denominations add to another listed denomination to collide, sending their one product to that station. This includes any two unit particles regardless of location. BB can run before, during or after any of these transfers. Each contact and its delivery are atomic.

## Proof

The sum of station values over all I particles, including units, plus the remaining number of BB pairs equals 3M. A BB pair counts as one future unit. Each move preserves the sum. A top I leaves no room for another I or an unfinished BB pair. Conversely a terminal configuration must finish all BB pairs first in the logical sense that none can remain in it. Erasing BB events gives a legal merge history from 3M units if we add the unreleased units at the start and leave them untouched until their original release time. The binary collector cannot stall short of its target. Every maximal run is finite, with exactly a+b+c BB contacts and 3M−1 II contacts.

At the first top I read the four weights. For the same starting weight 2, B leaves (2,4,3,6) and C leaves (2,4,4,5). The packet (1,2,3,4) of weight 17 leaves (16,30,29,48). The [inverse](HEAVY_LIGHT.md) recovers all four counts.

The aggregate verifier traverses 500,080 state visits over 1,286 starts through capacity eight. The seeded control keeps the five addresses separate, applies literal table entries, and checks 768 runs through capacity sixteen.

## What the signal means

The observer watches a place. The value 3M is encoded by allowed connections. A free I in an unpartitioned sample would tell us very little. The flag certifies the work on a correctly supplied sample. It does not check delivery of arbitrary missing material, detect a wrong preparation or compute the numerical inverse.
