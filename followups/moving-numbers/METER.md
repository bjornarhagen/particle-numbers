# Two numbers from one collision

Experimental · 1 January 2027 · [Replay](meter.py) · [Exact positions](meter_check.py) · [Several links](POLYNOMIAL.md) · [What different readers see](READERS.md)

**Send three pulses from one side and five from the other.** Watch the gap between the two middle sites. The eight nonzero readings, in the prepared unit, are

    2   4   6   7   7   6   4   2

The count gives 8. Subtract one from each reading, add what remains and divide by two. The result is 15. These are the sum and product of the two input counts. All the sites move under the same reciprocal rule. No one commands them after launch.

Here is a purely linear way to make the measurement. Watch the gap immediately to the left as well. It registers eight units in total, one per passing pulse. The central gap registers 38. Thus the two fixed readings are **8** and **(38−8)/2**. We need only three positions at each tick to observe both gaps. No threshold, multiplication of inputs or detection of a stopping event is required at readout. The observation window must cover the passage.

## What was put in?

Use the same [integer model](bounded.py) at scale 24 and cap 20. Consecutive sites interact, even when two sites have the same position. At each tick an edge of signed separation d gives +F(d) to the velocity on its left and −F(d) on its right. All impulses use the old positions. Then add velocity to position.

Write M=8080. A unit here is **M grid steps**. At zero separation the force is zero. At any positive integer multiple of M the force is M. The rule clips the argument at 480, and 480/6 + (480/24)³ = 8080. This is a calibration choice. A much simpler force giving just the sign in normalized units would do exactly the same work on these trajectories.

Edge i joins sites i and i+1. A pulse is a positive gap of one unit. Place a pulses on consecutive edges −5, −6, … moving right and b on 5, 6, … moving left. At the preceding tick the trains are each one site farther out. All other gaps start at zero. Set both central positions to zero in both snapshots and reconstruct positions outwards from the gaps. The left and right preparations are independent. The two snapshots supply velocity.

There is no need for an infinite computer. Choose a common bound N for both counts before launch. With the above distances, observe through tick 5+2N+2 and put each free end three sites farther from the center than that time. A disturbance moves at most one link per tick. Use the same window even if an input is zero.

## Why every pair contributes exactly twice

Let h be a gap divided by M and f its impulse divided by M. On these inputs all gaps remain nonnegative. Then f=min(1,h). The [gap derivation](GAPS.md) gives the ultradiscrete Toda recurrence on this sector.

Number the incoming gaps from zero at the two fronts. The [ordered-coordinate construction](TRAINS.md) has an offset jump at every rank. Each pair holds for one extra tick. The right mover i has already waited for j earlier partners, and the left mover j for i earlier partners. Their positions at the first contact tick t are

    −5−i + t−j   and   5+j − t+i.

They meet at edge zero at t=5+i+j. Their two contact rows are that tick and the next. If h particles occupy an edge, they represent exactly h−1 adjacent contacts there when h>0. Thus h−f counts contacts, including simultaneous ones. Summing it gives 2ab. Either parity of ticks alone gives ab.

For a,b positive the contact rows fill ticks 5 through 5+a+b−1. If only one train is present, every pulse passes singly on a consecutive tick. With neither train present the record is empty. Hence the sum of f gives a+b in every case. On the neighboring edge all pulses pass singly. The total gap there is also a+b. These facts prove the linear reading above.

## Direct check without coordinate sorting

In units of M put s=t−5 and let C(v,n) mean v confined to the interval from 0 through n. The position of site i throughout the undisturbed region is

    i ≤ 0      C(s+i−a,b) − C(s+1−i,a)

    i ≥ 1      C(s+i,b) − C(s+1−i−b,a).

Away from edge zero, adjacent differences are two disjoint trains of binary indicators, so ordinary translation satisfies the update. At the middle the gap is positive exactly for 0 ≤ s < a+b. Its clipped value completes the binary trains on both sides. For instance the impulse on edge −1 is one for −1 ≤ s < a−1 and for a+1 ≤ s < a+b+1. Subtract that from the middle impulse to get the second difference of the stated position at zero. Reflection exchanges the two inputs for site one. The initial rows match, so the formula follows by induction. The [checker](meter_check.py) tests these identities independently.

Afterwards both central positions are b−a. Reversing the operands leaves the complete gap history at zero unchanged but reverses this final signed displacement. If the two counts agree, the late central positions alone can no longer distinguish 0 × 0 from 5 × 5.

## How many sites?

[The two-site bound](APERTURE.md) shows why three neighboring positions matter. For larger and larger packed inputs, a pair of fixed sites cannot keep giving the correct product by a linear measurement, even with a longer observation window.

## What this costs

The example uses unary input. Each extra unit costs a site, the position range increases with the counts, and a full record takes time proportional to their sum. The direct serial path simulation uses a quadratic number of local updates at capacity N. The two measurements are external accumulators. No advantage over conventional multiplication or autonomous calculator is claimed.

[The replay](meter.py) checks all pairs from 0 through 12 at three calibrations and twenty larger cases at the original cap. At 90 and 91 it reads 181 and 8190. Shift the five-pulse launch outward by two sites and the original middle link still gives eight counts but zero product. The contacts have moved one edge to the right. An error of one grid step in the unit also changes the exact readings. Keeping a common coordinate scale matters.

[The next experiment](POLYNOMIAL.md) uses the location of each contact as information. It lets several different launches represent the same integer and asks what another reader sees in those same records.
