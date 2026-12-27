# 243 · Which shifted responses defeat feedback?

[238](../238-adaptive/) showed that seven readings are still
necessary for an exact answer when the observer can choose
each new reading after seeing the last. The proposed proof
for the best tolerances at eight and nine failed. Here we
test whether changing the signs or sizes of the simulated
errors repairs it.

## Setting and forecasts

Use the signed groups and winding W at grid tick 2,100 from
[148](../148-mixed/). The observer knows n≥69. For the 55
pairs i=(s,t), 1≤t≤s≤10, let hⱼ(s) count marked slots in
the length-s window ending at j. The true mean is

    yᵢ=Yᵢ/(nwᵢ),    Yᵢ=Σⱼ hⱼ(s)² hⱼ(t),    wᵢ=s²t.

Each reading may err by at most μ/(2n), with μ=1/300 for
eight queries and 1/192 for nine. Each query can depend on
the previous replies. The [fixed menus of 233](../233-minimum/)
work with strictly smaller errors at every n≥69. Our predictions
concern **failure at equality for every sufficiently large n**.

At each budget try one common response list from a central
ring. For Lᵢ=⌊μ wᵢ⌋ and any integer aᵢ from zero to Lᵢ,
answer the request for pair i with

    yᵢ + (Lᵢ/2−aᵢ)/(nwᵢ).

The default aᵢ=0 uses the positive shift. Reversing i means
aᵢ=Lᵢ. The controls and first predictions use only these
two endpoints.

* **Eight.** Reverse only (10,9). Predict this suffices to
  defeat every adaptive rule with eight queries.
* **Nine.** Reverse all pairs (8,3), (8,4), (8,5). Predict
  this suffices for nine queries.
* **Controls from 238.** Require failure at eight with
  all positive, and at nine both with all positive and with
  only (8,3) reversed. These are rescored examples. Check
  their supplied defeating menus directly and look for a
  displacement on each of those menus with the new shifts.
* If either first prediction fails, try a finite search over
  shifts. Predict some **endpoint** assignment succeeds even
  then. Preserve failed proposals and inconclusive searches.
  An interior assignment would also prove the corresponding
  adaptive bound.

### Why these signs?

For any displacement from the center that gives the same
answers along a chosen path, the raw reading changes are
integers satisfying

    −aᵢ ≤ ΔYᵢ ≤ Lᵢ−aᵢ

on the chosen readings. This condition is exact by 238.
The observed failures there suggest relationships between
the allowed signs, independent of the observer.

At eight the failed menu keeps Y(10,2)=Y(10,1)+Y(9,1) and
the mark count unchanged. Thus ΔY(9,8)+ΔY(10,9) is divisible
by six. Their two magnitudes are at most two and three. If
they have the same sign they both vanish. At nine one failed
menu needs opposite signs for ΔY(8,3) and ΔY(10,3) to change
W. Another needs equal signs for ΔY(8,3) and ΔY(8,5) since
their difference is a multiple of 26. We include (8,4)
as a further test because the [raw count rows](../233-minimum/readings.csv)
give Y(8,4)−Y(8,3)=12k+2U₆. Here k counts groups and U₆
counts those with negative sign. When k and Y(6,1), Y(7,3)
are fixed, 2ΔU₆ is a multiple of three, so a difference
of magnitude at most two must vanish.

These observations use the earlier counts and failed menus.
We have not searched the new assignments.

## A finite proof test for any chosen shifts

First test one fixed offset list. For each menu of at most r
readings ask whether an integer displacement d in the thirteen
counts of 233 changes W while satisfying the intervals on the
menu. The raw reading changes are Rᵢd with the integer rows Rᵢ
of 233. To certify that **every** menu leaves a change possible,
retain a finite family of such d. For each d the readings that
violate its interval are its detecting set. Prove, using all
55 candidates, that no selection of r readings meets every
detecting set. A displacement that changes W but is undetected
on that menu then exists for every possible path of queries.

Use [238's common central ring](../238-adaptive/PLAN.md#one-actual-central-ring-for-all-the-displacements)
for this finite family. The ring realizes the same list of
shifted answers no matter which readings are requested. The
path taken on those answers misses a displacement changing W.
Its displaced ring can give the same answers at every query.
This proves the desired ambiguity, even with errors fixed on
repeat queries. The same finite-scenario argument from 238
precludes a uniform probability-one guarantee for randomized
observers. We make no claim about typical data.

### How a failed menu rules out many proposed shifts

For a given menu some offset lists may force W to be fixed.
Test these cases by the integer elimination of 233 with the
chosen intervals. Keep each defeating menu as evidence against
that shift list. A failure can often be extended to an entire
box of shifts

    lᵢ ≤ aᵢ ≤ hᵢ

on the menu. Allow every raw change in [−hᵢ,Lᵢ−lᵢ] and
repeat the test. If W is still fixed, no assignment in the
box can work. Off-menu shifts are unrestricted. Reversing all
entries at once gives a second excluded box by taking −d.

Find the next proposal outside the retained boxes, first on
the two endpoints per coordinate and then, if useful, on the
full domains 0,…,Lᵢ. One exact approach is to start with the
full product of the chosen domains. Discard any subproduct
contained in a forbidden box. Otherwise split where a box
covers some but not all choices, or retain a point outside
the boxes. Repeat. A menu and its forbidden box can sometimes
give a much shorter proof than enumerating all assignments.

If the boxes cover **every** assignment, even arbitrary real
shifts common to the center cannot repair the proof. Indeed
for any response compatible with a central ring, the possible
raw integer changes at each reading form an interval containing
zero of integer span at most Lᵢ. It is contained in some
[−aᵢ,Lᵢ−aᵢ] as above. This conclusion is restricted to lists
that are themselves allowed at one common ring. A failed common
response argument does not imply a successful adaptive algorithm.
A strategy changing the errors in response to the observer's
choices might still work.

## Implementation and scope

* Stage `readings.csv`, `search.csv`, `witnesses.csv` from
  233 and `adaptive.py` from 238. Use `offsets.py` with these
  inputs and a separate `check.py` that imports neither driver.
  The order of search, pruning and choosing larger boxes can
  be changed. Try at most 40 new lists per budget, including
  the specific first forecast. Mark any unfinished coverage
  as open.
* Retain the proposals and defeating menus in `attempts.csv`
  with their excluded boxes. Include the three old controls
  and their direct comparisons under the new proposal.
  Independently verify each claimed impossibility by integer
  elimination. Any claim of full coverage by forbidden boxes
  must also be verified independently.
* In `shifts.csv` store the displacements for each successful
  exclusion with signed edge counts. Verify common length,
  flow, realizability and all 55 raw changes, using independent
  direct counts on signed gaps. Require the winning fixed menu
  to detect every such pair at 99% of the error allowance.
* In `coverage.csv` retain the outcome, number of attempts,
  offset type and positions, successful displacement count and
  sufficient starting n where available. No optimality of the
  length bound is assumed.

Failure of independent verification withdraws the corresponding
claim. We keep the model, fixed grid tick and assumptions of
148 unchanged. There is no new wave integration.
