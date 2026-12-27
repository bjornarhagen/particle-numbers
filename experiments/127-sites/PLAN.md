# 127 · Does the same turn happen in the same place?

One turn gained in two launches can come from completely different events. Compare both time and position, down to a fraction of one numerical cell, using the exact discrete launch records of [119](../119-launch/), [121](../121-decks/) and [124](../124-triples/). This plan follows the results of 119 and the earlier floating-point timings in the other two plans. It precedes the new launches of 121 and 124. We use no new simulation.

## Six predictions from the larger rings to the smaller ones

Take the critical events of 119. Index a patch by the tick t of its upper time boundary and the index j of its left spatial vertex. A slot consists of 128 sites. Indices wrap modulo N = 3,456. Use the five triples 026, 017, 028, 037, 038 of 124. For example, 026 places marks at 0, 2 and 6. A placement in a six-mark ring sends each slot m to q+εm modulo 27, with ε = ±1. By the pulse centering this sends the isolated event's site j to

    q·128+j                for ε = +1,
    (q+1)·128−2−j          for ε = −1.

The sign multiplies by ε. Elapsed time within the step is unchanged. The spatial fraction within a reflected cell changes from x to 1−x. These identities apply exactly to an isolated triple and its translate or reversal. We test whether adding the other three marks alters the event.

Reading the positions and signs from 119 and applying these identities backwards predicts the following isolated events. These six occurrences refer to **three distinct predictions**. Two and three copies of the same prediction need the same answer.

| 119 ring | Tick | Site | Sign | q | ε | Isolated triple | Predicted site | Predicted sign |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| A | 967 | 1166 | + | 12 | − | 026 | 496 | − |
| C | 967 | 3342 | + | 2 | − | 026 | 496 | − |
| B | 1204 | 489 | − | 7 | − | 017 | 533 | + |
| C | 1157 | 3030 | − | 20 | + | 037 | 470 | − |
| D | 1157 | 726 | − | 2 | + | 037 | 470 | − |
| D | 1157 | 1192 | + | 12 | − | 037 | 470 | − |

Require a unique zero in each specified target patch, at the stated tick, with the stated sign. Also predict that all six displacements, measured after translating or reflecting, are below 2⁻²⁰ of a cell in **both** coordinates. Several corner records in 119 already agree after those transformations. The isolated events have yet to be checked. We do not claim that the exact zeros coincide.

## Forward predictions to new rings

Use [124's predicted history](../124-triples/PLAN.md#predictions-and-ways-to-break-them). At tick 1,373 expect a net +1 in 028. At tick 1,384 expect a net −1 in 038. At each of these two ticks predict a single zero of the respective triple. Translate or reflect it to **every** placement below, including the ones whose predicted winding contributions cancel. Require the same tick, mapped site and mapped sign in each indicated 121 launch. Score the eight placements separately. Also test the stronger 2⁻²⁰ criterion. A failed premise about the isolated event counts as a failed prediction. Keep the later four predicted changes of 038 as a separate challenge, applying the same criteria to the four placements at ticks 1,390, 1,454, 1,506 and 1,542, with isolated signs +, −, + and −.

| Triple | 121 placements (ring, q, ε) |
|---|---|
| 028 | (A,1,+), (A,3,−), (B,3,−), (D,2,−) |
| 038 | (A,3,−), (B,3,−), (B,19,+), (C,12,−) |

This is deliberately stronger than an inclusion-exclusion claim about net winding. The extra marks can lie near the predicted event, particularly close to the reflected placements at q = 3. For a negative control move each predicted cell forward by one whole slot with no change in time or sign.

## Measure displacement without fitting a trajectory

Use the four saved corner vectors a, b, c, d in order around a patch, starting at its lower left corner and moving first in time. At normalized time y the determinant

    det((1−y)a+yb, (1−y)d+yc)

must vanish whenever the bilinear patch is zero on that time slice. In the same way at normalized position x use

    det((1−x)a+xd, (1−x)b+xc).

Both are polynomials of degree at most two. Strict opposite signs at 0 and 1 guarantee exactly one root in the open unit interval. Since the original patch already has a certified zero, each root gives its corresponding coordinate. This extra test only applies to cells with exactly one zero. Use the full interval [0,1] for a coordinate if either endpoint sign is uncertain or the signs agree. Do not infer a precise location from such a failure.

Each saved component, in units of 2⁻⁴⁰, can differ from its true value by at most two units. The same allowance applies to every interpolated component. For a determinant of two vectors u,v, the absolute error is bounded by

    2(‖u‖₁+‖v‖₁)+8

in squared units. Clear denominators at each dyadic slice. On a 2⁻³⁶ grid use two binary searches to move the strict left and right signs towards the root. Retain only endpoints whose signs are certified. Monotonicity of the **test** is unnecessary because a strict sign always locates the true point on the appropriate side of the unique root. The checker will independently verify the resulting brackets with rectangular interval products.

Report lower and upper bounds for absolute displacement on each axis by subtracting the intervals. For a matched cell the displacement is measured in fractions of one time or spatial step. Multiply by 1/40 for time and 1/16 for space in physical model units. A positive lower bound on either axis excludes exact coincidence. An upper bound alone cannot prove equality.

## Two broader falsifications

1. Compare **all** signed zeros of the five isolated triples across **all** occurrences in the eight larger masks. Include even events that cancel within one tick. For each predicted patch compute the distance m in lattice indices from the nearer of its two vertices to the nearest site of any of the three added marked slots. At m ≥ t the added marks cannot affect either corner layer by the exact stencil, because the first change in a displacement can occur only at tick one. Require equal counts and matching enclosures there. Elsewhere compare the results grouped by m h/(t d) above or below one, with h = 1/16 and d = 1/40. Speed one is a comparison scale, not a hard discrete bound. Count same-tick, same-site, same-sign matches and shifted controls. A placement is an opportunity for transfer. Multiple opportunities can target the same patch.
2. Compare the entire signed response of each pair with [the nine-slot prediction of 124](../124-triples/PLAN.md#why-five-triples-suffice-for-a-particular-question), **before summing over positions**. Group left sites by the distance of their central bond to the nearest slot boundary in lattice indices, min((j+1) mod 128, (−j−1) mod 128). This quantity is invariant under both symmetries. The signed increment restricted to any one such class changes sign under reflection. Its contributions of order zero, one and two vanish by symmetry. Therefore every restricted inclusion-exclusion identity in 124 holds in each class separately. This does not imply equality to the actual full launches. Find the first tick of any mismatch, the first mismatch in the total increment, and how many ticks have matching totals despite different profiles. Predict at least one hidden mismatch among the four histories. Use every tick through 6,000. Include cumulative winding differences as a separate check.

Use `events.csv` for the zero brackets, `matches.csv` for transfers and controls, and `profiles.csv` for the signed increments and forecasts. Reconstruct the responses from the three studies' `patches.csv` files. All physical claims are conditional on the corresponding successful independent trajectory replays. A near coincidence, even within one millionth of a cell, does not by itself show that the other marks caused no change.
