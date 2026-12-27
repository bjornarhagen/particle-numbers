# 278 · Tilting the first measurement cannot rescue two settings

A pure d orbital gives the same pair of angular probability lists as another with a different winding magnitude on a chosen great circle. **The second axis can be chosen after seeing the first list.** This result covers every first axis strictly between parallel and perpendicular to the target normal. [273](../273-twoaxes/) treats parallel and [279](../279-perpendicular/) treats perpendicular.

For example, start at 45° to the target normal. The first probabilities for m=+2,+1,0,−1,−2 are proportional to

    (1,1,ε²,ε²,ε²).

For all sufficiently small positive ε and any second direction, two states have these first probabilities, the same second probabilities, and target windings +2 and 0. Both avoid zero on the target. The pair can depend on the direction. More generally replace the second 1 by cot² β for a starting angle β. The proof gives no explicit ε ceiling or distance from a node.

## Why weak components matter

With only the two largest components the field factors into two linear terms. On the circle one always makes a positive turn. The other can turn either way, according to a single relative phase φ. The change occurs at φ=±120°. Adding three weak components moves both transition points by amounts depending on three more phases.

A second direction outside the plane of the first and target normals has a reflection ambiguity. Inside the plane the [proof](PLAN.md) measures the oriented volume of the readings reached on the two-turn side of the transition. All oriented volumes cancel when both sides are included, because the phases are periodic. A nonzero contribution from one side forces shared readings with the other.

Each of two tests squares a different linear combination of the readings to weight that volume. Either can lose its leading signal at a special tilt. At 45° starting angle the two leading coefficients, in the units of the plan, include these pairs.

| Cotangent of second tilt from first axis | First test | Second test |
|---|---:|---:|
| 0 | √6 | √6−5/2 |
| 2/3 | 0 | −5/2 |
| 2/3−5√6/18 | 5/2 | 0 |

Their difference is always 2+1/(2 cot² β), strictly positive. The common signal scale includes ε⁶.

A separate test is essential for the uniform argument when the second direction approaches the first. The two linear combinations above divide by entries that vanish in that limit. Cumulative differences of the probabilities instead tend, after rescaling, to products between neighboring components. The leading oriented volume in these coordinates stays nonzero at the limit. Repeating the first axis itself gives no new information.

## Checks

All 35 pairs of coefficients and 18 controls passed. Each individual test had its predicted zero at all five starting ratios. In [planes.csv](planes.csv) the notation `a;b` denotes a+b√6 and l is the signed cotangent of the second tilt. [controls.csv](controls.csv) includes the spin rotation, target and individual zero checks.

Run `python -B check.py --details` here. The driver uses oriented area from pairs of linear columns. The checker expands the cubic primitive on the two moving boundaries and integrates the leading term by four equally spaced angles per weak phase. This is exact here. A fourth power in one angle leaves a lone derivative in another angle, whose average is zero. Lower powers integrate exactly on that grid. The arithmetic checks support the formulas. The smooth expansions, uniform small-amplitude argument and overlap of the two regions require the proof.
