# 183 · The only crossing in a permanent turn

**The field vanishes exactly once, at x=0 and time between 4.8707084490 and 4.8707084492.** Its winding changes from zero to −1. This is a continuum result for the exact [156](../156-persist/) sine launch. The zero has negative orientation. The field has no winding at the crossing itself.

[156](../156-persist/) established a turn at a later checkpoint and excluded all zeros after time 13. A short exploratory sampling of its saved approximation suggested this location and time. The [plan](PLAN.md) gives the pilot details. The proof uses the verified trajectory in a different way to handle every time and position.

## Why x=0?

Reflection x↦−x conjugates the field. This keeps the two axes at x=0 and x=4π real. Away from an axis, a zero would have to occur in a reflected pair. Both axial arrows start at rest, but their immediate neighbors move differently.

| Axis | Initial velocity divided by i at a small signed offset y | Real part at early times |
|---|---|---|
| 0 | y + O(y³) | 1 − t⁶/180 + O(t⁷) |
| 4π | −y³/64 + O(y⁵) | 1 − t¹⁰/3,686,400 + O(t¹¹) |

A free wave first carries the imaginary motion in from the neighbors. Its square supplies the leading real forcing through the cubic term. The [Taylor coefficients](mechanism.csv) agree with this calculation through the orders shown. Dropping the cubic removes the entire real displacement relative to its zero-velocity control. Reflecting the launch by x↦4π−x exchanges the axes and reverses the turn. This differs from the x↦−x symmetry above.

## What causes the change at the crossing?

On the first axis the wave moves left at speed between .377 and .378. The spatial tangent points upward, with imaginary derivative between .120 and .121. The [derivative bounds](nodes.csv) put the determinant of these two vectors between −.045351 and −.045350. Thus the crossing is transverse and lowers the winding by one. The second axis still has radius above .93.

At zero the local force (1−|u|²)u vanishes. In the real acceleration the spatial curvature contributes about −.544 and the damping contributes about +.189. The net acceleration is about −.355. The pull from the neighbors dominates the drag at this instant. The nonlinear force has already affected the field before the crossing.

## How did we check the whole wave?

We used the same 208 time polynomials and the full residual estimates of 156. Integrating along characteristic lines extends those estimates to bounds for the first time and space derivatives and the second space derivative. The [error ledger](bounds.csv) gives uniform errors below 1.3 × 10⁻¹³ in the field, 10⁻¹⁰ in either first derivative and 2 × 10⁻⁷ in the second spatial derivative.

On one strip in step 78, the imaginary part increases strictly across the axis. Its only zero there lies on the axis itself. The real component strictly decreases along that axis and crosses zero within the claimed bracket.

For the remaining space and time we used two coordinate charts on 0≤x/4≤π, with reflection covering the other half of the ring. The reference value at each box center can then be evaluated with integers. The calculation bounds how far that value can move throughout the box. Of 4,985 [tested boxes](boxes.csv), subdivision produced 2,704 terminal boxes. Every terminal box excluded zero with a margin above 7.59 × 10⁻⁶. No box was unresolved.

## Trying to break the explanation

After the planned tests we asked whether the different orders at the two velocity zeros decide the result. Both implications fail.

* Multiplying the entire velocity by 1/10 keeps the linear and cubic zeros. The initial energy falls from 10π to π/10. The zero barrier in 156 rules out a slip at any time.
* Adding i 2⁻³² sin(x/4) makes both velocity zeros simple. Indeed the new profile divided by i factors as sin(x/4)[2+2⁻³²+2 cos(x/4)]. Its perturbation has root mean square below 2⁻³², so the protected −1 winding in 156 still applies. At least one slip is necessary. The exact time and count proved above apply only to the unperturbed example.

## Verification

First verify the full [156 certificate](../156-persist/README.md#reading-the-tables). Run `python run.py 183` and `python experiments/183-slips/check.py --replay --details`. The latter independently reconstructs every center and partition. Without `--replay` the exclusions are conditional on the box summaries.

The first independent audit used B/4 in place of 5B/4 when recovering the velocity error from the damped derivative estimate. The field bound is 5B. Correcting that factor made the check agree with the original computed bound. The full replay passed without any change to the generated tables or acceptance limits.
