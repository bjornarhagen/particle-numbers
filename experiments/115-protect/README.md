# 115 · A checkpoint can protect all future turns

**Two consecutive layers can suffice to prove the final winding of the discrete wave.** The [proof and test plan](PLAN.md) use one upper bound on the energy of these layers, the winding and a lower bound on the distance of every current edge from zero. If the test passes, the exact update of [72](../72-slips/) can never change that integer. This includes straight interpolation between successive layers. A failed test is inconclusive.

All **56 new trajectories** supplied a verified checkpoint by time 110. The median delay from the last observed winding change to a passing checkpoint was 57.34 time units. This test gives certainty well after the last change. It leaves open how to predict the selected winding from the initial marks.

**Four of 28 inputs gave different protected integers on two grids.** Certainty about the future of one discrete state does not imply that refining the mesh gives the same result.

## New trajectories and delayed controls

At each of two new settings we used the fourteen aligned masks of [111](../111-subsets/) and two grids. We tested every five time units and replayed the first passing time to recover the full pair of layers. The first test time depends on this sampling interval and the chosen sufficient bounds.

| Setting | Runs | First passing times | Median delay from last change | Nonzero winding | Grid disagreements |
| --- | ---: | ---: | ---: | ---: | ---: |
| Even pulse, width 8, strength 2.235, damping .061 | 28 | 105–110 | 65.15 | 18 | 4 / 14 |
| Septic pulse, width 6, strength 1.925, damping .079 | 28 | 75–80 | 48.09 | 12 | 0 / 14 |

All 56 passed by 180, exceeding both targets in the plan. The midpoint rule passed five units earlier than the direct rule in 23 cases. They first passed together in 33. Both rules passed on all 56 by time 115. Only the first passing checkpoint on each trajectory has its complete layers in the evidence.

The delay after the final observed change ranged from 40.75 to 72.025. All 56 had earlier winding changes. Of these, 26 returned to zero and 30 ended at a nonzero winding. The respective median delays were 50.99 and 61.04. Run 0 had an event with zero net change after its last winding change. No run had an event after its verified checkpoint in the floating-point continuation through 320.

For example, the even pulse on marks 0,2,6,8,17,24 gave two answers. [Run 12](trials.csv) on h = .125 gave zero. Run 13 on h = .0625 gave −1. Both boxes passed at 105. On the finer grid the midpoint energy bound was below .838 and its corrected barrier above .888. The direct test still failed there. The other disagreements occurred on masks 8, 10 and 12 at the same setting. Changes in resolution can affect the trajectory before it enters the protected region.

We also used the delayed-change controls from [92](../92-saddle/). These were excluded from the 56 new cases.

| Old run | Last change | First midpoint pass | First direct pass | Protected winding |
| ---: | ---: | ---: | ---: | ---: |
| 1133 | 20.7125 | 225 | 250 | −3 |
| 1134 | 96.15 | 190 | 205 | −2 |

The screen never claimed protection before either late change. For all 58 runs the repeated prefix agreed exactly with the original readings. All event, angle, charge and energy checks passed. The least verified chord bound exceeded .899. The largest rounding allowance on the half-step energy was below 6.18 × 10⁻⁹. Energy accounting errors stayed below 1.21 × 10⁻¹⁰ and the maximum absolute charge differed from its expected initial value by less than 1.38 × 10⁻¹¹.

## Archived checks

These are retrospective tests. Preliminary calculations informed the choice of bounds.

| Inputs | Number | Energy induction | Direct protection | Midpoint protection |
| --- | ---: | ---: | ---: | ---: |
| 72, exact decimal restarts | 78 | 78 | 77 | 78 |
| 103, h = .125, d = .1 | 1,248 | 651 | 651 | 651 |
| 103, h = .0625, d = .05 | 3,744 | 3,168 | 2,991 | 3,168 |
| 103, h = .03125, d = .025 | 1,248 | 1,244 | 1,069 | 1,242 |
| 103, h = .0625, d = .025 | 1,248 | 1,248 | 1,236 | 1,248 |

For 72 we treated the saved displacement and centered velocity as exact decimals and reconstructed the preceding layer. Run 76 illustrates the gain from the midpoint method. The direct bound was 2.525 against a threshold of 2.498. The midpoint bound was 2.072 against a corrected threshold of 2.407. The latter proves that the five negative turns persist.

For [103](../103-neighborhoods/) we only have summaries. The result is **conditional** on the reported winding, on the true energy being no higher than the reported value plus 10⁻⁶ and on the true final minimum chord being no lower than the late minimum minus 10⁻⁶. Under these assumptions 6,309 of 7,488 passed. Of the 1,179 failures, 1,177 failed the energy induction. The other two were eight-turn runs 3752 and 3753. Their midpoint estimates were below the original barrier but exceeded it after the correction for moving from midpoints to actual layers. No inference of a future slip follows from these failures.

## Why this is possible

The field on a spatial ring traces a closed polygon in the complex plane. Its winding is the signed number of turns around zero. A turn can change only if the polygon crosses zero. [106](../106-barriers/) put a lower bound on the energy needed to reach that crossing from a ring with a given winding and sufficiently large initial radius.

Applying that idea to the numerical update poses an extra problem. Its half-step energy H can rise. Damping removes energy in proportion to the square of the velocity measured **across** two steps. The numerical correction depends on the two **individual** steps. Large alternating velocities can have a tiny average.

The [two-step estimate](PLAN.md#why-the-small-energy-defects-cannot-add-up-indefinitely) limits such cancellation. Subtract successive wave updates. Below a bound on the step size and field amplitude, the resulting operator has a strictly positive lower bound λ. Hence the sum of squared individual velocities in any interior interval is at most 16/λ² times the corresponding sum of squared averages, including the two boundary averages. Enough damping then pays for all interior corrections together. The two end corrections cost a fixed factor. Induction closes the bound for **every** later step, even though an individual step can raise H.

We compare two ways to carry this bound to the polygon.

* The direct test covers every straight time segment at once. It can overestimate energy by allowing all the velocity error to act on the spatial gradient.
* The midpoint test first joins the polygons halfway between successive layers. These polygons already appear in H. Keeping their distance from zero above half the largest possible step keeps the actual layers and all intermediate polygons clear of zero.

Both tests require an initial radius condition. A loop that already fits close to zero might lose a turn at little additional cost. Both also require restrictions on the time step. Set the spatial and temporal steps equal on an even grid. The [eight-site control](controls.csv) has real coordinate 3/5 everywhere and imaginary coordinate alternating between ±4/5 in space and time. It solves the update exactly, passes through a persistent two-cycle and has H = 0. The kinetic term cancels the gradient term. The centered velocity is zero, so positive damping does nothing. The initial coercivity check rejects this example.

## What the proof covers

The conclusion applies to the **exact discrete recurrence** from the tested layers and exact decimal parameter values. The checker for the new runs reads the two layers rounded to multiples of 2⁻⁴⁰. It bounds energy and the minimum chord on every point of the corresponding rounding box. Thus the conclusion covers arbitrary independent rounding errors within that box, including the original stored numerical layers. It leaves open whether solving the exact recurrence from the original launch would reach this box. Further floating-point steps and the continuum limit require their own checks.

The small [Lean proof](Protection.lean) checks a specific part of the argument. Assuming the local energy identity, velocity estimate, endpoint bounds and coefficient inequalities, it proves the bound at every future index, the cumulative dissipation bound and descent of an adjusted energy. Its coefficient `c` means 2d²SD/λ². The plan uses c for the step ratio d/h. Lean does not derive those inputs from the spatial stencil or verify the geometric, computational or rounding arguments.

## Reproduction

Run `python run.py 115` from the project root. Run `python -B experiments/115-protect/check.py --details` to audit the saved evidence. Run `lean experiments/115-protect/Protection.lean` with Lean 4.28 to check the scalar induction. The formalization imports only Std.

[trials.csv](trials.csv) records the chosen checkpoint, the last change and last event in **ticks**, the first passing times in physical time units and the two diagonal event histories. [checkpoints.csv](checkpoints.csv) contains every five-unit test. [states.csv](states.csv) contains the signed integer coordinates at the chosen times. [legacy.csv](legacy.csv) retains every archived test. Displayed real-valued columns are rounded. The checker reconstructs the decisions using exact integer, decimal and rational arithmetic with directed square-root bounds.
