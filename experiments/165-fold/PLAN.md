# 165 · Why do two opposite impulses appear fifteen ticks apart?

[142](../142-hidden/) found three successive changes on 127Y at ticks 1,840, 1,855 and 1,868. They were a gain and loss on bond 2,937 followed by a gain on bond 2,939. We suspect the first two are one short-lived pair. Can changing one pulse continuously bring them together? Will the evidence favor a smooth collision inside a cell or a crossing of a shared grid edge?

## Intervention

Use the exact **settings** of 142 for 27 slots. Keep marks at 0,1,9,16,17,19. In the velocity formula replace the bit at slot 1 by a real number q between 0 and 1.25. The mean and variance in the formula stay at their original values. Vary only slot 9 instead as a separate distant control near q=1.

Use binary64 arithmetic in this experiment. The reference events at q=1 have a separate exact verification in 142. Agreement of numerical implementations elsewhere is a check on the estimates. It cannot certify a new zero for the exact launch, a continuum singularity or the behavior of any other grid. No pilot on intermediate q values informed this plan.

Read the bilinear interpolant on bonds 2,890 through 3,009 in the steps ending at ticks 1,781 through 1,940. Report continuous time in units of one tick measured from launch, and position in units of one grid spacing measured from site zero. Within each cell take local time t and position x in [0,1]. Write the complex field as

    F(t,x) = A + tB + xC + txD.

A zero requires det(A+tB,C+tD)=0. Solve this quadratic in t and check x and the residual of F. Retain both roots if both are inside. The sign is that of det(F_t,F_x). Check the archived signs, ticks and sites at q=1. A disagreement invalidates the interpretation. Flag boundary ambiguities and singular derivatives. In a second implementation eliminate t instead.

## A prediction about timing

Differentiate the discrete update with respect to q at q=1. If the field variation is Z, the nonlinear force variation equals

    (1−|u|²)Z − 2 Re(conj(u) Z) u.

The current layer has zero variation and the older layer has exactly the derivative of the launch. Interpolate Z in each occupied cell. Solve

    F_t t′ + F_x x′ = −Z

as a real 2×2 system at the zero. Predict the three changes in position and time on lowering the gain by ε = 2⁻¹⁰, 2⁻¹⁶, 2⁻¹⁸. Match by nearest event of the same sign and report any duplicated use or missing event. Also use the original time and position as a zero-motion forecast.

For the first two events at ε = 2⁻¹⁸ predict the linear forecast improves on zero motion by at least a factor ten in Euclidean distance on the tick and site axes. Predict a decrease in forecast error by at least a factor four from ε = 2⁻¹⁶ to 2⁻¹⁸. Test the coarser change and the third event separately. For the slot 9 intervention predict measured motion less than one percent of the corresponding slot 1 motion at each ε. Do not interpret ratios of two quantities below 10⁻⁹ in grid units.

## Which pair disappears?

Sweep q=j/64 for j from 0 to 80. Search from one **downward**. Predict the first sampled departure from the original count of three is to one remaining gain. At a transition between one gain and two gains plus one loss, bisect the interval 28 times, keeping the two different counts at the ends. If an intervening count is different, log it and stop the refinement. If the first departure does not qualify, use the closest adjacent sampled one-versus-three bracket on either side of q=1 as a secondary test. Break ties toward lower q. If no such bracket exists, retain the failure.

Let q* be the midpoint of the final bracket. On the three-event side take q at distances 2⁻¹⁴, 2⁻¹⁶, 2⁻¹⁸, 2⁻²⁰, 2⁻²², 2⁻²⁴ and 2⁻²⁶ from q*. Also probe 2⁻²⁶ on the other side. Check counts again. Whenever the three events have the original signs, compare the loss with its nearer gain and call their Euclidean distance d. Predict this pair comprises **the first two in time** on the four smallest offsets. A closer later gain or a different ordering rejects this prediction. Inspect the ordering and separations across the sweep. Time rank alone cannot establish that no branch exchanges took place between samples.

Two competing local models explain how the zeros might disappear.

1. **Interior quadratic fold.** The same quadratic determinant supplies both roots in a shared cell. A discriminant crossing zero with nonzero slope suggests d proportional to √|q−q*|. The absolute Jacobian should tend to zero too.
2. **Grid edge.** Neighboring cells meet continuously but can have different first derivatives. A crossing of a shared edge can annihilate two zeros with d proportional to |q−q*| and both absolute Jacobians bounded away from zero.

Fix the coefficient of each model by the observed d at 2⁻²⁰ alone. Predict the distances at the last three offsets. Score the sum of absolute relative errors, reporting both models. A model wins the distance test only if its sum is less than half the other's and all three errors are below 20 percent.

Predict the interior interpretation wins. Require the last two offsets to have two roots in the same cell, and the larger absolute Jacobian at 2⁻²⁶ to be below .35 times its value at 2⁻²². A grid-edge interpretation instead requires edge-sharing distinct cells on the last two offsets and both the larger and smaller absolute Jacobians at 2⁻²⁶ to lie between .8 and 1.25 times their respective values at 2⁻²². Require the corresponding distance test too. Report the difference of the two **integer ticks** independently of the continuous separation. If both events occupy the same tick their net contribution there is zero even when they are distinct.

Challenge both solvers with the following exact controls at μ=2⁻⁸ and 2⁻¹⁶.

    One cell      (t−.5)−(x−.5) + i((t−.5)(x−.5)−μ)
    Two steps     x−.5 + i(|t−1|−μ),   0≤t≤2

The first has roots at t=x=.5±√μ. The second has x=.5 and t=1±μ. Require opposite signs and coordinates within 10⁻⁹ of the expected values. With negative μ both examples must be empty.

## Evidence

Save the sweep, individual signed events, tangent comparisons and distance fits. Recompute the tables and tests independently. Full replay uses a separate real-coordinate recurrence and the opposite elimination order. Require matching event counts, signs and positions within .001 grid units away from the narrow bisection interval. Inside the bisection report any numerical sensitivity and avoid claims about the final digits of a critical parameter. In particular a disagreement at a fitted offset withdraws the corresponding model comparison.
