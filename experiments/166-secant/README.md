# 166 · Checking a turn by a second calculation

[156](../156-persist/) argues that a two-harmonic kick creates a permanent turn. Two of the most consequential steps are its error growth estimate and the calculation of all nonlinear residual terms. We checked these steps in different ways.

## A bound using just two field values

The shifted force in that study is F(x) = (A−|x|²)x with A = 53/16. Let two field values x,y have squared radii between L and H. The claim is

    |F(x)−F(y)| ≤ B |x−y|,
    B = max(A−L, 3H−A).

One argument bounds a derivative throughout the connecting segment. Here we use only the endpoint values. Put a=x−y and b=x+y. Direct expansion gives

    2(F(x)−F(y)) = (2A−|x|²−|y|²) a − (a·b)b.

The component along b experiences a different multiplier from the perpendicular component. The extra term along b is why the coefficient of H can reach three. For example on a line, F(1) = 37/16 and F(2) = −22/16. The change in force has magnitude 59/16 for an input difference of one. Replacing 3H−A by H−A would give only 37/16 as the bound.

The [proof](PLAN.md#secants-of-the-force) handles both component directions together using Cauchy–Schwarz. [Secant.lean](Secant.lean) verifies the polynomial identities and the squared inequality over an ordered commutative ring. It also checks the scalar growth implication assuming the preceding local energy inequalities. The file passed Lean 4.28 with only Std. Its scope ends before the PDE integration, numerical trajectory, barrier and winding argument.

## Which parts of the trajectory were independently recomputed?

We used the reference integers from [156](../156-persist/). Both 156 programs combine several coefficients into a large integer for fast multiplication. Here we multiply individual coefficients directly. One calculation forms |w|² and then multiplies by w. The other forms w² and then multiplies by the conjugate. The input coefficients are shared. The two products do not call any code from 156.

We inspect the first, quarter, middle, three-quarter and final steps of each attempted reference, rounding step numbers upward. At those steps we reconstruct every power of time and spatial harmonic of the residual, test rounding and check the bounds on the field radius. We check the initial data, field and velocity joins, and error updates on **every** step. Between the selected steps this audit relies on the stored residuals. The original complete replay in 156 remains necessary.

For the negative control we increase the coefficient at spatial index zero and time degree two by one integer unit. This leaves the initial field and velocity unchanged. Only the acceleration contributes that change at degree zero, so it must break the rounding inequality there. In separate controls we remove residual terms exceeding the reference degree or spatial range to measure how much those omissions would underestimate the residual.

For each energy checkpoint the [driver](secant.py) converts the endpoint to real cosine and imaginary sine coefficients. Multiplication of these trigonometric functions and integration give the potential energy. The [checker](check.py) instead multiplies the endpoint Laurent polynomials.

## What survived the checks?

The full secant inequality passed all [6,561 ordered pairs](inequalities.csv). The weaker bound that ignores radial stretching failed on 1,592.

All [ten checked steps](slabs.csv) matched the recorded residual integral and radius bounds. Every original coefficient passed the rounding test. Every one-unit mutation failed it. Cutting off the higher time powers decreased the residual estimate on all ten steps. Cutting the spatial frequencies decreased it on eight.

The two exceptions were the first steps. At launch the displacement is constant and the velocity uses only the first two harmonics. On the first step the coefficient of time degree j has spatial indices of magnitude at most 2 floor((j+1)/2). This holds initially. In the recurrence the cubic uses three time degrees adding to j−2. The sum of their three bounds is even and at most (j−2)+3, so the bound holds at j too. Thus the degree-10 and degree-16 references have cubic products reaching at most indices 30 and 48 respectively, inside their cutoffs 32 and 128.

All [six endpoint calculations](endpoints.csv) agreed, including the rounding of the square root. The negative harmonic first passed at the tested time 10, and both planned tests passed together at 13. The study found no defect in these parts of the proof.

Run `python run.py 166` to regenerate the evidence and `python experiments/166-secant/check.py --replay --details` to recompute the selected products. Omitting `--replay` uses the recorded products. With Lean 4.28 and Std, run `lean experiments/166-secant/Secant.lean` to verify the algebraic part.
