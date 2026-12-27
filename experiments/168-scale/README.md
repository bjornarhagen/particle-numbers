# 168 · From sufficiently fine blocks to explicit widths

[160](../160-binary/) constructed three marked rings with different continuum windings but identical word histograms through width M+1. Its proof worked for sufficiently many blocks N without specifying a number. The [plan](PLAN.md) tests explicit sufficient counts. Neither a failed bound nor an unusually large sufficient count gives a lower limit on what works.

## Why ordinary velocity errors miss this case

Each of the N blocks has M slots. Occupied slots carry a steep quintic pulse. Making the blocks narrower does little to reduce the difference between the binary and smooth launch velocities in root mean square. The large difference oscillates quickly and nearly cancels under integration.

The first step is to track the wave produced by that rapidly oscillating part. Write P for a primitive of the initial velocity difference before the factor of i. The explicit fast component is

    Z(t,x) = i exp(−γt/2) (P(x+t)−P(x−t))/2.

Only the range of P matters. Cumulative rounding keeps the error in the total number of occupied blocks within one. The pulse shape adds a contribution only from a partial slot at either end of the integral. This gives a bound on |Z| of

    exp(−γt/2) G L (1+1/(2M))/(4N),

where L is the ring length and G is the raw velocity gain. The bound improves as either N or M grows. Increasing M at fixed N leaves a nonzero limiting bound.

## Why several error estimates help

We compare the binary solution with the sum of Z and a reference polynomial from [153](../153-odd/) or [156](../156-persist/). The remaining error e starts with zero position and velocity. Its size is measured by

    Y_m² = ‖e_t + γe/2‖² + ‖e_x‖² + m² ‖e‖².

The positive parameter m determines how much weight we give the displacement. A larger weight can suppress a term in the nonlinear growth estimate but it also changes the cost of a given displacement. The equation itself stays the same. We propagate 13 different weights. At each time boundary a bound with weight b gives a bound for weight m after multiplication by max(1,m/b). Each new weight can start from the best of the 13 transferred bounds.

The error estimate applies to every partial time step. Provided one weight keeps the field inside the allowed range, all the estimates remain valid throughout that step. The [secant proof](../166-secant/) bounds the force differences. We compare against the fixed choice m = 3/2 from 156.

## How much energy does the fast wave keep?

For 153 we only need the winding at time 3/2. For 156 the objective is permanence. The smooth solution is protected at time 13 but the binary field could still carry enough extra energy to undo the turn. We continue the same polynomial reference to time 20 and compare the energy of the binary wave u with that of the smooth solution U.

Write D for the difference in their energies and add a correction proportional to the field difference paired with the **sum** of the velocities,

    J = D + (γ/2) ⟨u−U,u_t+U_t⟩.

An exact cancellation gives

    J′ + γJ = −(γ/4) ∫ (|u|²−|U|²) |u−U|².

The right side is bounded by a constant times the cube of the maximum field discrepancy. Thus even the large initial energy difference decays with only a small correction. [Force.lean](Force.lean) checks the two algebraic identities in Lean 4.28 using Std. The integration by parts, interval bounds, stability estimates and winding implications remain mathematical arguments in the [plan](PLAN.md).

The allowed discrepancy from the reference is 1/1024 for each field in this second application. Their difference is at most 1/512 and their summed magnitudes are at most 12+2/1024, below 13. The symmetric mask uses the constant reference and comparison 1. Under those conditions the corrected energy estimate pushes the physical energy below .939 at time 20. The radial barrier then excludes every later zero.

## How wide is the identical memory?

The [coverage table](coverage.csv) gives the first multiple of 36 passing this particular estimate. Each finite row also works for every larger admissible N and every larger M. The smooth comparison in 153 only fixes the winding at time 3/2. In 156 the extended calculation adds a proof of permanence from time 20.

| Slots per block M | Sufficient blocks for 153 | Sufficient blocks for 156 |
|---:|---:|---:|
| 1 | 532,332 | 931,422,761,100 |
| 2 | 443,592 | 776,185,634,268 |
| 8 | 377,064 | 659,757,789,108 |
| Formal limit | 354,888 | 620,948,507,400 |

The formal limit is coded M=0 in the tables. It discards the partial-slot allowance and gives no guarantee for a finite M. Every finite sufficient size here exceeds 2,304, so the separate [160 measurement bound](../160-binary/PLAN.md#a-limited-readout-using-the-same-site-twice) also applies.

For a word of M+1 slots, the centers of its first and last slots are L/N apart. The slots together fill (1+1/M)L/N. At M=1 the two distances are approximately .00001180 and .00002361 for 153, and 2.698 × 10⁻¹¹ and 5.397 × 10⁻¹¹ for 156. The word length can grow without limit by raising M at fixed sufficient N. The guaranteed fraction of the ring is still very small.

## What limited the estimates?

Both M=1 forecasts passed. In every row the preceding multiple of 36 failed at the last reference step for the forward mask. By contrast every test at N=576 failed the bound in step one. These are failures of the error allowance. They give no lower bound on the number of blocks needed to see a turn.

In the [controls](controls.csv), fixing the mass at 3/2 increased the sufficient count at M=1 by a factor of about 99,734 in the shorter example and 19.6 in the longer one. Reverting to the old estimate of the initial primitive increased each count by about 24. This last factor follows from the ratio of the two primitive bounds at M=1. All six finite comparisons passed both planned tests.

The [112 additional steps](propagation.csv) continue the smooth reference, without storing a field on hundreds of billions of blocks. The [energy ledger](bounds.csv) gives E(20) below 3424253/3660250, less than .939. Neither the comparison nor the [earlier grid experiments](../160-binary/trials.csv) determine where the actual continuum threshold lies.

Run `python run.py 168` to regenerate the tables and `python experiments/168-scale/check.py --replay --details` to recompute the added trajectory and bounds. The replay reuses the earlier smooth certificates, which require their own checks in [153](../153-odd/) and [156](../156-persist/). The algebraic identities can be checked with `lean experiments/168-scale/Force.lean` under Lean 4.28 with Std.
