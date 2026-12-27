# 156 · Testing whether a two-harmonic turn can survive

**A purely imaginary launch from a constant field produces a permanent winding of −1.** The planned test certified this at time 13. The same certificate covers any smooth initial velocity perturbation of root mean square at most 2⁻³². Reversing the second sine reflects the launch and gives +1, preserving the velocity distribution and power at each frequency. Each sine alone has a reflection symmetry that forces zero winding whenever winding is defined.

In [153](../153-odd/) the question was whether a pure velocity could produce a turn by a given time. Here we ask for a turn that **cannot be undone by any later motion**. We change the period to 8π, the damping to 1/2 and start from

    u(0,x) = 1,
    u_t(0,x) = i (2 sin(x/4) + sin(x/2)).

We selected these parameters in a small grid screen. The [plan](PLAN.md) gives all pilot choices and the full continuum argument. The screen helped choose the initial data. It supplies no steps of the proof.

## Why change the period?

On a length 8π ring the uniform twist √(15/16) exp(−ix/4) has energy about .761. A curve through the origin costs over .939. This leaves a range of energies where a turn fits on the ring but a zero does not. The uniform twist shows that the range exists. We need a separate computation to establish whether the launch reaches it.

To prove the zero bound, let R be the maximum radius of a curve with a zero. If it reaches .95, integrate the cost of moving out from zero and back, as in [138](../138-refine/README.md#why-the-winding-can-survive-for-all-future-times). This already gives over .939. For smaller R, the potential has a positive minimum everywhere. Keep that contribution over the full ring and pair the remaining potential with the gradient cost on the two legs. The [radial calculation](PLAN.md#a-radial-barrier-on-the-shorter-ring) uses a bound on an integral of 1/(1−s²) by four rectangles. Their areas sum to less than 2.54. Its last polynomial inequality follows from

    (1−R²)² − (2/3−R+R³/3) = (1−R)²(3R²+5R+1)/3.

The total energy can only decrease. Therefore any checkpoint with energy below .939 protects the integer from then onward.

## How the computation tests the continuum

The reference w is a piecewise polynomial in time and a trigonometric polynomial in space, with all coefficients given by integers divided by S. Its field and time derivative join exactly at the step boundaries. In the full check we recalculate every coefficient of the residual of w in the continuum equation. This includes harmonics and time powers beyond the cutoff of w itself.

The longer time interval makes the error estimate critical. The [derivation](PLAN.md#an-error-norm-that-uses-the-damping) makes three changes from 153.

1. Measure the velocity error together with a quarter of the field error. Completing the square this way subtracts a quarter from the growth rate of the error norm Y.
2. Bound the squared magnitude of w on each step from the coefficients of |w|². This allows a lower as well as an upper bound on the squared radius. These control the derivative of the nonlinear force.
3. Sum the spatial coefficients of each residual power in quadrature and integrate the time power exactly. This gives less weight to high powers that are appreciable for only a small part of the step.

At every time the proof requires Y < 1/4096, so the pointwise error is below 5/4096. For each tested endpoint, subtract the summed magnitudes of all other Fourier coefficients from the magnitude at index −1. A margin above 5/4096 permits a straight deformation to one negative harmonic. This verifies the full turn without locating individual zero events. A separate computation in the joint velocity, gradient and potential norm bounds the physical energy. Passing both tests on the same step is essential.

## Reading the tables

* [attempts.csv](attempts.csv) records the two accuracy settings as needed and the initial velocity perturbations if an exact-data certificate is obtained. A numeric input j means root mean square error at most 2⁻ʲ. Y128 is the upper bound in units of 2⁻¹²⁸.
* [steps.csv](steps.csv) gives the actual reference. Integers are ordered first by increasing time degree, then by increasing spatial index from −K through K. Divide by S = 2^bits. Upper and lower refer to |w|² in units of 1/S². The integral numerator has denominator 16S³H times the least common multiple of 1 through 3p+1, with H the rate and p the degree.
* [targets.csv](targets.csv) gives J in units of 1/(16S⁴), its square root rounded up in units of 2⁻⁸⁰ and the negative harmonic margin in units of 1/S. The last two columns are separate pass flags.

## Planned result

The smaller trial failed the error estimate at step 61. The second used frequencies from −128 through +128, time degree 16, 16 steps per unit time and scale 2⁸⁰. The full independent replay verified every one of the 269 steps across the two attempts.

| Time | Energy upper bound, rounded up | Negative harmonic margin, rounded down | Both pass |
|---:|---:|---:|:---:|
| 8 | 1.34403 | −.18270 | No |
| 9 | 1.18282 | −.01878 | No |
| 10 | 1.08997 | .06405 | No |
| 11 | .99605 | .15580 | No |
| 12 | .94434 | .26764 | No |
| 13 | .89667 | .37016 | Yes |

At time 10 the negative mode already proves a turn. It takes three more integer checkpoints for the planned energy bound to protect it. The first two rows leave the winding open at those times.

For the exact launch the final bound on Y was below 2.55 × 10⁻¹⁴. With initial velocity errors of root mean square 2⁻¹⁶ or 2⁻²⁴ the estimates failed at steps 24 and 130 respectively. For all seven tested exponents from 32 through 80 the estimates passed, with final Y at most .00002360. A failed estimate says nothing about whether that perturbation can erase a turn.

## A tighter bound after seeing the result

The test above used the full 1/4096 allowance for Y at every endpoint. As a **retrospective calculation**, substitute a tighter verified bound in the very same inequality. The error ledger is nondecreasing, so each passing perturbation, including the exact launch, has Y < 1/40000 at time 12. At that step the saved numerator of the rounded square root is 329565829453971180047149. Therefore

    E(12) ≤ (88/7) (329565829453971180047149 / 2⁸⁰ + 6/40000)² < .935293.

The margin at 12 already passed. Thus the turn is protected from time 12 onward. This additional calculation changes neither the predeclared score nor the saved tables. It gives no earliest possible time for the turn.

Run `python run.py 156` from the repository root to reproduce the tables. Run `python experiments/156-persist/check.py --replay --details` to recompute all residuals, radii, joins, growth estimates and endpoint tests. Omitting `--replay` leaves the radius and residual bounds conditional on the table entries.
