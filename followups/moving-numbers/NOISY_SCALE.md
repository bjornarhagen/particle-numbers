# A stable scale can still carry an unstable number

Experimental · [Correction bound](BEST_CORRECTION.md) · [Noise budget](noisy_scale.py) · [Value control](scale_faults.py)

**A quadratic update can keep the scale between 1/2 and 1 indefinitely with fresh additive errors of up to 7/82 at each corrected output, when the raw scales are exact.** A small earlier error in the represented number can still grow on every subsequent gate.

## Model the error locations

Suppose both input scales lie in [d,1], with 0<d<1. The raw product z is perturbed by at most ρ<d². Write a=d²−ρ, b=1+ρ. Permit a further error of at most ε at the corrected output scale. Require every possible value in both error intervals to be safe. There is no additional coefficient or arithmetic rounding inside the correction.

The best quadratic with zero constant, output capped at one and input in [a,b] has lower bound L=4ab/(a+b)². This follows by rescaling the [one-layer result](BEST_CORRECTION.md) to that interval. Before the last disturbance we need an upper bound 1−ε and lower bound d+ε. Therefore the exact feasibility condition is

    ε ≤ (L−d)/(1+L).

A negative right side means failure even without the last error. To attain the bound put c=2/(a+b) and multiply both raw channels by (1−ε)c(2−cz′) where z′ is the perturbed denominator. The statement is about a quadratic in z′ that rescales both channels by one common factor. It does not require a guarantee over arbitrary circuits that can inspect the operands again.

At d=1/2 the exact budgets for ρ equal to 0, 1/40 and 1/20 are respectively 7/82, 113/1988 and 47/1922. The tests reach both endpoints. The invariant interval proof is inductive. Scale safety does not depend on the number of operations as long as every local error remains inside its own budget.

## What cannot be corrected this way?

Suppose the raw numerator for a value x is xz. Allow error up to ρ on each raw component and ε on each final component. Given actual common gain g>0 and final scale at least d, subtract x times the final denominator from the final numerator. The local ratio error is bounded by

    (1+|x|)(gρ+ε)/d.

This compares against the operation on the actual incoming values. It does not include errors already present in those values. The check covers 304 local corners. The next control starts at 1−1/1024 instead of one and then uses exact arithmetic. After eight squarings the difference is about 0.2213 regardless of positive common scale corrections. The true answer and every computed value stay within [0,1]. A working scale monitor would miss this error completely.

The constant 7/82 belongs to the chosen operating interval, the polynomial degree and the location of the error. It is a deterministic budget. No apparatus noise was measured.
