# What if every update is imperfect?

Experimental · [Final-error model](UNITS.md) · [All corners](noise.py) · [Separate tests](schedule.py)

**At scale r=N, a safe error at every step is of order 1/N². A single error at the end can be of order 1/N.** This distinction matters for interpreting precision estimates.

Start at (0,1) and use N signed unit additions, each with the same shear gain k from [the fixed-scale model](UNITS.md). After each step t add arbitrary errors (eₜ,fₜ) of magnitude at most η in each active coordinate. Do not renormalize. The exact threshold for guaranteed nearest-integer recovery without ties is

    η < 1 / Σₜ k^(−t) (2r+2t+1),     t = 1,…,N.

## Reason

Write Sₜ for the signed sum through t. The final denominator divided by kᴺ is 1+Σ k^(−t) fₜ. The corresponding numerator after multiplying by r is

    S_N + Σ k^(−t) [r eₜ + (S_N−Sₜ) fₜ].

Subtract S_N times that denominator. What remains is Σ k^(−t)(r eₜ−Sₜ fₜ). Use |Sₜ|≤t and bound the denominator below by 1−ηΣ k^(−t). Requiring an error strictly below 1/2 gives the stated threshold. All plus signs with eₜ=η and fₜ=−η attain the tie.

At r=N the denominator of the threshold, divided by N², tends by Riemann sums to ∫₀¹(2+2x)exp(x/2) dx=4. With N=100 the computed threshold is about 0.0000248 per step. The test enumerates every instruction and error-box corner through six operations. The bound covers all intermediate errors in that box.

## A changing-scale control

Keep the initial state fixed. At step t split the denominator so that an auxiliary component receives the signed amplitude 1/√(2N), leaving d=√(1−t/(2N)). A rotation with sine equal to the requested sign divided by √(2N−t+1) performs the split. Rotate the old numerator and the new amplitude y, keeping (√(t−1)x+y)/√t. Then x=Sₜ/√(2Nt). The correct scale is √(t(2N−t)), which ends at N.

This leaves final d=1/√2. On the all-positive path the final numerator must equal d. Conservation of the starting unit norm therefore rules out a larger positive denominator on that path. The changing-scale control attains the limit for the zero start. It trades a fixed reader for a known schedule. It has a separate error model. Its exact-motion check covers all 1,022 sign words of lengths one through nine.
