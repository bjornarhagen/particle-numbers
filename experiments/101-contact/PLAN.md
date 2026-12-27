# 101 · Can a short memory predict when two waves first differ?

Two rings can have the same mark count, the same counts of pairs at every distance and the same [full-lap memory](../100-obstructions/) at every gain. We will predict the sign, time and size of an **early difference in the spatial mean of the imaginary field**. We use [72's nonlinear wave](../72-slips/PLAN.md) and the direct cubic term from [98](../98-mean/PLAN.md). This time each launch uses the raw binary slots. There is no harmonic selection or directional filter in the field. The sensor has a phase reference. A peak or a difference in a mean does not establish a zero, a phase slip or the final winding.

## Geometry known before the trajectories

Write Δ for the value in X minus that in Y. Slots are numbered from zero on a ring of n slots. Freeze all 92 pairs before any field runs in this study.

* Use all three sparse pairs and all 27 main pairs of [100](../100-obstructions/PLAN.md), with ordered factors p,q,ℓ from {3,5,7}. The main pair compares the specified unshifted periodic marks with those shifted by p. Every pair must agree on the complete-lap polynomial. In the sparse example at n = 27, X marks 0,1,6,10,12,19 and Y marks 0,6,7,12,16,25. Predict X will have the **lower** mean at positive velocity scale.
* Hold out a second family from the derivation. On n = 15 and 16 enumerate every six-mark pattern up to translation and reflection. Its representative is the lexicographically smallest sorted list of marked slots. Group by ordered pair counts and compare every unordered pair of different representatives in a group, X first in lexical order. These 62 pairs test both signs and cancellation. They need not tie on the full-lap curve. Several comparisons can share a mask. Treat the counts as descriptive.

The mask geometry and the following counts have been examined. The new field outcomes have not. We chose the second family after checking for difficult geometries. This is a test on held-out wave outcomes with no fitted constants.

## From a short memory to a clock

Use the [99 memory](../99-memory-ring/PLAN.md) with input b and unnormalized cubic sum P over all output slots.

    P_t(r) = Σ_i (Σ_{j=0}^{t−1} r^j b_{i−j})³
    T(j,s) = Σ_i b_i b_{i+j} b_{i+s}
    K_s = Σ_{j=1}^{s−1} ΔT(j,s)

Let w be the smallest s with any nonzero ΔT(j,s) for 0 < j < s. For all ticks up to w the polynomials tie. Repeated indices give only equal counts or pairs. At the next tick, a difference requires *both* ends of the window and one interior mark. Its six permutations give

    ΔP_{w+1}(r) = 6 Σ_{j=1}^{w−1} ΔT(j,w) r^(2w−j).

The exponents are distinct. Hence w+1 is the first differing polynomial. A single directed reading at a chosen r may still cancel. Keep its exact sign at r = 1/2 in each orientation, including zero. Reflection reverses the list of coefficients. The wave mean is unchanged by spatial reflection. Use the equal-weight limit r → 1 of the finite prefix to predict the wave. It gives

    K = K_w = ΔP_{w+1}(1)/6.

In the three sparse cases w = 6, K = 1. In the main cases w = 2p, K = p−1. The holdout has 50 positive K, five negative and seven zero. In six of these seven the directed half-retention signs disagree between orientations. Also record when the entire histogram of contiguous binary words first differs. Check that this occurs at length w+1 in **each** pair. Pair and triple agreement alone would not justify that equality for arbitrary masks.

## A prediction from the wave equation

Each slot has physical width D and constant initial velocity. Use the same phase reference and damping for all runs.

    u_tt + γ u_t = u_xx + (1−|u|²)u,    γ = .08
    u(0) = 1,    u_t(0) = i ε (b − mean(b))
    M = mean Im(u),    t₀ = (w−1)D/2,    t₁ = wD/2.

The wave speed is one. Up to t₀ a cone in the continuum reaches at most w slots with positive length. With matching word histograms, averaging any local response over the position inside the slot and over all starting slots must give equal means. The limiting endpoints have zero length. This argument uses the continuum domain of dependence. A finite stencil can send a small signal ahead of this front.

At fixed n,w,ε,γ rescale space and time by D. The initial speed in rescaled time is proportional to D. Write u = 1+X+iY. The free leading Y is half the integral of the initial speed over [x−t,x+t]. It is O(D). Damping first changes it by O(D²). The wave force carries a factor D² in rescaled time, so X starts at O(D⁴). The exact equation for the mean is

    M'' + γ M' = −mean(Y³) − mean((2X+X²)Y).

Consider t = t₀+z with 0 ≤ z ≤ D/2. In a cone touching the two end slots of a window of w+1 slots, let x be the displacement from the midpoint. The two end lengths are z−x and z+x for |x| ≤ z. Each interior slot contributes D. No wider triple can fit with positive length. Centering adds only lower moments, which agree. Thus for the leading free field

    Δmean(Y_free³) = (6 ε³ D K)/(8 n D) ∫_{−z}^z (z²−x²) dx = ε³ K z³/n.

The factor 6 counts permutations. Integrating twice predicts

    ΔM(t₀+z) = −ε³ K z⁵/(20n) + O(D⁶)
    ΔM(t₁)   ≈ −ε³ K D⁵/(640n).

The direct cubic term sets the sign. The radial response and further changes to the field can oppose it. As an additional quantitative control, retain damping to first order. Removing the first time derivative multiplies the free field by exp(−γt/2) and adds a term of order D² in the rescaled operator. The mean response kernel at delay v is v(1−γv/2+…). Weighting the source time s by (t₁−s)(s−t₀)³ gives mean s = t₁−D/6. The first correction therefore multiplies the end prediction by

    1 − γD(3w/4 − 1/6).

For **K = 0** the order D⁵ contribution cancels through t₁, as does this first damping correction. A smaller finite-D response can remain. Do not infer equality of the nonlinear means from K alone. Record the first differing word length after grouping each word with its reflection. The wave mean is even under reflection. If the grouped histograms also agree at length w+1, continuum equality extends through t₁ by the same cone argument. Probe later using the first r > w with K_r ≠ 0. Each earlier width s has two end weights depending only on its span and location. Every inner slot is still full whenever both ends overlap the cone. Its summed contribution is proportional to K_s, even after the end weights saturate. Hence all those terms still cancel. Equivalently,

    ΔP_{r+1}(1)/6 = Σ_{s=2}^r (r+1−s) K_s.

The same end prediction applies with r replacing w at time rD/2. Five of seven have such an r. For the remaining two, K_s vanishes through n−1. Test a second null at r = floor(n/2). These checks stop before any wrap around the full ring.

## Numerical challenges and decision rules

1. Use centered spatial and time differences as in 72, including its centered Taylor initialization. Sample at cell centers on Q = 16,32,64,128 **cells per slot**, with h = D/Q, step h/2 and sample offset h/2. Use D = 1/16,1/8,1/4,1/2,1 and ε = 1. Also try ε = 2 at D = 1/8,1/2,1. Repeat every setting at Q = 64 with step h/4. At Q = 64 and the usual step, repeat D = 1/16,1/8,1 with ε = 1 for each of three controls. Reflect both masks together, negate both velocities, or remove the nonlinear force. Keep the primary, all controls and all failures.
2. Read M at t₀, t₀+D/4 and t₁, and at rD/2 for the extra probes. The midpoint prediction is 1/32 of the end prediction. Sum the field with compensation. Independently propagate the two contributions to M with the time stencil driven by the measured mean forces. Their sum should match M to 10⁻¹⁰. This checks the sensor, not the prediction. Require maximum absolute half-step energy accounting error and absolute adjacent-layer charge below 10⁻⁷. Require reflected and conjugated readings to match the expected even and odd symmetries within 10⁻¹¹ and linear M to vanish within 10⁻¹¹.
3. Let S = |ε|³ D⁵/(640n), L = S max(1, |K|), using K_r on the later probes. The primary test uses D = 1/16, ε = 1. At Q = 128 require every end error including the later probes to be ≤ .10 L. For the first window require |ΔM(t₀)| ≤ .01 L and midpoint error ≤ .02 L. Require the end differences between Q = 64 and 128 and between the two time steps at Q = 64 each to be ≤ .05 L. Check the same bounds at D = 1/8 with the end tolerance relaxed to .20 L. Report errors and precursor sizes on every grid. Test whether the damping correction reduces the maximum scaled end error for nonzero predictions on the finest grid at both small widths. These are separate tests.
4. Score end signs using the same resolution for every predictor. A measured difference with magnitude ≤ S/4 is a tie. Require the finest two grids and the shorter step at Q = 64 to give the same sign or tie. Record disagreement as unresolved. Compare the K rule with always predicting a tie, always predicting the majority direction from geometry (K positive), and the directed half-retention sign in either orientation. Reverse the predicted sign for negative velocity. Count correct directions, opposite directions, unexpected ties, correctly predicted ties, missed differences and unresolved cases separately. The goal at each small width is every first and later sign or tie correct, including both families. Compare again with fixed absolute cutoffs 10⁻¹² and 10⁻¹⁰ in the difference. These are detector choices. Mesh agreement and the detector thresholds are empirical checks, not rigorous bounds.
5. Report the larger widths and changed strengths as attempts to break the early rule. Compare direct and radial contributions where the sign or magnitude fails. Do not select a new readout time or sign convention from these outcomes. An unsuccessful extrapolation is a limit on the prediction. The early test does not read an integer.
