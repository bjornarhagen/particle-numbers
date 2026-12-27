# 158 · Phase at fixed power

Use the exact [153](../153-odd/) continuum wave on the ring of length 2π, with γ=.061, initial position 1 and pure imaginary velocity i v. At time T=3/2 ask whether a relative phase between two harmonics can change the **magnitude** of the winding. Vary one parameter while fixing the power at every spatial frequency.

    v(x) = 5 sin x + 2 sin(2x+φ)
         = 5 sin x + 2c sin 2x + 2s cos 2x,
    λ = tan(φ/2),   c = (1−λ²)/(1+λ²),   s = 2λ/(1+λ²).

Study λ in [0,1]. Reflections determine the other quadrants. These are harmonics of a spatial profile. The measured quantity concerns the wave equation of this project. No acoustical material or atom is being simulated.

## What is held fixed?

For every lag y, orthogonality of the two harmonics gives the same average

    mean v(x)v(x+y) = 25 cos y/2 + 2 cos(2y).

In particular the initial energy, each individual frequency power and the vanishing mean of v are fixed. A third-order quantity does change. Averaging the cube of the spatial derivative leaves the term with two first harmonics and one second harmonic,

    mean (v_x)³ = 75c.

This is a three-frequency product. With v(x)=Σ aⱼ exp(ijx), the coefficients are a₁=−5i/2 and a₂=s−ic. The product a₁² conj(a₂)=−25(s+ic)/4 is invariant under translation. Its imaginary part times −12 gives the displayed derivative moment.

Reflection x ↦ π−x changes c to −c, preserving s and negating the winding. In particular at λ=1 the launch has a reflection symmetry, forcing zero turns whenever the resulting curve avoids the origin. Negating s instead gives v(x) ↦ −v(−x), so the resulting field is conjugated and reflected. This preserves winding. Both facts follow by uniqueness of the wave.

## Predictions and rejection tests

1. At λ=0 recover winding −1 of the [153 selected case](../153-odd/PLAN.md). At λ=1 predict a nonzero terminal curve, hence winding 0. Both endpoints must pass an independent error and coverage check before claiming a split. This is an absolute difference at the same autocorrelation. We do not predict equal velocity histograms.
2. Test the simple rule W=−sign(c). Predict failure already near λ=1, because terminal nonvanishing is stable under small changes to the launch. Include an explicit rational direction near 1, chosen using the endpoint velocity error budget.
3. Start with λ=0,1. If both terminal windings are certified and different, bisect six times with exact rational midpoints. After each successful check keep the left half if its endpoint windings differ, the right half otherwise. A failed certificate or inconclusive midpoint stops the search, preserving the last certified bracket. Predict a bracket of width 1/64 containing at least one phase with a terminal zero. This does not assume a monotonic transition, a unique singular phase or a simple crossing. Predict all certified windings on [0,1] belong to {−1,0}. One other winding rejects that additional prediction.

For existence of a zero inside any bracket, the solution at T depends continuously on the velocity as a curve in x. Indeed the conserved or dissipated total energy, with normalized spatial measure, starts at 29/4 for every phase. Thus the root mean square of the spatial derivative is at most √(29/2) and some point has modulus below 3 by the potential term. Integrating the spatial derivative from that point gives a common bound of 28. The [153 error estimate](../153-odd/PLAN.md#error-bound-through-the-final-time) then applies to the difference of any two such solutions with vanishing residual and finite Jacobian bound. Therefore varying λ continuously gives a homotopy. If no field at the terminal time had a zero on this path, the two endpoint windings would be equal.

## Exact references

For λ=a/q in reduced terms use the integer scale S=2^b(a²+q²) and allow Gaussian integer coefficients instead of only real integers in [153's proof](../153-odd/PLAN.md). In the first slab set

    a[0,0]=S,   a[1,±1]=±5S/(2H),   a[1,±2]=(±c+i s)S/H.

All other initial position and velocity coefficients vanish. Form the nonlinear product from two copies of the full polynomial and the complex conjugate with spatial mode indices reversed. For residual cancellation round each component independently, ties up. Store all later join values exactly. Bound each coefficient modulus by the least integer whose square covers the sum of the squared components.

Use the [153 growth test](../153-odd/PLAN.md#error-bound-through-the-final-time), including the RMS velocity perturbation ladder. The difference between two velocities in this phase family has normalized L² norm

    2√2 |λ−μ| / √((1+λ²)(1+μ²)).

Thus a certified perturbation radius 2⁻ᵏ at λ=1 also covers λ=1−2^(−k−2). Report the smallest passing k in 8,12,16,20,24,32,48,64 and test that rational neighbor against the derivative-moment rule.

For the degree p expansion through spatial mode K, keep the entire integer residual R through degree 3p and mode 3K in both directions. Improve the error estimate near a possible zero by using the [156 integral bound](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping). With normalized spatial L², Parseval for each power of the local time τ=H(t−t_start) and the triangle inequality give

    ∫ over one step ‖r(t)‖ dt ≤ I
       = Σ_{j=0}^{3p} ceil(√Σ_{m=−3K}^{3K} |R[j,m]|²)/(1000 S³ H (j+1)).

As in 153, let M = 1/32 + Σ ceil(|a[j,m]|)/S over the step and B = ceil(max(17,3M²−17)). The bound on the Jacobian of f+16I gives Y′ ≤ (B/8)Y + ‖r‖ for Y² = ‖e_t‖² + ‖e_x‖² + 16‖e‖², e the true solution minus the reference. Use

    Y_next = (Y_start + I)/(1−B/(8H))

rounded up to multiples of 2⁻¹²⁸, requiring a positive denominator and 3Y_next/2 < 1/32. This covers every partial step and closes the assumption on pointwise errors. At the terminal time retain the actual bound 3Y_next/2 for pointwise error.

## A finer terminal test

Use the rational [153 sample points](../153-odd/PLAN.md#winding-with-gaps-between-samples-covered) at angles 2 atan(j/P) within each quadrant, 0 ≤ j < P. The angular step is at most 2/P. Evaluate the terminal trigonometric reference at each point exactly and round its two components to nearest multiples of 2⁻⁸⁰, ties up. Denote the terminal Gaussian integer coefficients by b_m before dividing by S. Then D₂ = Σ m² ceil(|b_m|)/S bounds the modulus of the second spatial derivative.

Linear interpolation across an arc of length h has error at most h² D₂/8. Indeed at normalized position u, expand both endpoint values about that position. The linear terms cancel and the weighted remainders are bounded by h²u(1−u)D₂/2. Thus the actual terminal curve and the rounded reference polygon differ pointwise by at most

    3Y_next/2 + D₂/(2P²) + 2⁻⁸⁰.

Require every polygon chord to stay strictly farther from zero than this bound. The straight homotopy then avoids zero. Compute the winding of the polygon by integer ray crossing. Check the same chord and winding tests using independent calculations. Use the same P and reference for every velocity perturbation test.

## Attempts and saved evidence

At each λ try (K,p,H,b) in the order (32,12,32,64), (64,14,32,72), (96,16,64,80), (144,18,64,88). Upon a successful energy estimate try P=256,512,1024,2048 in order before increasing K. Stop at the first complete certificate. Retain all failed decisions. Keep step error bounds and terminal coefficients. A fast check may depend on the stored step summaries. A full replay must independently regenerate every coefficient and join, the complete residual, the error tests and the terminal polygon. There is no claim of permanence or of a result for other parameter settings.
