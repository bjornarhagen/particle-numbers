# 153 · Can a purely imaginary launch make a turn in the continuum?

The permanent example in [147](../147-continuum/) allowed a real velocity component. [151](../151-axis/) predicts a no-go regime at strong damping. Here keep γ = .061 from [133](../133-mesh/), change the ring length to 2π and use two sine waves. The objective is to certify **one finite-time nonzero winding for the continuum equation from an exactly specified pure launch**, including an open set of perturbations.

## Exploratory selection

We selected the example with a short binary64 pilot. With u(0) = 1 and u_t(0) = i(A sin(kx)+B sin(2kx)), the pilot took one period on 128 sites at step .02 through time 6. It used k = 1,1/2,1/4, γ = .061,.5,1.5 and ten (A,B) choices (2,1), (3,1), (3,2), (4,1), (4,2), (5,2), (5,3), (6,1), (8,3), (10,4). In 62 of 90 cases a .1-spaced reading had opposite real signs at the reflection axes and a minimum sampled radius over .09. The axes are real because u(−x) = conj(u(x)). This was a screen on a finite grid, without any proof.

For k = 1, γ = .061, A = 5, B = 2 at T = 3/2 the pilot gave winding −1 and minimum sampled radius about .2355. Test that same sign **without relying on any pilot trajectory values**. This is a selected case, not an independent frequency estimate or a prediction of how often turns occur. The continuum proof and accuracy budget below precede the new computation.

## A reference curve for every time

The exact equation is

    u_tt + γ u_t = u_xx + f(u),   f(u) = (1−|u|²)u.

Use the [138 smooth continuation argument](../138-refine/README.md#smoothness-and-the-reach-of-the-pulses), replacing the length by 2π. The reference w is trigonometric in space and polynomial in time. Split time into H equal steps per unit. In each step put s = H(t−t_start), so 0 ≤ s ≤ 1. Use

    w(s,x) = Σ_{j=0}^p Σ_{m=−K}^K a[j,m] s^j exp(imx) / S,    S = 2^b.

All coefficients are signed integers. The real coefficients reflect the conjugate symmetry. Start with a[0,0] = S, a[1,±1] = ±5S/(2H), a[1,±2] = ±S/H and no other constant or first-degree terms. At subsequent step boundaries set the new a[0,m] to the sum over j and the new a[1,m] to the sum weighted by j. Thus w and w_t are continuous without rounding at any join.

Let C be the polynomial coefficients of the cube with one conjugate, computed from a twice and the spatially reversed a once. There is no frequency wrap. In units of 1/(1000 S³), the continuum residual w_tt+γw_t−w_xx−f(w) has coefficients

    R[j,m] = 1000 C[j,m] + S² [
         1000 H²(j+2)(j+1) a[j+2,m]
         + 61 H(j+1) a[j+1,m]
         + 1000(m²−1) a[j,m] ].

Take all absent coefficients as zero. Compute each a[j+2,m] for |m| ≤ K by rounding the value that would cancel its R[j,m] to nearest integer, ties up. Only coefficients through j enter C[j,m]. **Retain** the residual terms even beyond the truncation in time or space, up to 3p,3K. A bound for its pointwise norm is

    δ = Σ |R[j,m]| / (1000 S³).

This calculation uses exact integers. Do not approximate the cube by point samples. A verification can replace the coefficient construction by direct convolution of the saved integers provided it checks the joins, initial values and the complete residual.

## Error bound through the final time

Use spatial L² with average over the period. For e = u−w let

    Y² = ‖e_t‖² + ‖e_x‖² + 16 ‖e‖².

By integrating the derivative of |e|² from a point of at most average squared modulus, we have ‖e‖∞² ≤ ‖e‖² + 4π‖e‖‖e_x‖ ≤ (1/16+π/2)Y². Use ‖e‖∞ ≤ 3Y/2. In each step bound the amplitude of w by M₀ = Σ |a[j,m]|/S. Let

    M = M₀ + 1/32,    B = max(17, 3M²−17).

On that disk B bounds the real Jacobian norm of f+16I, by the radial and tangential eigenvalues. While ‖e‖∞ ≤ 1/32 we obtain

    (Y²)′/2 ≤ B ‖e_t‖ ‖e‖ + δ ‖e_t‖ ≤ (B/8)Y² + δY.

This follows from the error equation with nonpositive damping work. It gives Y′ ≤ B Y/8 + δ, using √(Y²+ε²) and then ε ↓ 0 at zeros. Bound B by rounding up to the next integer. In any partial step, integrating and moving the maximum term to the left gives

    sup Y ≤ (Y_start + δ/H)/(1−ceil(B)/(8H)).

Require positive denominator. Round the result up to multiples of 2⁻¹²⁸ and use it as the next Y_start. Require 3 sup Y/2 < 1/32 at every step. This closes the initial assumption by continuity. For exact initial data Y_start at zero is zero. In a second test, allow perturbations in the initial velocity of root mean square at most 2⁻ᵏ. Set the initial upper bound to 2⁻ᵏ, with no symmetry assumed for the perturbation. Restrict to smooth periodic initial data.

## Winding with gaps between samples covered

At T let c_m be the integer coefficients after summing over j. A bound on |w_x| is D = Σ |m c_m|/S. In each quadrant use P ordered sample points with angles offset by 2 atan(j/P), 0 ≤ j < P. These have rational real and imaginary parts, before the successive quarter turns

    (P²−j² + 2iPj)/(P²+j²).

The angular gap is at most 2/P. At every sample require

    |w| > 2D/P + 1/32.

Then both the exact field throughout the arc and the entire reference chord lie in the same ball around the starting value, excluding the origin. Linear interpolation between corresponding points is a homotopy without zeros. Compute the polygon's winding by an integer ray-crossing count. Compare with the real signs at 0 and π and with an independent count in a different direction. A certificate for the reference and error therefore gives the winding of u(T), even without a verified zero list. We claim no permanence after T.

## Attempts, controls and evidence

Use this ladder (K,p,H,b) until the first complete certificate

    (8,6,16,24), (32,12,32,64), (64,14,32,72),
    (96,16,64,80), (144,18,64,88), (192,20,64,96).

Try P = 256,512,1024,2048 in order once the energy tests pass. Retain all failed attempts including the first failed energy step or the failure of angular coverage. Expect the short ladder entry to fail. Predict eventual success with winding −1, and that at least one of k = 8,12,16,20,24,32,48,64 will give the same sign guarantee for the perturbed initial velocities. Score every listed perturbation using the first successful reference. A failed estimate is inconclusive for the exact solution.

Replacing B = 2 in the initial speed by −2 reflects the data about x = π/2, so the winding must reverse. When either sine is removed the remaining velocity is invariant under some reflection. The winding then vanishes whenever defined. An entire sign prediction for one harmonic alone would contradict this symmetry. Repeating the same launch on a longer ring of length 2π times an integer gives that many copies by uniqueness.

Save the attempt decisions in `attempts.csv`, the integer coefficients and bounds of each attempted step in `steps.csv` and the terminal coefficients in `endpoint.csv`. The independent check must verify every upper bound, all joins, the full residual in the continuum equation and the winding. Separate a fast table audit from full replay if needed. No host tools beyond the project environment are required.
