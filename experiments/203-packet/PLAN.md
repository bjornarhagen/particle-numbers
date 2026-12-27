# 203 · Three separated zeros from just two harmonics

Can the earlier winding excursions occur without extremely narrow pulses? [195](../195-bands/) rules them out at a very small RMS tolerance even with many harmonics. Here we allow a larger change to [156](../156-persist/). Use the same continuum equation on a ring of length 8π,

    u_tt + ½ u_t = u_xx + f(u),     f(u)=(1−|u|²)u,
    θ=x/4,   u(0,x)=1,   u_t(0,x)=i[2 sin θ + (5/4)sin(2θ) + (1/4)cos θ].

The velocity change has root mean square exactly 1/4 since it adds (sin(2θ)+cos θ)/4 to the real profile multiplying i.

**Forecast, chosen from a pilot.** The only zeros in the entire evolution should be three transverse events in the following open time intervals, one per interval. The signs are in the orientation (time,position).

| Time interval | Sign | Winding immediately afterward |
|---|---:|---:|
| (3.8125, 3.90625) | − | −1 |
| (4.046875, 4.125) | − | −2 |
| (4.171875, 4.25) | + | −1 |

The peak negative winding should therefore last longer than .046875. We predict terminal energy protection by time 20. Independently test the reflected launch with the cosine sign reversed by applying u(t,x)↦conj u(t,−x). This exchanges the spatial positions without changing the signs or times. Conjugation alone reverses all signs and winding. Compare the single crossing of the unperturbed 156 launch in [183](../183-slips/).

## Selection, with no certified data from the pilot

In binary64 use the centered recurrence of 156 with the older layer one minus d(1+d/4) times the velocity, n periodic sites beginning at x=0, d the time step, and run through time 20. At each tick sum the principal arguments of successive field ratios around the ring and round the result in turns. At 20 estimate energy from centered velocity, one-step spatial differences and the nodal potential. Use h=8π/n as the spatial integration weight.

* First use n=128 and d=.04 with profiles A sin θ+B sin(2θ)+C sin(3θ), A=1,1.25,…,3, B=.5,.75,…,1.5 and C=−1,−.5,…,1. Of 225 launches, 73 had at least two winding changes, final winding −1 and estimated energy below .91. None of these had exactly three changes all of size one in magnitude with both gaps above .2. The closest of the 73 in RMS to the 156 velocity had (A,B,C)=(2,1.25,0). It jumped to −2 at 3.96 then returned to −1 at 4.24.
* At n=512 and d=.01 add c cos θ to this last profile, with c=0,±1/64,±1/16,±1/8,±1/4. Also test the original 156 launch. Every nonzero c split the first jump into two changes of −1. Choose c=+1/4 to maximize the smaller gap among these options, using the positive sign of the tied pair. The three changes were recorded at 3.86,4.09,4.20 and the estimated final energy was .78332. The original launch showed one change at 4.88.

These observations selected the profile and time windows. They give no continuum or all-time error control.

## Build a rigorous trajectory

Use complex Fourier coefficients and the successful trajectory parameters of [156](../156-persist/PLAN.md). The reference w uses H=16 steps per unit, degree 16 in local time s=16t−(j−1) on step j, modes exp(i l θ) for |l|≤128 and scale S=2⁸⁰. Coefficients below are Gaussian integers before division by S. Start with w[0,0]=S and

    w[1,±1]=(±1+i/8)S/H,     w[1,±2]=±5S/(8H).

All other entries at degrees zero and one start at zero. Use endpoint column sums and time-degree-weighted sums for subsequent steps, preserving continuity of the field and its time derivative. If C is the unscaled coefficient list of w² conjugate(w), use the 156 residual

    R[j,l] = 16 C[j,l]+S²[(l²−16)w[j,l]+8H(j+1)w[j+1,l]
                              +16H²(j+1)(j+2)w[j+2,l]].

Conjugation now reverses the spatial modes and conjugates each coefficient. Keep the residual through degree 48 and modes ±384, taking missing entries as zero. Solve for coefficients of degree j+2 through 16 by rounding each coordinate of the cancelling value to nearest, ties toward positive infinity. Bound the integrated residual I as in 156 by summing the upward-rounded Euclidean norms at each time degree, with squared norms over both components of all modes.

For the upper bound on |w|² sum the absolute values of all coefficients in the product w conjugate(w), rounding each magnitude upward to an integer before division by S². For the lower bound subtract this upper bound from twice the real constant coefficient on its proper scale and clip at zero. Apply [156's full Y recursion](../156-persist/PLAN.md#an-error-norm-that-uses-the-damping), with upward rounding on the 2⁻¹²⁸ grid. Require every bound through the terminal test, including Y<1/4096. A failed bound withdraws any conclusion requiring that step.

At integer times 13 through 20 test the physical energy from the normalized reference quantity J in 156, with both coordinates in every squared modulus. Use √J rounded up to a multiple of 2⁻⁸⁰ and the upper comparison

    E ≤ (88/7)(√J+6/4096)² < .939.

Stop on the first success. This suffices to exclude all subsequent zeros. Test separately for strict dominance of the −1 harmonic after subtracting a 5/4096 allowance. Round the leading magnitude down and all others up in the S scale. Even if this dominance fails, the adjacent time and polygon comparisons can determine winding.

On step j put e=5Y_j. Then |u−w|≤e there, and also at earlier times since the recurrence is nondecreasing. As in 183 the two characteristic equations imply

    |u_x−w_x|, |u_t−w_t| ≤ D = 4·149 e + 28 Σ_{i≤j} I_i + e/4.

This estimate uses at most 769 modes of the residual and incorporates all intermediate times. It is needed only for proving orientation.

## Exclude or orient every possible zero

Use angular charts on 0≤y≤1 with

    exp(iθ) = [±(1−y²) ± 2iy]/(1+y²)

taking all four sign pairs. Let M_ab bound derivatives ∂s^a ∂θ^b w on the step by summing the upward-rounded coefficient magnitudes weighted by falling time degree and |l|^b as in 183. If a window boundary lies strictly inside a step, divide that step into four equal time intervals. The boundaries then align with interval endpoints. Use the following method to cover the product of each time interval and each chart by closed rectangles.

At the center of a rectangle evaluate w exactly. For full widths Δs,Δy write

    R_ab = M_(a+1,b) Δs/2 + M_(a,b+1) Δy.

This bounds the variation of the indicated derivative because |dθ/dy|≤2 on every chart. If the larger absolute component of w exceeds e+R₀₀, exclude the whole box.

Inside a candidate window, allow a second proof. At the center evaluate V=w_t and W=w_x exactly. The respective possible absolute errors on the whole box, including the variation, are

    a = D+16 R₁₀,       b = D+R₀₁/4.

Use the bound

    |det(u_t,u_x)−det(V,W)| ≤ a |W|₁ + b |V|₁ + a b,

where |·|₁ is the sum of the absolute values of the two coordinates. If this certifies the required strict determinant sign everywhere, the rectangle is resolved for orientation. We do not claim it contains a zero.

Otherwise bisect along the larger of the two summands of R₀₀, choosing time on a tie. Use at most 20 bisections per coordinate beyond the initial partition, taking the other coordinate at the limit if possible. Any unresolved rectangle rejects this test. Outside the windows require exclusion alone. This includes both endpoints of each window.

Each possible zero inside a window is now transverse of its required sign. It is isolated and there can be only finitely many by compactness. A counter can use the signed winding difference across the window to count them exactly, even when some covered boxes overlap on their boundaries.

## Count turns away from the windows

Use zero winding of the constant field at launch, then certify the reference polygons at times 4, 4.125, 4.5 and the terminal checkpoint. Predict windings −1, −2, −1 and −1 respectively. At each use 512 equal y intervals on each of the four charts, oriented by increasing θ. Evaluate the vertices exactly. The angular step is at most 2/512. Linear interpolation of the reference at equal angle fractions differs from the actual reference curve by at most M₀₂/(2·512²) by the second derivative bound. This is the one-dimensional interpolation remainder bound in each unit projection, hence in the Euclidean norm. For each segment require its minimum distance from zero to exceed

    e + M₀₂/(2·512²).

It follows that the polygon and true field have the same winding. Count signed ray crossings by integer comparisons with half-open endpoint conventions. Repeat after conjugation alone and after conjugation with spatial reflection as sign controls. The checkpoints lie on verified zero-free plateaus if the exclusions pass. Combine their differences with the orientation result above.

## Records and rejection

Keep the step coefficients, U,V,I,Y and derivative bounds in `steps.csv`, all attempted terminal tests in `terminal.csv`, coverage, exclusion and orientation summaries by step, time range and chart in `boxes.csv`, and the winding and segment bounds in `polygons.csv`. Require independent exact replay of all coefficient joins, residuals, bounds, chart decisions, polygons and signs. A fast check may rely on stored residual and chart records. Use the full replay for certification. Distinguish a missed numerical forecast from a failed certificate and do not widen event windows after scoring.

The candidate is a specific launch chosen from a screen. Its RMS change of 1/4 greatly exceeds the small neighborhoods certified in 156 and 195. It could establish an explicit example at low degree, without locating a minimal perturbation or proving a resolution requirement for other launches.
