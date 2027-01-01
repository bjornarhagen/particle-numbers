# One fixed detector across a family of disturbances

Experimental model · [Width argument](WIDTH_TEST.md) · [Tilted stock](TILTED_PROBES.md) · [Oscillator](LOCAL_DIVIDER.md) · [End-to-end test](fixed_detector.py) · [Range control](detector_range.py)

**No frequency selector is needed for compact stock with simple transform zeros.** For a fixed stock and drift limit below half its width, a finite combination of calibrated modes supplies one real weight. Two contacts with this weight launch the same detector for every allowed shift law.

## Choose the shape once

Use u=X+S, v=Y+bu with X independent of (S,Y), |S|≤R and E|Y| finite. Assume X has compact support of span greater than 2R and every zero of P(z)=E exp(zX) is simple. The [width proof](WIDTH_TEST.md) supplies finitely many zeros ζⱼ such that at least one E exp(ζⱼ S) is nonzero for every allowed shift law.

Form the vector V(s) of complex entries P′(ζⱼ) exp(ζⱼs), treating real and imaginary parts as separate real coordinates. Its convex hull for |s|≤R is compact and excludes zero. A convex combination giving zero would itself be a shift distribution violating the finite witness property. Let w be its closest point to zero. Differentiating squared distance on the segment from w to V(s) gives w·V(s)≥‖w‖²>0. Absorb those real coefficients into complex cⱼ and use

    f(u)=Re Σ cⱼ exp(ζⱼu).

At every s the conditional mean of f vanishes. That of u f equals w·V(s). Thus D=E u f≥‖w‖² and N=E v f=bD even with biased heights. Choose any ω>0 with 1.5ω below the guaranteed floor. The [mechanical divider](LOCAL_DIVIDER.md) works across this family. The positive scale comes from prior calibration. Finite energy and travel across arbitrary inputs do not follow. The bounded horizontal domain permits extending the weight smoothly with a cutoff outside the observed range for contact flows.

## A tilted stock with a blinded first probe

Use θ=R=1/2 in the [tilted interval](TILTED_PROBES.md). Take c₁=1/P′(ζ₁), c₂=−1/(2P′(ζ₂)). With a=cos(πs),

    E[u f(u) | S=s]=exp(−s/2)(1/2+a−a²) ≥ exp(−1/4)/2 ≈ 0.3894.

Here 0≤a≤1. Outside the operating range at s=1 the gain is negative. For an allowed shift at ±1/2 with masses proportional to exp(s/2), the first complex response alone vanishes. The combined real shape still gives D≈0.48477.

At equal masses on ±1/2 with Y=2S the ordinary vertical average is zero for every b. We use the same weight and ω=0.1 for b=−3,0,0.8,7, then test 48 additional correlated laws. Quadrature for the contacts and time integration agree with the predicted values to within 0.000002. These are population tests at an exact loaded center. Finite samples and a [misaligned detector](PROBE_RECOIL.md) are separate failure modes.
