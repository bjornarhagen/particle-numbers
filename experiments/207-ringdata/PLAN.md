# 207 · Does the no-slip estimate apply to a published atomic ring?

[205](../205-obstacle/) used an ideal one-dimensional Gross–Pitaevskii equation. How far can it be compared with an experiment reporting slips well below the nominal sound speed? Use a single primary paper, [Wright et al., Driving phase slips in a superfluid atom circuit with a rotating weak link](https://arxiv.org/pdf/1208.3608). The published scales and qualitative results are already known. This is a retrospective test of applicability, with no estimate of unknown data and no fit to an experimental curve.

We predict two obstacles to interpreting the observations through 205. First, the physical conditions do not warrant the assumption of a frozen transverse profile. Second, even a formal one-dimensional projection with favorable assumptions gives no winding guarantee at the reported optical scales.

## Source values and limits

Use the reported values as scale estimates. Units of frequency below are cycles per second. For angular quantities divide by 2π before using their numerical values.

* [Page 2](https://arxiv.org/pdf/1208.3608#page=2) gives mean radius R=19.2(3) μm, radial Thomas–Fermi half-width r=10.5(8) μm, vertical trap frequency f_z=600(5) Hz, and estimated chemical potential μ₀/h≈2 kHz. The scanning spot was about 8 μm wide at half maximum. The obstacle rotated at fixed f≤3 Hz. Its height rose over half a second, stayed high for half a second, and fell over half a second. The initial state had no overall rotation.
* [Page 3, Figure 3](https://arxiv.org/pdf/1208.3608#page=3) compares peak heights A=U_b/μ₀ of .50 and .57. [Page 4](https://arxiv.org/pdf/1208.3608#page=4) gives the finite-width correction 1.06 to the circulation frequency and the resulting 1.26 Hz. Treat their ratio as the uncorrected thin-ring frequency f_q=ℏ/(2πMR²). These rounded values do not give an independent determination of the atomic mass.
* The effective weak-link model in [Eq. 5](https://arxiv.org/pdf/1208.3608#page=4) places the first step at f_fit=1.26(1/4+β/(2π)) Hz. Use β=2 at .50 and β=1 at .57. The authors selected β to match the observed steps. These are **fitted guide positions**, separate from raw measurements. We do not reconstruct individual runs or error bars.
* The paper reports annular vortices above 2 Hz and different circulation counts at the inner and outer edges. A strict 1D field has only one contour for winding, so it cannot capture that distinction. The nominal chemical-potential scale also exceeds the vertical excitation spacing, and the radial half-width is substantial relative to R. These are separate reasons to question a 1D inference.

## Formal projection, with all scale assumptions visible

Write ν=μ₀/h in Hz. As a proxy, replace the 1D interaction scale μ=gn in 205 by the reported μ₀. This ignores the actual transverse structure. Put

    X = R/ℓ = √(2ν/f_q),     L=2πX,      Φ=f/f_q.

Indeed ℓ=ℏ/√(2Mμ) and f_q=ℏ/(2πMR²). For bare winding 0, the uniform sound speed corresponds to f_s=√(ν f_q), while the first negative energy direction is just beyond f_e=√(ν f_q+f_q²/4) by the Hessian of 205. These describe a **uniform** ring. A local density depression can change the local speed. We test whether the uniform threshold by itself can explain the published steps.

The pulse schedule in the paper has P=1 and DΦ=|Φ| in 205. Take the favorable zero initial energy of a uniform field with no barrier. Starting nonrotating need not by itself imply zero energy. For the initial speed and a link switched on after motion starts, the sufficient work comparison is

    |Φ| √(π/X) + B ≤ √.939,         B=‖V−mean(V)‖₂.

Dropping B tests what one would conclude by neglecting the obstacle. The downward-only estimate of 205 does not apply to this pulse.

Use a compact C² obstacle as in 205, with peak height A and full width at half maximum d=8X/R, inserting R in μm. This identifies the *laser spot* width with a hypothetical longitudinal *potential* width. No effective 1D potential profile is supplied in the paper. This identification and the shape are assumptions. Its full support width and centered size are

    w=d/√(1−2⁻¹ᐟ³),         V(y)=A max(1−4y²/w²,0)³,
    B=A √[(1024/3003)w−(16w/35)²/L].

Check w<L. At each probe report the largest height passing this comparison for that shape, provided the drive alone fits. No conclusion about a physical critical barrier can be drawn from a failure of the sufficient test.

As a separate shape-independent check, suppose a peak-A potential is at least A/2 on a set of length d and at most A/100 on another set of length L/2. Use no information elsewhere. For any centering value z, Jensen's inequality on those two sets bounds the centered square integral below by d(p−z)²+(L/2)(q−z)² using their two means p,q. Minimizing over z gives

    B ≥ .49 A √[d L/(2d+L)].

The extra condition on a low tail is a model assumption. Check it for the compact profile via w≤L/2. The lower bound remains valid for other shapes satisfying both assumptions. It also shows why a precise fit to the profile may be immaterial for failure of the sufficient test.

## Tests and rejection

1. In `inputs.csv` identify the source and normalization of each value. Include a separate label for a formal comparison retaining the corrected 1.26 Hz in place of f_q. Include three explicit scale stresses, independently setting ν=1,000 Hz, ν=3,000 Hz or the modeled half-maximum width to 4 μm. These are sensitivity tests, without probabilistic interpretation. Keep every other nominal input fixed. Require μ₀/(h f_z)>3 at ν=2,000 Hz for both stated extremes f_z=595,605 and r/R>.49 over the reported radius and width endpoint ranges.
2. In `projection.csv` use each scale set, both reported heights, and f=0, f_fit, 1.26, 2 and 3 Hz. Use the 1.26 Hz of the paper when evaluating f_fit throughout. Except for the fitted positions, these are probes within the operating range. They need not be individual data points. Compute L, d, w, B, the conditional lower bound, the allowed peak for the compact shape, and the outcomes of the work tests with and without the barrier. Predict no compact profile passes even at zero speed. Predict every drive alone passes. Expect the conditional lower bound to exceed √.939 at both nominal heights without relying on speed. Keep its failures in the stress cases.
3. In `controls.csv` test heights .05 and .10 at the nominal 3 Hz setting. Predict .05 passes the sufficient test and .10 fails. Predict nominal f_s and f_e above 45 Hz, so that 3 Hz is below 7% of f_s, and f_fit below 1 Hz at both heights. The observed slip regime should therefore reject the use of the **uniform** sound scale as a necessary speed for a change in the actual apparatus.

Use rational interval arithmetic with each printed input treated as the given number. Require independent checks including square roots, the cube root for the support width, and π. Distinguish numerical precision from physical accuracy. An unresolved comparison withdraws the associated numerical claim. Passing or failing these formal tests supplies no evidence of an exact experimental threshold.
