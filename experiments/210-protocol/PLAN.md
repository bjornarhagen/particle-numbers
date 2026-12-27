# 210 · Can timing the barrier and speed together improve protection?

[205](../205-obstacle/) treats changes of speed and changes of barrier height as separate costs. We predict a better bound by moving both controls together. We will find the best timing for **this estimate** and test whether a constant-speed protocol can sometimes achieve the same guarantee. We make no claim that an optimal schedule for a bound minimizes a physical slip probability.

Use precisely the dimensionless 1D Gross–Pitaevskii equation, preparation, smoothness, work and circulation conventions in [205](../205-obstacle/PLAN.md#assumptions-and-units). The initial lab field is one. Write Φ=Ω/Ω₀ for speed, a∈[0,1] for barrier fraction, V for its full height profile and L≥25 for the length. Let G=2π/L, C=√(L/2)G and B=‖V−mean(V)‖₂. Let D=∂ᵧ−iGΦ in the moving coordinate. Define

    K = ∫ |Du|²/2,
    H = K + ∫ (|u|²−1)²/4,
    E = K + ∫ (|u|²−1+a[V−mean(V)])²/4,      T=√.939.

We recall that √H≤T excludes zeros by [170](../170-settle/). Thus it protects integer phase winding. The claim concerns the winding of a field in time. It does not require a steady current or guarantee that the wave approaches any ground state.

## Use the common energy once

At each time the estimate for E′ from 205 gives

    E′ ≤ 2 C |Φ′| √K + B |a′| √(E−K)
       ≤ 2√E √[(CΦ′)²+(Ba′/2)²].

The second inequality is Cauchy–Schwarz for two pairs of numbers. Suppose initially Φ=a=0, so E(0)=0. Integrate the bound on (√E)′ by using √(E+ε) and sending ε to zero. Then apply the triangle inequality to H,

    √H(t) ≤ ∫₀ᵗ √[(CΦ′)²+(Ba′/2)²] ds + B a(t)/2.

The right side is nondecreasing. Its derivative is at least B(|a′|+a′)/2≥0. For a schedule ending at a=0, its final value is just the length traced in coordinates (CΦ,Ba/2). If this length is at most T, winding stays zero throughout the protocol and indefinitely afterward at fixed controls. Once a=0 for good we can keep the coordinate frame at the last speed.

## The shortest route with N pulses

Suppose Φ starts at zero and finishes at F≥0. Require N≥1 complete pulses of the obstacle from zero to one and back. The total variation of a must be at least 2N. Integrate the vector (C|Φ′|,B|a′|/2) and apply the triangle inequality,

    length ≥ √[(CF)²+(NB)²].

Equality holds for monotone Φ with Φ′=F|a′|/(2N) and exactly 2N variation of a. Each half-pulse then increases speed by F/(2N). For B,F>0 these conditions are also necessary up to sets of measure zero. Indeed equality requires alignment with the common nonzero integral vector and equality in both total variation bounds. Pauses at fixed controls cost nothing. Any nonnegative pulse timing that obeys those proportions works, including smooth profiles with vanishing derivatives at the joins.

The cost in 205 is CF+NB whenever the two total variations are minimal. The ratio of allowed B under optimal simultaneous changes to its old ceiling, when CF<T, is

    √[(T+CF)/(T−CF)].

It is independent of the number of pulses and becomes large as CF approaches T, while both allowed heights tend to zero. A linear ramp accelerating only on the rise, followed by a release at fixed speed, costs √[(CF)²+(B/2)²]+B/2 for one pulse. The improved test can help this case too.

## A barrier already in motion

Now start at fixed speed F with a=0. In these coordinates the initial field is still uniform and E=(CF)². Assume the speed stays fixed through N pulses of minimal total variation. Every profile of mass L satisfies the Fourier inequality

    K ≥ K₀ = C² dist(F,ℤ)²

because its spatial frequencies are integers times G. Therefore

    E′ ≤ B |a′| √(E−K₀).

At each time √(H−K₀)≤√(E−K₀)+Ba/2 by the same two-component triangle inequality with first coordinate √(K−K₀). Integration and the same monotonicity argument give

    √H ≤ √{ K₀ + [√((CF)²−K₀)+NB]² }.

No ground-state assumption is needed. For 0≤F≤1/2 this equals the minimum work length of the earlier problem. For F>1/2 and B>0 it is larger. At integer F it gives exactly the older CF+NB cost. The initial speeds differ between these comparisons, and a fixed-speed inequality is not an optimality result among all estimates.

If CF<T and B is proportional to the peak height, the new fixed-speed allowance on B is

    [√(T²−K₀)−√((CF)²−K₀)]/N.

At CF>T both sufficient tests already fail at zero height. With no obstacle the uniform field is an exact lab solution at any frame speed. This is a direct counterexample to interpreting failure of the inequalities as evidence of a slip.

## Tests and rejection

Use the smooth obstacle profile of [205](../205-obstacle/PLAN.md#predictions-exact-checks-and-failures). For width w and peak h we have B=h √[(1024/3003)w−(16w/35)²/L]. All tests use exact rational intervals and independent verification. Mistiming here means a different path in speed and amplitude, independent of time spent on that path.

1. In `ceilings.csv` take (L,w)=(8π,1) and (216,10), F=0,1/4,1/2,3/4,1,2,3,4 and N=1,2,6. Compare maximum h guaranteed by the separate estimate in 205, synchronized changes and the fixed-speed kinetic floor. If CF>T record no guarantee, even for h=0. Test equality at all small F and fixed integers, the strict inequalities away from those cases and the improvement ratio. At F=1 on the shorter ring expect a factor above 4.5 for every N. For one pulse there, predict passage at h=.67 and failure of the synchronized test at .69. At F=1/2 and h=1.1 expect the kinetic floor to suffice even though the old estimate fails. Try the same comparison at F=3/4 and h=.54.
2. In `schedules.csv` take (L,w,F,h)=(8π,1,1,.10), (8π,1,1,.15), (8π,1,1,.50), and (216,10,3,.03). For N=1,…,8 divide the total speed gain equally among pulses. Put fraction r of each gain on the rising half and the remainder on the falling half, with both segments linear. Use r=0,1/8,…,1. Compute each length by summing the segment norms and check the running bound at every joint. Test the symmetry r↦1−r and the predicted unique minimum at 1/2. Include a comparison with advancing speed only between pulses or before the first pulse. Equalize endpoints and total variations throughout.
3. Keep the forecast comparisons in `controls.csv`. Expect exactly six pulses at most by the synchronized test at the first and last settings in item 2. Predict for h=.15 and N=1 even r=1 passes, and for h=.50 and N=1 only interior r can pass. Verify invariance of the cost under subdivisions and inserted holds, the length increase under a reversed speed leg, and the exact no-obstacle control when F=4 already fails the energy test. For fixed F=1/2 and F=3/4 compare the kinetic floor with individual Fourier modes m=−2,…,2, including both minimizers at the tie.

A failed numerical prediction withdraws that prediction, and an unresolved bound cannot support a pass. A verified slip with all hypotheses and a passing bound would refute the protection argument. The tests quantify a proof's sensitivity to control choices. They do not establish that any compared protocol changes the observed integer, or that a gas meets the [one-dimensional assumptions](../205-obstacle/PLAN.md#assumptions-and-units).
