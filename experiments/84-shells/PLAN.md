# 84 · Can two different integers launch the same nonlinear wave?

An integer can label a whole family of directions. A periodic square admits waves with integer wavevectors `(a,b)` in units of the inverse box scale. All directions on the circle `a²+b²=N` share one frequency. [Krishnapur, Kurlberg and Wigman](https://arxiv.org/abs/1111.2800) studied how lattice points on these circles affect the nodal length of random waves. Our test uses deterministic waves in the nonlinear equation of [04](../04-core/) and measures the waves they generate.

## Geometry first

Tabulate every N from 1 through 160 with fixed prime labels. Count signed modes in one, two and three periodic dimensions and on a rectangle with squared wavenumber proportional to a²+2b². Compare prime and composite rows within odd residue classes. The square should give eight modes at each prime of the form 4j+1 and none at 4j+3. Other shapes and some composites challenge the use of this count as a prime signature. Include 137. The counts themselves make no claim about dynamics.

## Independent dynamical test

Take the invariant real sector u=1+h of 04 with v and damping zero. Evolve

```
h_tt = Δh − 2h − 3h² − h³
h(0) = 0,  h_t(0) = A f
f(x) = Σ c_k exp(i k·x / √D),    k on the chosen shell
```

Use periodic squares of side 2π√D. Give all r launched modes equal coefficient 1/√r unless specified. Each ± pair counts twice and coefficients are conjugates, so f is real and the spatial mean of f² is 1. This fixes mean energy density A²/2. With D=N the physical wavenumber is 1 and the linear frequency ω=√(2+N/D) is √3. This removes detuning and changes area and total energy. Also keep D=65 fixed across a subset, restoring detuning at equal area and total energy.

* Use A=0.003 and 0.20. Launch the full square shells 5, 9, 13, 17, 25, 29, 37, 41, 45, 53, 61, 65, 73, 85, 89, 97, 101, 109, 113, 117, 125, 137, 145, 149, 153, 157. Include 5, 13, 17, 45, 65, 117, 137 and 153 in the fixed-size comparison. Use the same 65 run for both.
* On 5, 13, 65 and 137 also scramble phases at D=N. In lexicographic order on the half-plane a>0 or a=0 and b>0, draw independent uniform phases from [0,2π), restarting PCG64 with seed 84 for each shell. Give the opposite modes opposite phases.
* Compare 5, 13 and 17 with 45, 117 and 153 respectively. Wavevector multiplication by 3 gives exact repeated patterns in the larger boxes. Also run two different **eight-mode** launches in the same box at 65. With (a,b) written as a+ib, use all directions from 5 multiplied by 2+3i or all from 13 multiplied by 1+2i. Both maps rotate and rescale the integer grid. The normalized physical wavelengths are unchanged. Measure all three 65 launches separately. Evolve the full boxes without enforcing any tiling.

## Predictions before simulation

At first order h/A=f sin(ωt)/ω. At second order the response at q is a driven oscillator initially at rest,

```
H_q'' + (2+|q|²/D) H_q = −3 F_q sin²(ωt)/ω²
F_q = Σ c_j c_k  over ordered pairs with j+k=q.
```

For q≠0 a circle and its translate intersect at most twice. Thus one unordered pair at most contributes. Its magnitude is phase independent. The spatial mean of f⁴ is 3−3/r by summing |F_q|², including F_0=1. This predicts identical **source strength** at equal multiplicity, yet different frequencies in the generated waves when the angles differ.

Sample through t=24 every 0.25. Evaluate the field h/A² outside the launch and the spatial mean. Compare it with H using the norm over all sampled times and signed Fourier modes, divided by the corresponding norm of H. Modes absent from H count as errors too. Separately measure the fraction B of this observed squared norm at 0<|q|²≤N/4, wavelengths at least twice as long as the launch wavelength. Record the spatial mean and value at the origin separately.

1. Predict relative waveform error below 0.05 in every weak run. Challenge the approximation at the stronger amplitude. Predict error above 0.05 in at least half the strong main runs. Compare B before and after phase scrambling, expecting a change below 0.01 at weak amplitude. Report changes at strong amplitude without a threshold.
2. At D=N predict B at 13 exceeds B at 5 by over 0.10 at weak amplitude. The closest directions at 13 differ by (1,−1), inside the long-wave band. The same separation lies outside it at 5. Both have eight modes. Compare with the full range of eight-mode launches including 137.
3. At both amplitudes, expect **the same nonlinear readings** at each of the five matched pairs, including the two rotated copies at 65. Test B and the time series of the total norm outside launch and mean, the mean and the origin (field units divided by A²) to 10⁻⁸ absolute. Check what survives when the three simple tiled pairs use a common physical side instead. A failure of exact copying at D=N calls for numerical checks before any physical interpretation.

## Numerical controls

Use an exact linear Fourier step and nonlinear velocity kicks, with symmetric fourth-order composition. On the main grid keep |q|²≤16 max(D,N) and use step 1/16. Use a square transform grid with more than four times the retained radius per axis, so cubic products cannot alias into the retained disk. Measure relative drift in mean energy density at all saved times. Flag above 10⁻⁴.

For aligned 5, 13, 45, 65, 137, 153, both rotated launches at 65 and scrambled 65 and 137 at D=N, repeat each strength with step 1/32 and then also extend the disk to |q|²≤36N. Flag changes in B or relative prediction error above 0.005 in each refinement. Keep any failures. The protocol covers finite times in a prescribed scalar field with an imposed periodic geometry.
