# 94 · Can one local pulse reveal a hidden orientation?

In [84](../84-shells/) the square could support distinct families of directions at a single frequency. In [87](../87-ladders/) a larger box admitted disturbances the original could not hold. Try to detect a difference from a **single location**, with no directional probe or access to the global field.

## Geometry and information

Take one standing stripe with physical wavevector K=(a,b)/√N on a periodic square of side L=2π√N, where a²+b²=N. At the origin launch an additional circular velocity pulse of radius 5. Compare stripes of different orientations. In the plane, rotation maps one entire experiment onto the other. In a periodic box it can move the nearest copies of the pulse.

The wave speed in the principal part of the equation is 1. By [finite propagation speed for semilinear waves](https://www.math.ucla.edu/~tao/Dispersive/wave.html), the two continuum values at the origin must agree for **t<L−5**. Beyond that time the nearest periodic copies can matter. This is an earliest possible arrival. It does not predict that a detectable signal will reach the sensor at that instant. Fourier truncation can create small numerical signals earlier.

Count directions for N=1 through 160, grouping points related by rotations and reflections of the square. Use the fixed prime labels of 84. Among odd labels in this range the square admits two distinct groups at 25, 65, 85, 125 and 145. Compare their representatives with a≥b≥0, taking the larger a first. Include even cases 50, 100 and 130 in the geometry table only.

Also test 5, 13, 45 and **137**. Here choose a>b>0 and compare (a,b) with (b,a). Use three arrangements for each N.

* Square with one pulse. Exchanging axes is an exact symmetry. No distinction is possible at the origin.
* Rectangle with sides 2L and L, still with one pulse. Keep the physical K unchanged, so the horizontal cycle count doubles. Now exchanging axes can affect the echo even at a prime label.
* Same rectangle with another identical pulse at (L,0). This repeats the entire square. The distinction at the origin must disappear.

The labels are inherited from the square. Doubling a side changes the shape and area. We test a geometric explanation of a small table of integers, with no inference about primes generally.

## What one instrument would need

Use the real field of 84. Take both A and ε equal to 0.001 in the weak trials and 0.20 in the stronger trials. Let g be the stated periodic pulse arrangement made from max(0,1−r²/25)¹⁴.

```
h_tt = Δh − 2h − 3h² − h³
h(0) = 0,    h_t(0) = A √2 cos(K·x) + ε g(x).
```

Each orientation pair has equal initial energy. The cross term integrates the radial pulse against a cosine of fixed wavenumber. Changing the number of sources changes the energy in the box. We keep each individual pulse fixed. Record the origin every 0.25 through at least 1.5L. Use a second location (1,0) only to challenge the need for a centered sensor.

For one unknown orientation, combine three records from the **same centered instrument**. Subtract a pulse-only record and a stripe-only record and divide by Aε to obtain X. The pulse-only calibration is made in the same box. A stripe alone obeys a one-dimensional equation and gives the same origin value in all these boxes. Use its one-dimensional solution for this calibration. No use of the other orientation's trace in the decoder.

## Prediction with no fitted parameters

The first interaction comes from the cross term of −3h². The linear waves have frequencies ω=√3 for the stripe and ν=√(2+|q|²) for a pulse component with physical wavevector q. Multiplication shifts q to q±K. At the origin the two signs contribute equally after summing over q. Writing μ=√(2+|q+K|²) and G_q for the pulse Fourier coefficient, predict X by

```
J(d,μ,t) = [cos(dt) − cos(μt)]/(μ²−d²)
S_K(t) = −3√2 Σ_q G_q [J(ω−ν,μ,t) − J(ω+ν,μ,t)] / (ων).
```

Sum pulse components through |q|=16, using the Fourier integral of the compact radial profile. Use the same templates on every numerical grid. Keep any small pre-arrival prediction from truncation. **Hold out 137** from all choices of templates, thresholds and timing. Its square directions and earlier studies are known. This test concerns new echo measurements only.

## Decisions

Use an early window 0≤t<L−5, a late window L≤t≤1.5L and also retain the interval in between. Later samples can include longer paths in the box. For D=S₁−S₂, M=(S₁+S₂)/2, use the average over the selected window.

* If RMS(D)<10⁻⁵ declare both orientations unresolved. Otherwise score each record separately as 2 mean((X−M)D) / mean(D²). Read orientation 1 above 0.5, orientation 2 below −0.5 and otherwise leave it unresolved. The ideal scores are +1 and −1. Report the smallest RMS change in the raw unknown trace needed to reach the nearer decision boundary, holding both calibrations fixed.
* Predict no readable orientations before the echo or on the square-symmetry and repeated-source controls. Predict correct individual late labels for both weak traces in each of the five two-group squares and the four single-source rectangles. Require both resolutions. Report 137 separately and keep failures in the totals.
* Separately compare the observed contrast X₁−X₂ with D. Predict relative late waveform error below 0.10 at weak strength in the nine nonsymmetric arrangements. For these same weak pairs predict early RMS contrast below 1% of the measured late RMS. For symmetry controls require absolute RMS contrast below 10⁻⁶. Report early maxima, numerical precursors and the stronger results, including any failure of individual decoding despite good contrast.
* For a sensor moved to (1,0) the stripe direction is locally visible even without an echo. At time 0.25 in the four square swap controls predict the raw weak difference to within 5% of A√2 [cos(K₁ₓ)−cos(K₂ₓ)] sin(ωt)/ω.

## Resolution

Project onto a disk of physical wavenumber at most 8 on the main grid and 10 on the refined grid. Use a transform side exceeding four times the largest retained coordinate in each direction. Use the fourth-order linear-flow and force-kick composition of 84 with steps 1/16 and 1/32. Also run the smaller disk at step 1/32 for the 65 square and both 137 rectangles. Flag relative energy drift above 10⁻⁴ at sampled times. Report changes in late classifications and flag changes of more than 5% in observed contrast relative to its refined norm, with a 10⁻⁵ floor for that norm. Simulate the whole rectangle even when the source repeats.
