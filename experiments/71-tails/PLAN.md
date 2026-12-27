# 71 · Can stationary tails predict the current between clouds?

In [65](../65-coupling/) the first large extremum in net charge transport occurred near half a relative turn of the two carrier frequencies. Starting the right field half a turn later reversed the current. These observations motivated this model. The old runs are exploratory. We set the new launches and thresholds before simulating them.

## Predict before evolving

Use the unperturbed radial profiles of [16](../16-profiles/) at spacing 1/16 and radius 128. Sample them on the two rings of cells immediately left and right of z = 0 on each cylindrical grid. Assume rigid, stationary profiles rotating independently. With the complex field v, angular rates Ωᵢ = 2 asin(wᵢ d/2)/d at time step d and starting offset δ,

```text
v_left  = a exp(i Ω₁t) + b exp(i Ω₂t + iδ)
v_right = c exp(i Ω₁t) + e exp(i Ω₂t + iδ).
```

Here a and c are the first profile at the two cells and b and e are the second. Define ψ = (Ω₁ − Ω₂)t − δ. The signed charge flux at that bond is proportional to Im(conj(v_right) v_left). The real field u is static in this approximation. Summing over radial cells with volume V and spacing h gives rates

```text
J_Q = Σ V/h² (ae − bc) sin ψ
J_E = Σ V/(2h²) [ν₂ (a−c)(b+e) − ν₁ (b−e)(a+c)] sin ψ
νᵢ = sin(Ωᵢ d)/d.
```

The energy expression uses the equal split of the gradient bond in 65. Sum these rates times d over the same solver ticks as the evolution. Do not fit a scale, phase, time shift or offset. Compare with all five sign-averaged paired settings of 65 through the first carrier period. This approximation omits the old pushes entirely.

## New tests

Use the actual coupled equations, box and damping of 65 with radius 48 and axial half-width 80. Start at rest without phase pushes. Use spacing and time step (1/2, 1/5) and (1/3, 2/15). The left profile always has w₁ = 0.984. Perform each of the following on both grids.

| Centers | Right w₂ | Initial right angle |
| --- | ---: | ---: |
| ±24 | 0.978 | +π/2 |
| ±24 | 0.978 | −π/2 |
| ±24 | 0.979 | 0 |
| ±20 | 0.978 | 0 |
| ±28 | 0.978 | 0 |

Also run each left and each right profile separately at each position, seven controls per grid. There are 24 runs through time 1,300 with readings every four units. Subtract the corresponding two single-cloud histories from the paired charge and energy transport. A constant rotation of a single cloud leaves its currents unchanged. Use the same two-peak and ledger checks as 65. A failed balance or loss of distinct peaks makes the comparison inconclusive.

## Tests that could fail

For each pair use the first period T = 2π/(Ω₁ − Ω₂), through the last reading at or before T. Test both charge and energy. Use the strongest absolute excursion of cumulative transfer in the first half period for quadrature, or the first three quarters for zero or π. Require the predicted sign, time within 0.1 T and peak magnitude within 20% of prediction. Also require relative root mean square error at most 25% for both the cumulative curve and its four-unit block mean rates. Normalize each by the RMS of its predicted curve. Require all tests on both grids for a robust setting. Report the error of swapping quadrature signs and compare with a zero-current prediction. A wrong-sign or zero prediction should perform worse in every new test.

The model contains no deformation, change in cloud charge or breathing. A close prediction would show how far interference alone can account for current at one plane. Even with nonzero local transport we cannot conclude that one identifiable cloud handed a specific amount to the other.
