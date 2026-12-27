# 87 · Can a larger copy amplify a disturbance the original cannot hold?

[84](../84-shells/) found exact copies of a nonlinear wave on larger squares. An exactly repeated wave can stay in its original family forever. A larger square also admits disturbances which fail to fit the smaller one. Test whether a small departure from exact repetition reveals this difference.

## Carrier and probes

Use the real field of 84 on periodic squares of side 2π√N,

```
h_tt = Δh − 2h − 3h² − h³
h(0) = 0,   h_t(0) = A √2 cos(k·x/√N) + ε f(x).
```

Use **one** pair ±k to isolate the effect. All carriers have physical wavenumber 1. Use the following N and k.

| N | k | Relation |
| ---: | --- | --- |
| 5 | (1,2) | Original |
| 13 | (2,3) | Original |
| 45 | (3,6) | Triple of 5 |
| 65 | (−4,7) | Copy of 5 by 2+3i and of 13 by 1+2i |
| 117 | (6,9) | Triple of 13 |
| 137 | (4,11) | Independent large prime comparison |

Write vectors as complex numbers for the multiplications. Apply the same map to the disturbance q to get an inherited probe. At 65 take the **union** of both inherited sets. Call the other probes on 45, 65 and 117 new.

Use every integer q with 4|q|²≤9N and k×q>0, where k×q=k₁q₂−k₂q₁. For a single probe f=√2 cos(q·x/√N). This half-plane eliminates sign duplicates and excludes waves parallel to the carrier. Restrict to these velocity probes. We are testing amplification over finite times. No optimization over both field and velocity or claim about asymptotic stability.

## Prediction from a reduced system

With ε=0 the carrier solution b depends only on θ=k·x/√N and time. An infinitesimal probe solves

```
z_tt = Δz − (2+6b+3b²)z.
```

Multiplication by a harmonic of b shifts q by an integer multiple of k. The entire response to one complex exponential stays on the ladder q+jk. Its longitudinal wavenumbers are α+j, where α=k·q/N. Its transverse wavenumber β=k×q/N stays fixed and positive. A real cosine adds the conjugate ladder. The inherited probes have the same α and β as their originals.

Advance b and the linearized ladders together. For each probe let G² be the spatial mean of z_t²+|∇z|²+2z² for the real unit probe. G starts at 1 and stays 1 without a carrier. Record the square root of the mean G² over the last 48 time units ending at each of 96, 192 and 384, sampling every unit including both endpoints. Also keep the maximum sampled G. Use A=0.05, 0.20 and 0.30. Order probes by the final window on the main grid, breaking exact ties by lexicographically smallest q.

**Primary prediction.** At A=0.20, expect a new probe on at least one of 45, 65 or 117 with final gain above 4 and above twice the best inherited gain. Require the same selected probe to win by these margins on the refined grid and in the tiny-seed two-dimensional runs against the selected inherited leaders. Compare the three horizons and the two other strengths separately. Report the fraction of probes above 4 as well as the maximum. To quantify the advantage of having more options, compute the fraction of uniform subsets of the whole candidate list, the same size as the inherited set, that beat its best gain. Use the exact subset counts, treating relative differences below 10⁻⁹ as ties. This is an opportunity comparison. It does not randomize the physical wavevectors.

## Challenge in the full nonlinear square

Evolve the full two-dimensional equation at ε/A = 10⁻⁶, 0.01 and 0.05. Include ε=0 for each tested (A,N). Select once on the **main reduced calculation** and keep the physical probes fixed across resolutions.

* At A=0.20 take the leaders on 5 and 13 and their copies in all four larger placements. Add the best new probe on each of 45, 65 and 117 and the best probe on 137. At 65 also take the weakest other new probe among those nearest in |q|² to the best new probe.
* At A=0.30 take the three new leaders, the same kind of weaker comparison at 65 and the leader at 137. Also take the strongest probe across all six boxes at this amplitude if absent. At A=0.05 take the new 65 probe selected at A=0.20.
* Use a broadband drive independent of the rankings. On each positive ladder choose the q with |q|² nearest N, then lexicographically smallest q. Give each cosine equal amplitude, normalize to mean f²=1, and in sorted q order give phases drawn uniformly on [0,2π) by PCG64 seeded at 87, restarting per box. Test all six boxes at A=0.20, 65 at A=0.30, and 65 and 137 at A=0.05. Distinct ladders are orthogonal, so the linear prediction for G² is the average over these selected probes.

Measure the mean of h_t²+|∇h|²+2h² in modes transverse to the carrier and divide by ε² to obtain the observed squared gain. This positive quadratic measure differs from the conserved nonlinear energy. Check the part outside the driven ladders separately. At 96, 192 and 384 also compare the complex transverse fields and velocities mode by mode, using the same quadratic norm.

1. In tiny runs, while the predicted peak transverse norm through the snapshot stays below 0.01A, expect the norm of the snapshot error divided by the larger of ε and the predicted norm to stay below 0.03. Include directions missing from the prediction. Test the matched copies at A=0.20 across all seed strengths to 10⁻⁵ relative gain or absolute if below 1.
2. At ε/A=0.05 expect at least one probe with a final gain differing by over 20% from the linear prediction on both grids. Report power transferred outside the driven ladders separately. Keep weaker, broadband and failed cases. Look for saturation and competing directions before describing the mechanism.
3. For one probe, wavevectors generated by the full equation are integer combinations of k and q. Check for leakage outside this set. In unseeded controls only multiples of k are allowed. Flag an unexpected norm above 10⁻⁶ A. The broadband probes already generate the whole lattice.

## Resolution

Use the fourth-order splitting and circular Fourier projection of 84. The main grid keeps squared physical wavenumbers ≤16 with step 1/16. The refined grid keeps ≤36 with step 1/32. Check all reduced probes and all full launches on both. Add a time-only refinement with cutoff 16 and step 1/32 for the reduced scan and for the strongest selected single probe at each strength in the full square at all three nonzero seed sizes. Flag changes in window gains above 5% of the larger reading or 0.05, whichever is larger. Flag relative nonlinear energy drift above 10⁻⁴. Keep all failures. Numerical convergence in a finite window alone cannot establish long-time stability.
