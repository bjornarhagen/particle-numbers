# 22 · Can an inward current make a compact cloud expand?

**Yes. The cloud can compress, rebound and pass its diffuse partner.** In 49 matched pairs the two current directions gave the same first outcome. The inward push always took longer. At 99% of the predicted critical phase change, both copies turned back toward the compact shape. At 101%, both passed the diffuse shape. This held for every grid and charge offset we tested.

[19](../19-currents/) started some pairs on the diffuse branch. There the direction alone made a large difference. Here we start in the compact state, a little above the minimum charge Q★ of [20](../20-fold/). The initial disturbance changes the spatial pattern of the internal direction and keeps the charge fixed. We impose spherical symmetry.

## The size of the push

As in [17](../17-radial/), add phase k f(r) with f(r) = r²/(100 + r²). Positive k sends charge inward. At launch both signs have identical power, energy and total charge. The absolute value of k, in radians, bounds the phase change across the whole cloud.

Write δ = Q − Q★. **Moving 16 times closer to the minimum should reduce the required phase change by a factor of eight.** We calculated the coefficient from the steady solutions before launching the pairs. The table uses spacing 0.25, radius 192 and time step 0.1. The last two columns give the first time the scaled central amplitude drop exceeded 2 at 101% of the prediction.

| Excess δ | Predicted critical magnitude of k | Outward exit time | Inward exit time |
| ---: | ---: | ---: | ---: |
| 1/256 | 0.00470639 | 2,546.3 | 3,671.3 |
| 1/4,096 | 0.00058830 | 5,191.6 | 7,463.6 |
| 1/65,536 | 0.00007354 | 10,439.0 | 15,000.6 |
| 1/1,048,576 | 0.00000919 | 20,895.5 | 30,040.4 |

At each offset we ran both signs at 80%, 95%, 99%, 100%, 101%, 105% and 120% of the predicted magnitude. All the runs below 100% returned. All the others expanded, including the ones at 100%. The tested switch thus lies between 99% and 100% if the transition is monotone. The leading approximation at precisely 100% approaches the diffuse state indefinitely. Small corrections matter there.

## Predicting the phase scale

Use the notation of [20](../20-fold/) and the cubic potential W of [21](../21-barrier/). In scaled units a compact profile starts at y ≈ −1. It needs kinetic energy W(1) − W(−1) = 2/3 to reach +1. So the critical magnitude of dy/dτ is 2/√3. Let z here denote the frequency displacement w − w★, with y ≈ z √(A/δ) and τ = B δ^(1/4) t. If κ is the initial slow velocity dz/dt per radian of k, then

```text
|k|critical ≈ 2 B δ^(3/4) / (√(3A) |κ|).
```

There is a simple way to calculate κ. Average f over the steady sphere, weighted by |v|². Call the result m(w). Differentiate along the steady family at the fold. With the inertia μ of 20,

```text
κ = −Q★ m′(w★)/μ.
```

The initial motion contains faster oscillations as well. This formula projects out the slow component. It need not equal the instantaneous speed of the central amplitude. The main grid gives κ ≈ −0.00011421 and |k|critical ≈ 0.30121 δ^(3/4).

### Deriving the projection

Use the discrete linearization of 17 without damping. Let d be the time step, c = cos θ, D = w/Ω and φ = rV. Use x = r ∂F/∂w, b = ∂φ/∂w and the inner product of 20. In coordinates rotating with the steady field, differentiate the solution along the family. This gives H = (x, b, Dtφ), with components for u and the real and imaginary parts of v. At the fold a second solution G describes a unit drift in frequency,

```text
G = (tx, tb, D t² φ/2 + ζ)       ζ = −2Ω L⁺b.
```

Here L and its inverse on the complement of φ are as in 20. With P the projector onto φ, the fold condition Q′ = 0 gives 2Ω Pb = −cDφ. Thus Lζ = −2Ωb − cDφ, exactly the phase equation for G. The two real equations follow from the derivative of the steady profile equations.

Rotate the last two components back by the background angle nθ into the laboratory axes at each step n. The linearized recurrence has a symmetric force matrix there. The following pairing of two solutions is independent of n, by subtracting the two recurrences after taking cross inner products,

```text
J(H,p) = [⟨Hₙ₋₁,pₙ⟩ − ⟨Hₙ,pₙ₋₁⟩]/d.
```

At n = 0, substitution gives J(H,G) = μ from 20. The last term in μ follows from −Ω d² D ⟨b,φ⟩/2 using the fold condition. A phase impulse has α = kφf and, to linear order in the laboratory axes,

```text
p₀  = (0, 0, α)
p₋₁ = (0, dΩα, cα − d² Lα/2)
J(H,p) = −2Ω ⟨b − Pb, α⟩.
```

A spatially uniform phase gives zero. Dividing by μ gives the coefficient of G, since oscillatory modes have zero pairing with H and the constant phase and family shifts do too at the fold. Differentiating m = ⟨φ,φf⟩/⟨φ,φ⟩ recovers the formula above. Applying the fold projection and the single-coordinate dynamics at positive δ is an approximation.

## How long does the rebound take?

Let a = |k|/|k|critical. From conservation of the cubic energy in 21,

```text
(dy/dτ)² = (y³ − 3y + 4a² − 2)/3.
```

The inward trajectory travels from −1 to the root below −1 and back before following the outward path. Integrate the reciprocal speed over this round trip. At a = 1.01 the predicted extra time is 2.63046 in scaled units. For the last row of the table that gives 9,141 time units. We measured 9,145.

We checked this timing after the runs. At the smallest δ on all four grids, the extra time agreed within 0.21% for all 24 pairs with a ≠ 1. At a = 1 the limiting path is 1 − 3 sech²((τ ∓ T)/2), with T = 2 acosh(√1.5) and the minus sign for inward current. Through τ = 3 the center followed it within 0.007 in y. The time of eventual departure is sensitive to small errors. The two exit times differ by 2.62 in scaled units on the main grid and 2.36 when we halve the time step.

## Reproduction and limits

Run `python run.py 22` to reproduce the [trials](trials.csv) and [tracks](tracks.csv). At the smallest excess we also used the three alternative grids of 20. The sampled charge imbalance was below 0.01% of δ, including the signed amount removed in the run with outer damping.

Use the two readings from 21, the scaled central drop (`y`) and the scaled drop of charge inside radius 12 (`z` in the tables). For each one wait until it reaches −0.35, then stop at the first return below −0.75 or expansion past 2. These thresholds let us include the weakest pushes. Both classifications agreed in all 98 runs. The tracks include the first sample beyond each threshold and every tenth sample.

At the smallest δ we sampled every 35 time units. The first samples past the central threshold gave a delay of 9,135 in the last row. We repeated all runs and replayed each central exit interval at every solver step, then interpolated between the two steps bracketing the crossing. The table uses this refined time. The decimals describe the crossing on that grid. Changing the grid can shift it by much more than one step. `python verify.py` checks the projection using finite differences of m, reconstructs both exits and computes the rebound delays.

The limiting laws concern the approach to this particular steady family. The runs track the first excursion. They leave open whether repeated cycles, radiation or departures from spherical symmetry change the outcome later.
