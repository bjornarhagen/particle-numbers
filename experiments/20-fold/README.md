# 20 · How long can an undercharged sphere look steady?

**Near the minimum charge, reducing the shortfall by a factor of 16 approximately doubled the wait.** The central amplitude eventually fell by half even when it spent thousands of time units barely changing. We predicted the delay from the steady profiles before running the time evolution.

[16](../16-profiles/) found a minimum of Q along one family of steady rotating spheres. Call this turning point the fold and its charge Q★. On one side of it there are two nearby steady shapes. On the other side we found neither. This test imposes spherical symmetry. It addresses the time taken to leave the neighborhood of that particular solution.

## Two ways to time the departure

Prepare the shape at Q★. Lower its angular speed to give Q★ − δ without changing the shape or giving it any outward velocity. Follow the amplitude |v| at the center.

* **Small change.** Time a drop by one characteristic amplitude scale s. This scale shrinks as √δ. It estimates half the difference in central amplitude between the two steady shapes at Q★ + δ. We calculate s from derivatives at the fold.
* **Visible change.** Time a fixed drop of 25% of the starting amplitude. This has the same meaning at every δ. It includes more of the motion after departure, where the local approximation becomes less accurate.

| Shortfall δ | Predicted time for small change | Measured time for small change | Measured time for 25% drop |
| ---: | ---: | ---: | ---: |
| 1 | 210.8 | 192.3 | 289.7 |
| 1/16 | 421.6 | 414.5 | 837.2 |
| 1/256 | 843.2 | 840.0 | 1,916.4 |
| 1/4,096 | 1,686.5 | 1,685.1 | 4,046.5 |
| 1/65,536 | 3,373.0 | 3,372.2 | 8,291.5 |
| 1/1,048,576 | 6,745.9 | 6,745.4 | 16,774.0 |

The table uses grid spacing 0.25, time step 0.1 and outer radius 192. At the closest approach the small-change timing agreed within 0.01% on all four grids. The leading estimate for the fixed 25% drop was still about 1.1% high. Decimals describe interpolated readings from these runs. They do not give the accuracy of a physical lifetime.

## Why a fourth root?

Use the discrete charge from [17](../17-radial/). Let w parameterize the steady family. Write z = w − w★, positive toward the diffuse shape, and let A = Q″(w★)/2. To leading order Q(w) = Q★ + A z². The two solutions at Q★ + δ therefore sit near z = ±√(δ/A). Let V₀(w) be the central amplitude of v. Then s = −V₀′(w★)√(δ/A).

We make a testable approximation. Assume the slow motion stays close to this one family, with the other oscillations and radiated waves contributing smaller corrections. Let μ be the effective inertia of this motion and D = w/Ω at the fold, where Ω = w√(1 − (w dt/2)²). The projected force vanishes on the steady family. Its leading expansion at fixed charge Q gives

```text
μ z_tt ≈ D [Q★ − Q + A z²].
```

The sign of the constant term changes across the fold. Above it, linearizing at the diffuse state predicts a growth rate λ ≈ B δ^(1/4) where B⁴ = 4 A D²/μ². Below it, put y = z √(A/δ) and τ = B δ^(1/4) t. The prediction becomes

```text
d²y/dτ² = (1 + y²)/2         y(0) = 0, y′(0) = 0
(dy/dτ)² = y + y³/3
τ(Y) = ∫₀^Y dy / √(y + y³/3).
```

Thus the time for a drop s is about 1.941132/(B δ^(1/4)). A fixed nonzero drop corresponds to Y growing without bound as δ tends to zero. If the later motion takes a negligible share of the total time, the limiting coefficient is τ(∞) = 3^(1/4) Γ(1/4)²/(2√π) ≈ 4.880199. This last extrapolation needs an extra assumption about motion beyond the neighborhood of the fold.

## Computing the coefficients without fitting trajectories

Work with the interior samples multiplied by radius, as in [17](../17-radial/). Use the inner product 4πh times the ordinary dot product. Write ξ = (x,b) = (r ∂F/∂w, r ∂V/∂w), φ = rV and I = ⟨φ,φ⟩. The solve for ξ is the differentiated stationary equation of [16](../16-profiles/). We compute Q″ by differencing slopes at offsets 0.000002 and 0.000001 and eliminating the leading squared-step error.

At fixed shape, the discrete charge is Ω I. Since dΩ/dw = c w/Ω with c = cos θ, the derivative of the steady force with respect to charge is 2Ωφ/(cI) in its second component. Projecting onto ξ gives Ω I′/(cI) = −w/Ω because Q′ = 0. This sets both the sign and magnitude of the charge term above.

The zero-growth matrix of 17 annihilates ξ at the fold. Differentiate its amplitude matrix with respect to λ² at zero. Let P project onto φ, and let L⁺ invert the phase operator L on the space perpendicular to φ and vanish on φ. The projected derivative gives

```text
μ = ⟨x,x⟩ + c⟨b,b⟩ + 4Ω²⟨b,L⁺b⟩ + (Ω dt)²⟨Pb,Pb⟩/c.
```

For the inverse term use the positive zero mode Lφ = 0. Write the solution of L(φg) = b − Pb as φ times g. Multiplying by φ and summing from the outside inward telescopes the neighboring differences. For the bond after node i let Sᵢ = Σ_{j>i} φⱼ(b − Pb)ⱼ. Then ⟨b,L⁺b⟩ = 4πh³ Σᵢ Sᵢ²/(φᵢ φᵢ₊₁), summing interior bonds. Using tail sums keeps the small outer contributions resolvable.

The [solver](fold.py) also computes the actual gap and growth rate on the other side of the fold, at Q★ + δ. At the smallest δ the half gap agreed with s within 10⁻⁶ relative error, and the independent growth calculation of 17 agreed with B δ^(1/4) within 0.02%. These checks test the linear calculation. The departure experiment tests the further assumption of a single slow coordinate.

## Reproduction and limits

Run `python run.py 20`. Each grid has its **own** minimum for adjacent-layer charge. It is 66.6778 on the main grid and 66.7967 at spacing 0.125 and time step 0.05. The grid shift is much larger than the smallest shortfall. The calculation tests a relative offset on each grid and cannot assign the continuum threshold to six decimal places.

[Times](times.csv) cover all six offsets on four grids. We halve just the time step, halve both steps, and separately move the outer radius to 320 with a quadratic damping layer from 240 to 320 reaching 0.6. The first three grids have a fixed vacuum boundary. The next-neighbor time update, simultaneous angular start and friction accounting are from 17. The largest sampled charge imbalance was below 0.003% of δ. `sink_at_unit` is the net signed charge absorbed through the first integer sample after crossing the small-change threshold.

[Samples](samples.csv) include every twentieth time unit and all first crossings at integer times. The previous column gives the amplitude one time unit before each sample, with the initial value repeated at zero. Run `python verify.py` to reconstruct each crossing by linear interpolation. We also timed drops of s/2, 2s and 50% of V₀. [21](../21-barrier/) tests what the same approximation predicts when two steady states exist.
