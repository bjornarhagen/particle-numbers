# 206 · Does an eight-step clock hide the final turn in our own wave?

[201](../201-movies/) gives two states A and B with identical density snapshots at times τ=jπ/8 under free Schrödinger evolution. Yet their initial windings differ by four. Here we use **the same two states** as initial positions of [156's](../156-persist/) damped nonlinear wave. A second-order equation also needs a velocity. We test two specific choices and predict opposite answers about whether the final turns differ.

## Two sets of initial data

Write θ=x/4 on the ring of length 8π. In order m=−3,−1,1,3 use the two sums

    U = (1+i)/10 Σ c_m exp(i m θ),
    A=(6,3,2,1),   B=(2,1,6,3).

The factor is 1/√50 times a common phase exp(iπ/4). Both models commute with this phase, which changes no winding or density. The common squared radius has mean one. With z=exp(iθ), the unscaled sums are z⁻³(2+z²)(3+z⁴) and z⁻³(2+z²)(1+3z⁴), so neither vanishes initially. The initial windings are −3 and +1.

Use

    u_tt + ½ u_t = u_xx + (1−|u|²)u,       u(0,x)=U,
    rest        u_t(0,x)=0,
    tangent     u_t(0,x)=i U_xx.

The second option matches the initial velocity in the free equation i ψ_t=−ψ_xx. This fixes the comparison clock τ=t/16, reproducing the phases exp(−i m² τ) in 201. One free clock step is then t=2π. This is a choice of comparison between two models. There is no assumption that the free clock determines the later nonlinear solution.

## Forecast after scouting

No wave should have a zero outside these open time intervals. Counts refer to simple spacetime zeros, with orientation (time,position).

| Launch | Window | Count and sign | Winding afterward | First .939 energy crossing |
|---|---|---|---:|---|
| A rest | (4.625,4.875) | four positive | +1 | |
| A rest | (5.375,5.75) | two negative | −1 | (16,17) |
| B rest | none | none | +1 | (7,8) |
| A tangent | (6.625,7) | two positive | −1 | |
| A tangent | (8.75,9.125) | two positive | +1 | (15,16) |
| B tangent | none | none | +1 | (8,9) |

All states are antiperiodic under θ↦θ+π. The evolution preserves this property, so zeros occur in simultaneous pairs with equal signs. At rest we have the further symmetry u(t,−x)=i conjugate(u(t,x)). Its fixed axes modulo the half-turn are θ=0 and θ=π/2. Every zero off those axes gives four simultaneous points of the same sign, as conjugation and reflection both reverse orientation. For A rest, expect the first event to miss the axes and the second to lie at θ=π/2 modulo π.

These are intervals for crossing the **sufficient energy bound** .939. An earlier time with no more zeros can precede that bound by many units. The proofs would also imply approach to the uniform twist in each final sector by [170](../170-settle/). The distinction between the two preparations would show the importance of specifying the second datum in our wave.

## What the free clock misses

In the free model neither state ever vanishes. For A, the coefficient of magnitude 6 equals the sum of all other magnitudes. A zero would require the other three terms to align against the largest. Agreement of the m=±1 terms needs exp(2iθ)=1, while opposition of the m=±3 terms needs exp(6iθ)=−1. These conditions contradict each other. For B the m=±1 terms would have to oppose and the m=±3 terms agree, again impossible. So the free windings stay −3 and +1 even between the aliased images.

As analytic checks compare the initial averages of the squared-radius acceleration for our nonlinear wave. Let μ_j=Σ mʲ |c_m|²/50. In either preparation, the initial acceleration of the mean density has a common contribution from the nonlinear force and the contribution −2μ₂/16 from the Laplacian. Damping contributes zero because the initial average density derivative vanishes. The tangent adds 2μ₄/256. Thus A minus B should be exactly −.48 at rest and −.18 with the tangent. The initial pointwise density derivative difference for the tangent should equal that in 201 at the given clock rate, −.64 sin(2θ), and should vanish at rest.

Next test the first aliased frame t=2π. Record I(θ)=|u(t,4θ)|² at θ=0 and θ₁=π−2 atan(1/2). Compare

    I_A(0) I_B(θ₁) − I_A(θ₁) I_B(0).

This removes any ambiguity from an unknown scale on each image. We expect the difference to be below −.1 for rest and above .1 for tangent. In the free model it is zero. Failure to separate these particular samples would leave open whether the complete images differ. The damping and the time order of the equation both change when moving between models, so the comparison cannot isolate a causal effect of the cubic.

To separate this mechanism, also keep the damped equation but delete the nonlinear term −|u|²u. The mode exponents are

    −1/4 ± √[(17−m²)/16].

The growing ±1 modes dominate asymptotically. Their initial data scale by the same nonzero growing coefficient for a given preparation. Indeed the initial speed divided by position is either zero or −i m²/16 and differs from the negative real exponent. Within ±1 the larger amplitude is on −1 for A and on +1 for B. Therefore at large times the winding is −1 for A and +1 for B in **both** preparations. This comparison concerns an unbounded linear equation. It has no stationary turn or nonlinear energy protection. If the nonlinear tangent forecast holds, removing just the cubic will have changed A's final winding.

## Pilot used to choose the windows and checks

For all four launches use the centered recurrence of 156 at n=128,512 sites beginning at x=0, step Δ=5.12/n until time 30. The older layer is U−ΔV+Δ²[ΔₓU+f(U)−V/2]/2 with V the chosen velocity and Δₓ the centered second difference. Use unrotated modes normalized by √50 and exact-in-form Fourier velocities. At each tick round the sum of principal cyclic angle differences divided by 2π. Estimate energy by centered velocity, forward spatial difference, nodal potential and rectangular spatial weights. This was a short binary64 scouting run.

The two grids agreed on changes of +4,−2 for A rest and +2,+2 for A tangent. At n=512 the jump ticks were 4.74,5.57 and 6.79,8.95. B had no recorded change. The first energy readings below .939 were at 16.06,7.98,15.38,8.20 for A rest, B rest, A tangent and B tangent respectively. At the four jump ticks nearest sampled minima under .025 appeared at indices (104,152,360,408), (128,384), (199,455) and (91,347), with matching signs of the centered Jacobians. We also inspected axis density differences at 6.28,12.57,18.85 and eight evenly spaced samples at 6.28. The latter suggested comparing near θ=0 and θ=3π/4 on the first clock step. We use the rational chart point θ₁ close to the latter. No pilot result certifies anything about the continuum.

## Required exact certificates

Use the full error analysis and characteristic estimates of [203](../203-packet/PLAN.md) and [156](../156-persist/PLAN.md). Use 16 steps per unit, local variable σ=16t−(j−1) on step j, polynomial degree 16, every **odd** mode from −127 through 127, coefficient denominator S=5·2⁸⁰. The exact initial coefficient at mode m has value (1+i)c_m S/10 before division by S. Set its first time coefficient to zero at rest or −i m²/256 times this integer in the tangent case. These have Gaussian integer coordinates.

All omitted even modes vanish identically under cubic convolution. Form the complete density product with even modes from −254 through 254, then its product with the field, keeping odd modes from −381 through 381 and all time degrees through 48. Use exactly the residual R[j,m] from 203, with ties toward positive infinity in each coordinate. Preserve continuity and the first time derivative at joins. Require U≤36, λ⁺<128 and Y<1/4096 on every step by the 156 recursion with initial Y=0 and upward rounding to multiples of 2⁻¹²⁸. Use e=5Y as the field error and D=596e+e/4+20ΣI_j as the derivative error. This uses at most 382 spatial frequencies in the residual, fewer than 20².

Apply the chart exclusions and orientations in 203 with the predicted windows, which are aligned with the full steps. A chart interval spanning a whole step may certify orientation only if its closed time interval lies inside the corresponding closed window. Adjacent nonwindow steps must exclude both endpoints. Keep the same center tests, error extensions, tie rule, split directions and depth limits as in 203. Antiperiodicity permits covering θ from 0 to π with just charts 0 and 1.

For A rest independently exclude θ=0 in both windows and θ=π/2 in the first. Use the same center test with zero angular width, with at most 20 time bisections.

Test winding at times 5 and 6 for A rest, 8 and 10 for A tangent, and at the first protected integer for every launch. Use the [203 polygon rule](../203-packet/PLAN.md#count-turns-away-from-the-windows) on the full circle with 512 intervals per chart, exact distance to every segment and a second derivative allowance. Check conjugation alone and conjugation with reflection. Require every segment protected. The signed sum in each window is the winding change, by the local degree theorem in the time-space orientation. Exclusions outside the windows and a strict sign at every possible zero inside give a finite number of simple zeros, all with that sign in each window. This fixes the exact **count**, even with simultaneous events. The symmetry determines simultaneity only after this count and the indicated axis exclusions. In particular two pairs of axial events could otherwise also contribute four.

At each integer time 7 through 20 compute J as in 156. Put r=ceil(S√J). The energy of the actual field obeys the bounds

    4π₋ max(0,(r−1)/S−6Y)² ≤ E ≤ 4π₊ (r/S+6Y)²

by both triangle inequalities. Use π₋=3.14159, π₊=3.14160 checked by the alternating arctangent series and Machin's identity. Stop on the first upper bound below .939 or at time 20. A preceding integer lower bound strictly above .939 and the monotonicity of energy would bracket the first time at the threshold. Require the upper bound for protection beyond that step even if a bracket is inconclusive.

Evaluate the clock samples in step 101 using the rational reference at 2π₋. In each component of each sample add an error allowance e+32(π₊−π₋) M₁₀, where M₁₀ bounds |∂σ w|. Enclose both squared radii, then their product difference, by interval arithmetic.

## Records and rejection

Store each step's density bounds, integrated residual, Y and derivative allowance in `steps.csv`, chart and axis counts in `boxes.csv`, polygon checks in `polygons.csv`, energy intervals in `endpoints.csv` and comparisons in `controls.csv`. Use integer or rational arithmetic throughout. Keep the deterministic recipe for the polynomial rather than its large list of coefficients. A full independent check regenerates the polynomial in memory with the driver builder, then verifies every coefficient by the complete bivariate residual, including its rounding inequalities, both tail ranges, all joins and the exact initial data. These constraints specify each coefficient uniquely. Verify the bounds, rectangles, controls and segment tests independently. A fast pass may rely on saved residual, chart, polygon and terminal inputs. Require full replay for certification.

Retain every failed forecast and any inconclusive check. An unresolved sign withdraws the corresponding claim. An unresolved polygon or chart leaves affected zero counts open. Neither these four trajectories nor free clock aliasing establishes a reconstruction theorem for a nonlinear wave.
