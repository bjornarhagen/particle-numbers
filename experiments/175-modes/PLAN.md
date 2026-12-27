# 175 · Can the ring's response tell which way it turns?

A standing twist can have either orientation. Ask separately what its small oscillations reveal, what a deliberate perturbation reveals, and what survives on our finite grid.

The measured quantity here is the **present** winding. [170](../170-settle/) and [173](../173-arch/) give conditions under which this also fixes the future winding in the continuum. Those conditions are separate inputs. Preparing rotated copies of a checkpoint and reading their radii would require access that a short history of a binary mask does not provide.

## Two branches with the same ambiguity

Set κ=2πm/L, ρ²=1−κ²>0 and Q=ρ exp(iκx), up to a constant phase. For the continuum equation of 170, write u=exp(iκx)(ρ+a+ib) with real a,b. To first order,

    a_tt+γa_t = a_xx−2κb_x−2ρ²a,
    b_tt+γb_t = b_xx+2κa_x.

On the pair a=A cos(qx), b=B sin(qx), q=2πj/L≠0, the restoring matrix is

    H = [[q²+2ρ², 2κq], [2κq, q²]].

The other quadrature reverses the off-diagonal sign. At q=0 use constant a,b and the diagonal matrix. The two eigenvalues and the temporal exponents are

    λ± = q²+ρ² ± √(ρ⁴+4κ²q²),
    s = −γ/2 ± √(γ²/4−λ).

These are two polarizations, mixed at κq≠0. Negative λ gives growth. A small positive λ can correspond to **two real decay rates**. Inferring λ in this case would require decay measurements. A list of oscillation frequencies alone need not contain both branches.

The trace determines |m| at known L,q by κ²=1+q²−(λ₊+λ₋)/2. The spectrum is unchanged by κ↦−κ and q↦−q. More generally a solution and its conjugate give the same radius at all times, even in the nonlinear model. Passive radius measurements alone have an exact sign ambiguity. It matters whether an experiment also fixes an orientation by the way the signal is prepared.

### A connection with an existing physical model

[Altman et al., equations 3–5](https://arxiv.org/pdf/cond-mat/0411047#page=2) study an order parameter near the superfluid to Mott insulator transition of lattice bosons. Their continuum equation in one spatial coordinate becomes our **undamped** equation on writing ψ=ξ⁻¹u, x_original=ξx and t_original=ξt in their units. At commensurate filling μ=0, pξ=κ, their long-wave squared sound speed is

    (1−3κ²)/(1−κ²).

This is exactly the limit of λ₋/q² at q→0. This limit treats q as continuous. Only discrete q occur at fixed L. Their μ-dependent directional term vanishes at μ=0. It need not vanish at other fillings. Our γ>0 equation adds drag. At fixed γ, positive limiting squared speed and sufficiently small nonzero q, the slow exponent is −λ₋/γ to leading order. There is then no oscillation of that branch.

This identifies shared equations and a testable limit. The lattice, the assumptions behind that effective physical description, and access to experimental observables are independent issues. The authors [explain on pages 3–4](https://arxiv.org/pdf/cond-mat/0411047#page=3) how quantum tunneling can permit current decay below the mean-field threshold, with stronger broadening in low dimensions. Our classical equation cannot establish permanent currents in a gas of atoms. There is no fit to an atomic spectrum or identification with a measured speed.

## What three radius readings at one site can tell us

Start three copies of a stationary twist at rest. Add phase 0, +η sin(qx) or −η sin(qx), q=2πj/L>0. All three have winding m and identical initial radius ρ. At x=0 the two perturbed phase gradients are κ±ηq. Their radial accelerations are

    R± = ρ[1−ρ²−(κ±ηq)²].

This follows by taking the real component of the wave equation in the local frame. With R₀ the unperturbed acceleration, the signed response is

    κ = ηq (R₋−R₊)/[2(2R₀−R₊−R₋)].

A common positive gain cancels. The preparation uses a known spatial orientation and a known phase convention. Reversing those labels reverses the answer. No inference about an arbitrary field from this one site is intended.

### One tick on a sampled twist

Use the [115 update](../115-protect/PLAN.md#the-recurrence) on n sites. Sample Q_l=ρ exp(iφ+i k l) with k=2πm/n, |m|<n/2, 0<ρ≤1. This grid calculation only requires constant radius and constant phase increments. We do not require a discrete equilibrium.

Use three preparations at a chosen site a. Multiply the profile by exp(i b η sin(2πj(l−a)/n)) for b=0,±1. Set the previous layer equal to this modified current layer each time. This is a separate test of a stored displacement. Use h=1/16, d=1/40, γ=3/50, g=γd/2, β=d²/(1+g), τ=β/h² and η=π/4. The phase changes at the neighbors are ±bδ with δ=η sin(2πj/n).

At the observed site the new value is an exactly real multiple of the input there by the symmetry of the two neighbors. The multiple is positive since 1−4τ>0. Therefore the **radius** after this tick is

    r_b = ρ[1+β(1−ρ²)+2τ(cos(k+bδ)−1)].

Record

    D = (r₋−r₊)/sin δ = 4ρτ sin k,
    C = (2r₀−r₊−r₋)/(1−cos δ) = 4ρτ cos k,
    m_read = n atan2(D,C)/(2π).

The sign is read in a calibrated convention and a common unknown positive gain again cancels. This is an exact formula for the winding of the **original** sampled polygon. The probe polygons can fail to retain its winding when the original step approaches π. The sensor reads data prepared using the original phase pattern. It has no direct application to short binary histories.

If each reading has independent absolute error at most ε, then the error in the vector (C,D) is bounded by

    E = ε √[(4/(1−cos δ))² + (2/sin δ)²].

The distance from the true vector to either boundary ray of its rounding sector is 4ρτ sin(π/n). When E is smaller, nearest-integer recovery is guaranteed. This is a sufficient test. At equality or above, compute all eight sign choices of the errors and retain actual misses. A missed guarantee need not mean a misread integer.

## Predictions and controls

* Save `branches.csv` for (L,γ)=(8π,1/2), m=0,±1,±3 and (216,160), m=0,±1,±2,±3. Take j=0,±1,±2,±4,±8. Check the two restoring eigenvalues and four temporal roots against the linear system. Test recovery of |m| without its sign and the continuum acceleration formula with η=π/4 at every j>0. At L=8π and j=1 predict critical damping of the lower mode at m=0, overdamping at m=±1 and growth at m=±3. Check the algebra of the long-wave limit. For a control on the comparison to Altman et al. use ξ=1, p=1/4, μ=1/2 in their equation 5. Predict unequal positive frequency slopes for opposite directions from the directional term.

* Save `observations.csv` for the following pure twists using φ=1/3 at site a=0. Use n=32,137,576,1152. At each n take m=0,±1,±3, ±floor(n/4) and ±floor((n−1)/2), at ρ=1 and 1/2. Test j=1 and floor(n/4). Predict every rounded integer correct. A second implementation should verify the sensor formulas independently of the update.

* Save `robustness.csv` for all pure sampled twists at ε=10⁻¹⁰,10⁻⁸,10⁻⁵,10⁻³. Predict full protection at the two smallest errors for the higher probe frequency, and even at 10⁻⁵ there. Predict at least one corner misread at j=1 and ε=10⁻⁸ at n=1152. Do not replace misreads by the known target.

* In `controls.csv` verify exact passive ambiguity by conjugation. Test the active reading on n=32, m=±3, ρ=1, j=8. Reversing the ± labels should reverse the detected winding. Dropping the cubic force from the first tick should retain recovery and dropping spatial coupling should erase it. Sampling m=35 on that same grid should give 3, exposing an alias. For a nonuniform counterexample at n=32 use unit radius, zero phase at sites 31,0,1 and phases 2π(l−1)/30 for l=2,…,30. Compare with a constant. Both should give identical radius readings at site 0 despite different winding.

* Also include in `observations.csv` the two [160 checkpoints](../160-binary/trials.csv) on 72 forward blocks from case 156, M=1 and 2. Recompute those profiles at time 24 from their [mask](../160-binary/masks.csv) and verify their recorded polygon winding and radius before probing. Use each displacement with the reset and probe settings above. Test sites a=0,n/4,n/2,3n/4 independently, at both frequencies. Predict every local reading rounds to the actual winding. This last forecast deliberately applies a uniform-twist diagnostic to finite, generally nonuniform waves. Compare the spread and any misses to the local phase increments of the two adjacent edges. Even agreement at every chosen site would not establish a general theorem or permanence.
