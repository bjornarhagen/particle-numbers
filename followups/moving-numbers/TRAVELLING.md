# When the detector can travel

Experimental continuum model · [Stationary detector](RECORDER.md) · [Simulation](travelling.py) · [Separate solver](travelling_check.py) · [Cost and speed](RESOLUTION.md)

**The first wave can keep its shape and acquire a factor from each later encounter, to leading order in a weak coupling.** Here the detector has its own wave energy. Its outgoing motion supplies the next interaction, with all inputs prepared initially and no intervention between them.

The error estimate below is for a designed continuous system on a bounded time interval. The leading product is an approximation. A calibrated last rounding can still be exact for bounded integer inputs, with a very large price in resolution.

## Evolution

Use the real line, unit propagation speeds and dimensionless fields. There are L+1 displacements u₀ through u_L and L more displacements v₁ through v_L. Write

    pᵢ = −∂ₜuᵢ
    qᵢ = ∂ₓuᵢ − εuᵢ₊₁vᵢ₊₁      (i<L),      q_L = ∂ₓu_L.

Use ordinary unit inertia and energy density

    ½ Σᵢ (pᵢ²+qᵢ²) + ½ Σⱼ ((∂ₜvⱼ)²+(∂ₓvⱼ)²).

This is a sum of squares. Varying the displacement energy gives

    ∂ₜₜuᵢ = ∂ₓqᵢ + εvᵢqᵢ₋₁,      ∂ₜₜvⱼ = ∂ₓₓvⱼ + εuⱼqⱼ₋₁.

Drop nonexistent terms. Multiplying by the velocities and differentiating the squares cancels the interaction terms. What remains is the spatial derivative of Σ uᵢ,ₜ qᵢ + Σ vⱼ,ₜ vⱼ,ₓ. Hence total energy is conserved for the localized launches. These same equations change the source waves. The coupling explicitly contains a product.

Choose T=L≥1. Start with p₀=q₀=f supported in [−1,0]. Choose u₀ as an antiderivative. Other u fields and velocities start at zero. Start vⱼ=gⱼ and ∂ₜvⱼ=gⱼ′, where gⱼ is supported in [2j−2,2j−1]. Thus f travels right and the other inputs initially travel left. Let f,gⱼ be continuously differentiable with magnitude ≤1 and |gⱼ′|≤4. Take 0<ε≤1/(16T²).

## The moving result

At T, for every −1≤ξ≤0,

    p_L(T+ξ,T) = (−ε/4)^L f(ξ) Πⱼ ∫gⱼ + error
    |error| ≤ 80 ε² T⁴ (4εT)^L.

The same estimate holds for q_L. The signs come from defining p as negative velocity. It is the physical velocity with reversed sign that the simulation reads.

First keep only the forward forcing by the prescribed free waves gⱼ(x+t). Put a bar on this comparison solution. Omit the reaction term in the equation for q. For Rᵢ=(pᵢ+qᵢ)/2 and Sᵢ=(qᵢ−pᵢ)/2 the comparison equations transport R to the right and S to the left with respective sources −εgᵢ q̄ᵢ₋₁/2 and +εgᵢ q̄ᵢ₋₁/2.

Along x=ξ+t the next wave is sampled at ξ+2t. The previous rightward component has finished its encounter there because the left input supports are ordered. The previous leftward component is zero because its source and its entire past characteristic carry a factor gᵢ₋₁(ξ+2t), now zero. Each rightward encounter therefore multiplies the preceding result by −(ε/4)∫gᵢ. The factor 1/4 comes from splitting the two directions and the relative speed of two. At T the last leftward component also vanishes on the stated interval. This proves the comparison formula.

## Bounding the reactions

Set r=4εT and c=T(2+5T). Temporarily assume |pᵢ|, |qᵢ| ≤ 2rⁱ, |vⱼ|≤2 and |∂ₜvⱼ|≤5. For i≥1 this gives |uᵢ|≤2Trⁱ. The characteristic equations follow directly from

    ∂ₜpᵢ = −∂ₓqᵢ − εvᵢqᵢ₋₁
    ∂ₜqᵢ = −∂ₓpᵢ − ε∂ₜ(uᵢ₊₁vᵢ₊₁).

Integrating the two directions and adding absolute bounds gives, after division by 2rⁱ, an upper bound 1/2 + εcr. For i=0 the half comes from the initial data. At later stages it comes from the previous wave, with 2εT/r=1/2. The last term is at most 7/64. The force on vⱼ has magnitude at most 4εT r^(2j−1). The forced wave formula gives

    |vⱼ − gⱼ(x+t)| ≤ 2εT³ r^(2j−1)
    |∂ₜvⱼ − gⱼ′(x+t)| ≤ 4εT² r^(2j−1).

These also improve the assumed bounds strictly, since r≤1/(4T). Continuity closes the estimates. The first-order system for p,q,uᵢ (i≥1), v, vₜ and vₓ has constant transport speeds and polynomial local sources. The characteristic integral equations give local existence by contraction on bounded sets. The spatial derivatives vₓ obey the same bound as vₜ. Boundedness of these variables permits continuation through T. The fields can also be recovered by integration of their velocities. Differentiating the initial strain identities in time verifies consistency.

For the difference from the comparison solution let dᵢ bound the larger supremum error in pᵢ and qᵢ divided by 2rⁱ. Integrating the previous equations, splitting vq−gq̄ into (v−g)q+g(q−q̄), gives

    d₀ ≤ εcr
    dᵢ ≤ dᵢ₋₁/4 + εT³ r^(2i−1)/2 + εcr.

The last two terms sum to at most 30ε²T⁴. The geometric sum bounds dᵢ by 40ε²T⁴. Multiplying back gives the claimed error. This bound is conservative.

## Numerical challenges

Use φ(s)=16s²(1−s)² inside [0,1], zero outside. Send φ(−x) from the left and translated copies of φ from the right. Divide out the predicted coupling and pulse integrals. The expected area in this normalization is 1.

| Stages | ε | Mesh per unit | Normalized area |
|---|---:|---:|---:|
| 1 | 1/16 | 128 | 1.0000852 |
| 2 | 1/16 | 128 | 1.0000253 |
| 3 | 1/16 | 128 | 1.0000118 |
| 2, reversed arrival order | 1/16 | 128 | 0.0000334 |

The first solver splits a step into unit-speed shifts, displacement updates and rotations of the triples (qᵢ₋₁,pᵢ,vᵢ,ₜ) at fixed displacements. Each part preserves the discrete sum of the energy squares. For two stages the separate centered-difference Runge–Kutta solver gives 0.9994954 and the opposite sign for a reversed input sign. Refining from 32 to 128 cells per unit reduces the discrepancy. Both sampled grids are padded so wraparound does not reach the test. Numerical energy preservation alone would not prove convergence.

The [subsequent audit](CALIBRATION.md) proves the exact reversed-order response is zero. The small residual in this table comes from the numerical approximation.

The two- and three-stage runs at 1/16 deliberately exceed the theorem's coupling range. They test the mechanism and timing. They are not certified examples of the [integer guarantee](RESOLUTION.md). Reversing the order also violates the preparation assumptions. This is a model of coupled waves. It leaves open a material implementation, tolerance to other kinds of noise and a competitive method of computation.
