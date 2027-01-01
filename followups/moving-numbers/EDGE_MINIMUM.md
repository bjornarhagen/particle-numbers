# How many readings does a product need?

Experimental · [Two inputs](EDGE_PAIR.md) · [Reconstruction](edge_minimum.py) · [Rotation test](edge_rotations.py) · [Gain](EDGE_GAIN.md)

**For L real inputs on one ordered string assembly, exactly L fixed scalar linear measurements of its leading velocity jumps are necessary and sufficient.** The answer is just one number. The lower bound still holds if the decoder can do arbitrary nonlinear computation.

We assume the [finite strain jump](EDGE_PAIR.md), L ordered disjoint incoming slots, one common fixed 0<δ<π/2, and angles θᵢ=δMᵢ for ordinary signed areas |Mᵢ|≤1. The lower bound needs only a small open box of positive areas reaching arbitrarily close to zero. The sensor receives only linear combinations of this one front vector. Parallel arms at different couplings, adaptive measurements, other parts of the field and finite input alphabets are separate problems.

## Enough readings

Change known signs by setting Zᵢ=(−1)ⁱJᵢ for indices 0 through L. The [front transport](EDGE_PAIR.md) applies to each successive plane. Thus

    Zᵢ = (∏_{j≤i} sin θⱼ) cos θᵢ₊₁   for 0≤i<L,
    Z_L = ∏_{j≤L} sin θⱼ.

The vector has unit norm. Observe Z₁ through Z_L. Write r₀=1 and rᵢ=‖(Zᵢ,…,Z_L)‖₂. Each rᵢ is the absolute product of the first i sines. If Z_L=0 the answer is zero. Otherwise successive ratios rᵢ/rᵢ₋₁ give |sin θᵢ|, and the terminal sign supplies the sign of the product. Taking inverse sines and dividing by δ recovers the required magnitudes.

## Why fewer cannot suffice

On the positive box these are ordinary angular coordinates on an open patch of the unit sphere in L+1 coordinates. In particular every sufficiently small motion on the sphere stays in the realizable set at an interior point. If the observation matrix has fewer than L rows, its kernel contains a plane. Rotate in that plane, leaving its orthogonal complement fixed. All measured numbers remain constant. For exact decoding the true product must have zero derivative in that rotation direction at every point of the patch. This uses no differentiability of the decoder.

Write K for the nonzero skew matrix generating the rotation, so the velocity is KZ. First let θ_L tend to zero keeping all earlier angles strictly positive. This coordinate chart stays regular up to that face. There the derivative of the product of angles is the product of earlier angles times the angular velocity of θ_L. As Z_L is the earlier sine product times sin θ_L, we obtain (KZ)_L=0 on an open patch of the equator. That patch spans its coordinate hyperplane. Hence the last row and column of K vanish. For L=1 this already finishes the proof.

Consequently Z_L remains fixed. In the interior divide the product of angles by Z_L. This gives the invariant candidate

    H_L = ∏ h(θᵢ),     h(t)=t/sin t,     h(0)=1.

At θ_L=0 the remaining skew block would now have to preserve H_{L−1}. We show this is impossible.

### A small symmetry lemma

On the positive angular box of an m-sphere, if the derivative of H_m in the direction KZ vanishes everywhere for a skew matrix K, then K=0.

For m=1 this follows from h′(t)>0, since sin t−t cos t has positive derivative t sin t. For m≥2 take the limit θ_m→0. The last factor has h′(0)=0. The other angles see only the upper left block of K on that face. By induction this block vanishes. All that can remain is mixing the last coordinate with a vector k in the preceding m coordinates. Use the convention

    (KZ)_m = k·(Z₀,…,Z_{m−1}),     (KZ)_{0:m−1}=−Z_m k.

Now hold θ_m=t and the first m−2 angles fixed strictly inside the box. Let θ_{m−1} tend to zero. Put ρ=‖(Z_{m−1},Z_m)‖. The first m−1 angular velocities stay bounded because their preceding sine products stay away from zero. The final angle is the polar angle of that last pair, so

    ρ θ̇_m = cos t (KZ)_m − sin t (KZ)_{m−1}.

Multiply the zero derivative of log H_m by ρ and take the limit. Only the final term can survive. Since h′(t)/h(t) and cos t are positive, the first m−1 entries of k annihilate every possible limiting prefix (Z₀,…,Z_{m−2}). Those prefixes span their space, also when m=2 where the sole prefix is (1). Thus only a rotation of the last two axes remains. This changes only θ_m, and h′(t)>0 rules it out. The induction proves the lemma and the measurement lower bound.

## What was checked

The reconstruction program covers 19,530 signed and zero cases of length one through six. The second program differentiates the angular map independently, builds the response to every coordinate-plane rotation, and tests numerical rank through seven inputs. The analytic argument handles arbitrary finite length.

This is a limitation of reading one particular representation. The [packet model](PACKET_SHEAR.md) has a different interaction law and supplies fresh blanks. In that model one final linear reading suffices.
