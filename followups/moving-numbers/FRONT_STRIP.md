# Finite averages can replace the ideal first jump

Experimental · [Equations](TRAVELLING.md) · [Front](EDGE_PAIR.md) · [Full reader](FULL_FRONT.md) · [Bounds](front_strip.py) · [Energy checks](strip_checks.py) · [Field test](STRIP_FIELD.md)

**A single finite average on each of L+1 velocities can recover a rounded product of L bounded integers, even with a continuously differentiable carrier.** The window can be imperfectly located, provided all channels share one averaging rule and stay in the stated interval. The price is severe. This is a sufficient bound for the model, without a physical measuring device.

## Inputs and observation

Use the [reciprocal wave equations](TRAVELLING.md) with speed one, δ=ε/4=15π/16<3. Let φ(t)=16t²(1−t)² on the unit interval, zero outside. An input xⱼ of magnitude at most one launches gⱼ(z)=xⱼ φ(z−2j+2). The area is 8xⱼ/15 so the angle is πxⱼ/2. More generally the proof allows any C¹ pulse in that slot with the same area, |gⱼ|≤1 and |gⱼ′|≤4. We deliberately choose these units to reach a quarter turn.

Use the [jump carrier](EDGE_PAIR.md), or the C¹ carrier f(s)=φ(2s)−φ(2s−1). At launch p₀=q₀=f(−x). Choose u₀ as its compact spatial antiderivative. All higher u fields and their velocities start at zero, while vⱼ=gⱼ and ∂t vⱼ=gⱼ′. Use the [finite-coupling continuation](EDGE_PAIR.md) for this fixed ε. The older small-coupling bound does not apply. Both carriers have zero area and finite energy. In the C¹ case the incident carrier energy is 128/315, and the prescribed input pulses contribute (512/105)Σ xⱼ². Unlike a sharper and sharper launch, this smooth preparation is fixed as the desired accuracy changes.

At time L observe p at x=L−s with s between w/2 and w. Require 0<w≤1/(1000L). Use the same probability measure on this interval for every channel. This includes ordinary uniform averaging and unknown common nonuniform sensitivity. Let H=max_{0≤s≤w}|f(s)|. On the observation interval f≥H/R₀, where R₀=1 for the jump and R₀=4 for the C¹ carrier. In the latter case H=64w²(1−2w)². Normalization removes the unknown common mean height. An extra positive launch scale would require a corresponding lower bound on the received amplitude to budget absolute noise.

## A uniform estimate in the complete equations

Let s=t−x and z=t+x, and use the strip 0≤s≤w, 0≤z≤2L. Write R=(p+q)/2 and S=(q−p)/2. At z=0 the incoming values are R=f(s)e₀, v=0. At s=0 take u=0, S=0 and v=g(z). These are traces from the free regions by finite propagation. In particular before the first slot, z<0, the carrier is free. Use one-sided values at a jump. Define the skew matrix A(v) by (A(v)y)ᵢ=−vᵢ yᵢ₋₁+vᵢ₊₁ yᵢ₊₁, with absent entries dropped.

Let W′(z)=δA(g)W(z), W(0)=e₀. Then ‖W‖₂=1. At z≥2L−1 this is the ideal ordered [jump vector](EDGE_MINIMUM.md), with its original signs J. We claim

    ‖p(s,z)−f(s)W(z)‖₂ ≤ 400 L w H.

The constants are independent of the number of components. Use Euclidean norms for u,R,S, and the maximum component for v and g. The characteristic equations are

    ∂z Rᵢ = δ(−vᵢ qᵢ₋₁+pᵢ₊₁vᵢ₊₁−uᵢ₊₁∂t vᵢ₊₁),
    ∂s Sᵢ = δ( vᵢ qᵢ₋₁+pᵢ₊₁vᵢ₊₁−uᵢ₊₁∂t vᵢ₊₁),
    ∂s uᵢ = −Rᵢ−2δ uᵢ₊₁ vᵢ₊₁,       ∂s∂z vⱼ = δ uⱼ qⱼ₋₁.

Temporarily bound ‖R‖≤2H, ‖S‖≤H and ‖u‖≤4wH. Thus ‖p‖ and ‖q‖ are at most 3H. Integrating the last equation gives

    |v−g|∞ ≤ 72 L w² H² ≤ 0.072w,
    |∂t v|∞ ≤ 4+36w(2L+w)H² < 5.

In particular |v|∞≤1.001. Integration in s now gives ‖u‖≤(2+6·1.001·4w)wH<4wH and ‖S‖≤3(2·1.001·3+4w·5)wH<19wH.

In the R equation, keep δA(g) acting on the error R−fW. Its propagator is orthogonal. Each shift of a vector by one index has norm at most one. The remaining source has norm at most

    3(2·0.072·2 + 2·1.001·19 + 4·5) w H.

Integration over length at most 2L gives ‖R−fW‖<350LwH, strictly improving the assumed bound on R. The improved estimates close by continuity on nested rectangles from the free boundaries. For the jump use the one-sided strip. Subtracting S proves the claim. The calculation never discards the change in the sender waves.

## What the instrument needs

After changing signs to Zᵢ=(−1)ⁱJᵢ, the average is a positive multiple of the same unit vector plus a disturbance. Let η be the Euclidean measurement error added to the average. Clip the first component below at zero and normalize the vector to unit length. When E=R₀(400Lw+η/H)<1 the result is nonzero and within distance 2E of Z. Indeed clipping cannot increase the error from the target, and normalization changes length by at most the original error after division by the unknown positive mean height.

Use the [full hemisphere reader](FULL_FRONT.md). For any G≥max(1,√(L/2)) the real product error is at most 2GE. For integers mⱼ in [−N,N] with N≥1, prepare xⱼ=mⱼ/N, multiply the result by N^L and round. One sufficient choice is

    w = 1/(6400 R₀ L G N^L),       η ≤ H/(16 R₀ G N^L).

This gives absolute error at most 1/4 before rounding. For L=2, N=2, G=1 the jump permits w≈1.95×10⁻⁵ and η≈0.0156. The smooth carrier permits w≈4.88×10⁻⁶ and η≈5.96×10⁻¹². For eight factors at N=2, G=2 the smooth tolerance falls to about 1.78×10⁻¹⁹.

For a uniform window, an L² error at most η√(w/2) on the vector field inside the window suffices by Cauchy–Schwarz. Using [the sharp gain](QUARTER_GAIN.md) permits G=max(1,2√L/π) as well. The displayed rounded examples retain the conservative choice above.

These conservative guarantees assume a clock, exact propagation speeds and coupling, a common normalized aperture and simultaneous access to all velocities. Resolving an integer product on the scale N^L is costly even if the ideal normalized product is stable. The arithmetic of normalization, angular decoding and final rounding remains in the observer.
