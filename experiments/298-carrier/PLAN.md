# 298 · Can two rotating clouds hide different turn counts?

In [09](../09-turns/) the brighter radius changed when the preparation changed the turn count. [11](../11-phase/) matched several initial measurements while keeping winding zero. Here we change the winding itself. We use the undamped two-field equations of [04](../04-core/) in three spatial dimensions, with g=9/2. The calculations concern initial data and time derivatives of solutions. We assume no steady state or long lifetime.

**Prediction.** Three and four turns can give identical starting brightness, charge and energy density at every point. Even the first three time derivatives of brightness projected down the axis can agree. In the family below the fourth derivative of total brightness separates them. One local current measurement with a brightness calibration does better still.

## Two separated tubes

Use cylindrical coordinates ρ,θ,z and h(x)=max(1−x²,0)⁸. Define

    A = (ρ/3)⁴ h(ρ−3) h(|z|−2) / 4,       σ = sign(z).
    u = 1,    u_t = 0,     v = A exp(iS),    v_t = iωv,
    S = σ[nθ + p log(ρ/3)],       ω = 3/4.

Set v to zero outside the two tubes. They stay away from both ρ=0 and z=0 at launch. The cutoff is C⁷ and the needed spatial derivatives vanish at the edges. The upper tube has integer winding n on each positive circular slice, the lower tube −n. The real radial phase coefficient p has no winding. For the main example exchange (n,p)=(3,4) and (4,3). Neither label is selected by the wave. Preparation supplies both numbers.

Let I=|v|², q=Im(conj(v)v_t), H=∫I d³x and Q=∫q d³x. All integrals use the whole space unless specified. At launch I=A², q=ωI and the phase gradient has squared length s/ρ² where s=n²+p². Consequently the full energy density

    (ω² I + |∇A|² + sI/ρ²)/2 + I/2 + 4I²

is the same pointwise for every pair at fixed s. The canonical momentum density in the convention of [11](../11-phase/phase.py) is Re(conj(v_t)∇v)=ωI∇S at launch. Each total linear momentum vanishes by azimuthal symmetry and the lack of a z component. The horizontal angular momenta vanish by symmetry. The two vertical angular momenta are ±nQ/2. They cancel too.

The phase current j=Im(conj(v)∇v) points differently. A resolved azimuthal component **ρ j_θ/I** in the upper tube gives the signed integer n at any positive point. Its magnitude alone as a three-component vector gives |j|=√s I/ρ, which hides the label. Measuring current includes measuring a spatial derivative. Counting turns and deciding whether an integer is prime remain separate operations.

## What does a camera miss?

Use the exact equations

    u_tt = Δu + (1−|u|²−gI)u,
    v_tt = (Δ+P)v,        P = g(1−|u|²)−1−16I.

Write L=Δ+P at launch. Primes below denote time derivatives at launch. We have u′′=−gI, I′=P′=0 and

    Lv = exp(iS)(W+iT),
    W = ΔA + (P−s/ρ²)A,        T = 2σp A_ρ/ρ.

Indeed ΔS=0 inside each tube. Thus v′′′=iωLv and v⁽⁴⁾=L²v+P′′v with P′′=2g²I−16I′′. Differentiating gives

    q′ = div j = A T,
    I′′ = 2ω² I + 2 A W,
    I′′′ = 4ω A T.

The first two brightness derivatives match pointwise at fixed s. The third is odd in z. Therefore every pixel of the projection ∫ I(x,y,z,t) dz agrees through order three. This uses an intensity sum through both tubes with equal weight. With depth resolution, at ρ=3,z=2 one already has q′/I=8p/9 and I′′′/I=8p/3. The known envelope and I′′/I there give s, so either extra derivative gives |n| without prior knowledge of p. The sign remains unresolved by these readings.

For the total brightness, self-adjointness of L gives ∫ Re(conj(v)L²v)=∫|Lv|² by integration by parts. Thus

    H′′ = 2ω² H + 2∫ A W,
    H⁽⁴⁾ = 8∫ W² + 8ω²∫ A W + 2∫ P′′I + 32p² C,
    C = ∫ (A_ρ/ρ)² > 0.

At fixed s only the last term changes. Within this family **H′′ and H⁽⁴⁾ determine |n|**. Calibrate the common envelope, ω and equation. The coefficient of s in H′′ is −2∫ I/ρ² < 0. With s fixed the coefficient of p² in H⁽⁴⁾ is positive. Subtract p² from s to recover n². For the pair with three and four turns predict H⁽⁴⁾ at three exceeds its value at four by exactly 224C. Measuring a fourth derivative requires time information. There is no lower bound here on how much two finite-time exposures must differ.

Even a whole projected movie cannot decide the sign on this family. Reflect z to −z. This changes (n,p) to (−n,−p) and leaves the projection unchanged. The equations respect that reflection over the common lifetime of the solutions.

## Tests before scoring

Use the pairs (3,4), (5,12), (7,24), (13,15), (19,49), their exchanges and all independent signs. Add (0,5), (5,0), (3,0), (4,0) with all distinct signs. This gives 48 preparations. No numerical pilot. Parameters were chosen to match s by hand. Use standard Python, exact rational arithmetic and divide all volume integrals by the common factor 4π for two tubes and one azimuthal integration.

1. In `clouds.csv` save n,p, H/(4π), E/H, H′′/H, H⁽⁴⁾/H, and q′/I, I′′/I, I′′′/I, ρ j_θ/I at ρ=3,z=2. Require exact agreement of the energy ratio and second derivative at fixed s. Recover n² from the two integrated derivatives and independently from the local derivatives. Require exact answers for all 48 cases and the correct sign from the local current. Check the upper and lower third derivatives cancel.
2. In `controls.csv` compare each of the five positive pairs with its exchange, and (0,5) with (5,0). Predict the normalized fourth-derivative difference is positive and equals 32(p²−n²)C/H for every pair. Check all sign changes internally. For (3,0) against (4,0) predict that the higher winding decreases H′′. For (3,4) against (4,0) predict it increases H′′. Both controls change s.
3. To test the role of equal weighting, combine the upper and lower center readings of I′′′ with weights 3 and 1 and divide by the correspondingly weighted brightness. Predict 4p/3. The dark center between the rings has no local phase or normalized current. Include the unequal and equal weight tests in the checks.

Use `carrier.py` to integrate products of separate radial and vertical polynomials. Independently in `check.py` expand spatial derivatives in powers of ρ, ρ−3, z−2 and the two cutoff factors. In particular compute the fourth derivative of brightness **before integrating**, including Re(conj(v)L²v). Compare exact ratios in the tables. Reject every failed prediction separately. Report missing cases or disagreements. The symbolic equalities depend on the launch family, ideal calibration and continuum derivatives. No numerical time evolution or hardware is being tested.
