# 314 · Can the nonlinear ring check a sum at one time?

Take three supplied arrows with unknown integer windings a,b,c around the [156](../156-persist/) ring. We want one bit answering **a+b=c**. The counts may be zero, repeated or negative. No order is assumed. We do not receive their numerical values.

**Prediction.** Prepare eight versions of the same superposition with different constant phase shifts. The spatial mean at time 1/16, combined across those eight launches, has a fixed positive gap for the sum test at arbitrarily high counts. Even an exposure spread over [1/20,1/16] works. The detector must preserve the phase of the mean across launches. The preparation and the full spatial integral carry substantial costs.

## Eight releases

Use x modulo 8π, θ=x/4. The supplied waves are

    A = exp(i(aθ+α))/3,   B = exp(i(bθ+β))/3,   C = exp(i(cθ+γ))/3.

Their three phase offsets are unknown and fixed. Launch

    u_tt+u_t/2 = u_xx+(1−|u|²)u,   u(0)=F=sA+rB+zC,   u_t(0)=−F/4

for all signs s,r=±1 and z=1,i. Let M(s,r,z) be the complex spatial mean of u at the selected time. Form

    P(M) = Σ_{s,r} s r [M(s,r,1)+i M(s,r,i)] / 8.

The sum of the absolute weights is one. This combination kills all linear terms. Applied to |F|²F the signs leave the products using all three input arrows once. The two z settings kill the terms proportional to z and keep exactly 2AB conj(C). Its spatial mean vanishes unless a+b=c, in which case it is (2/27) exp(i(α+β−γ)). The same filter identity applies to any three complex functions in place of A,B,C.

## Error uniformly in the three counts

Write y=exp(t/4)u, λ=17/16. Then

    y_tt−y_xx = λy−exp(−t/2)|y|²y,    y_t(0)=0.

The free wave V is the average of F(x+t) and F(x−t). Thus |V|≤1 and each arrow acquires a real multiplier cos(nt/4) for its own count n. The remainder is the integral of the force over the backward cone with density 1/2, integrating the periodic field on the line. At time t this operator takes a uniform bound B to B t²/2. A bound D s² at intermediate time s gives D t⁴/12 by integration.

Fix T=1/16 and radius R=17/16. On this disk let

    B₀=λR+R³,    L₀=λ+3R²

bound the force and its Lipschitz constant. Since 1+B₀T²/2<R the first exit is impossible. The integral equation also gives existence through T by contraction, as L₀T²/2<1, and spatial differentiation propagates smoothness for these finite frequencies. Thus |y−V|≤B₀t²/2. Replacing y by V in the forcing costs at most

    E(t) = L₀ B₀ t⁴/24 ≤ E(T) < 6.7×10⁻⁶

in the final field, hence also in P of the spatial means after restoring the damping.

When a+b≠c the leading filtered mean is zero. For a+b=c it is

    −(2/27) exp(i(α+β−γ)) exp(−t/4)
        × ∫₀ᵗ (t−s) exp(−s/2) cos(as/4) cos(bs/4) cos(cs/4) ds.

The factor t−s comes from averaging the light cone over all x. The product of cosines is one quarter of the sum of 1, cos(as/2), cos(bs/2), cos(cs/2). With w(s)=(t−s) exp(−s/2) each cosine has nonnegative integral against w. For nonzero frequency ν use w(t)=0, w′(t)<0 and w″≥0 to write

    w(s)=−w′(t)(t−s)+∫ₛᵗ (v−s)w″(v) dv.

The triangular kernel (v−s) integrates cos(νs) over [0,v] to (1−cos(νv))/ν². Zero frequency gives v²/2. Thus the constant term alone gives a lower bound on the magnitude

    exp(−3t/4) t²/108 > 22×10⁻⁶    for 1/20≤t≤1/16,

using exp(−3t/4)≥1−3T/4. The leading direction is fixed across the window. Any common nonnegative normalized exposure schedule there preserves this bound. Say yes if |P(M)|>11×10⁻⁶. The decision survives total additional absolute error up to 4×10⁻⁶ in the complex result. We use the norm after coherent addition.

### Phase, timing and readout errors

Suppose the initial displacement errors are at most ε in absolute value and the velocity always equals −1/4 of the actual displacement. If ε≤1/64 the same radius works. Subtracting the cone equations bounds the output error by ε/(1−L₀T²/2)<1.01ε for ε>0. This includes independent phase setting errors ≤ε radians per arrow per shot, since each amplitude is 1/3. Include T times any independent velocity error beyond that rule in the same total budget ε≤1/64.

The mean of y has zero initial derivative and second derivative bounded by B₀ because the Laplacian integrates to zero. The mean of u moves at speed at most R/4+B₀T<0.42 on [0,T]. Thus even different timing errors of size η from a common schedule cost at most 0.42η if all observation times stay in [0,T]. Apply this to the ideal mean, then add the launch error at actual times. For example the sum of the following error bounds is small enough.

* Phase settings accurate to 10⁻⁶ radians per arrow.
* Times accurate to 4×10⁻⁶ in equation units, staying in [0,T].
* Complex mean error ≤10⁻⁶ per shot including detector phase, gain and spatial integration.

The last item concerns the entire spatial mean. A fixed number of equally spaced samples can mistake a nonzero harmonic for a constant. The continuum bound says nothing uniform about such a sampler. Phase offsets α,β,γ must repeat across the eight launches up to the specified errors. The detector needs two quadratures and a common reference. Intensity alone does not give these means.

## Could fewer releases isolate this term?

An initial six-step guess failed on paper. Multiply A,B,C by ζʲ,ζ³ʲ,1 with ζ=exp(iπ/3) and keep harmonic four in j. AB conj(C) and AC conj(B) have exponents 4 and −2. Both survive, so a+c=b can give a false signal.

For a precise lower bound, require **exact cubic isolation** by a linear combination of complex outputs with total absolute weights at most one. Only phase shifts of the three arrows vary. Normalize the coefficient of 2AB conj(C) to one. The lower bound concerns this operation on arbitrary complex inputs. Other decisions or larger gain may behave differently.

Absorb the third phase shift into the output weight by common phase symmetry, leaving shifts x,y,0 in radians. The target phase is exp(i(x+y)). Multiplying each weight by this phase gives weights summing to one. The triangle inequality is tight, so they are positive after removing unused settings. Regard them as a probability measure on the settings.

The unwanted terms in the expansion of |F|²F must vanish. Their exponents after subtracting (1,1) are

    (0,−1), (−1,0), (−1,−1), (1,−2), (1,−1), (−2,1),
    (−1,1), (−2,−1), (−1,−2), (0,−2), (−2,0).

The corresponding Fourier averages vanish, as do their conjugates. Together these cover every point in {−2,…,2}² except the origin and four corners. In the space of functions on the settings take the characters indexed by {0,1,2}² except (0,2),(2,2). All pairwise differences are covered. Thus these seven functions are orthonormal.

If there were only seven settings they would be a basis. The matrix of character values times square roots of the weights would be unitary. Every row has unit norm, so all weights are 1/7. The character (0,2) is orthogonal to the six basis elements except (2,0), hence proportional to (2,0). Likewise (2,2) is proportional to (0,0). Thus exp(2i(y−x)) and exp(2i(x+y)) are constant, making exp(4ix) constant. Seven fourth roots of unity cannot sum to zero, contradicting the vanishing average at (1,0). This proves the lower bound of eight.

## What the equipment supplies

The result uses the cubic response of the actual nonlinear equation, and needs no added spatial reference patterned with the counts. It requires three pure waves, control of their relative phases, repeatable preparation, initial velocity control and a detector covering the whole circle coherently. The average launch gradient energy density over settings is (a²+b²+c²)/288 by sign cancellation. It grows without bound. A digital grid must resolve the input patterns and account for generated harmonics.

With direct pointwise multiplication of calibrated complex fields one could average AB conj(C) immediately, obtaining a gap 1/27 with no evolution. For supplied integers ordinary addition and comparison suffice. This experiment asks what happens when the medium itself provides the multiplication.

## Checks before scoring

No numerical pilot. The failed six-step idea was rejected by the exponent calculation above. Use Python with NumPy for two finite-grid evolutions. Test both phase triples (0,0,0) and π(1/2,1/7,1/3) for these counts.

    (3,4,7), (3,7,4), (7,3,4), (3,4,−9),
    (0,0,0), (2,2,4), (−7,3,−4), (−1,1,0),
    (63,64,127), (63,64,126), (127,128,255), (127,128,−1).

1. In `add.py` use the transformed y equation with 1024 sites and 40 steps, then 2048 sites and 80 steps to T. Use the fourth order composition of symmetric kicks and exact Fourier wave propagation in [307](../307-forcing/PLAN.md#runtime-tests-and-rejection). In `check.py` integrate u directly by fourth order Runge–Kutta with 1536 sites and 120 steps. Evaluate the cubic on each spatial grid. Compare both endpoints 1/20 and 1/16.
2. Save the complex filtered mean, the leading prediction and absolute error in `releases.csv` at both times and resolutions, 96 rows. Use direct integration of each exponential in the driver and midpoint quadrature in the checker. Require agreement within 10⁻⁷ absolute for each quantity. Predict the correct decision on every row, the error below E(t)+10⁻⁷ and clearance from threshold above 4×10⁻⁶. Treat any decision within 10⁻⁷ of its threshold or failed comparison as unresolved.
3. In `controls.csv` take the first four triples at zero phase and T on the finer grid. Save magnitudes for the complete filter, four signs alone with z=1, the six-step guess, the complete filter on just 16 equally spaced output sites and the complete filter with the first sign setting lost (the actual first arrow always has positive sign). Require the patterns below, where 1 denotes above threshold. Use the same numerical tolerances. For the 16-site control only the detector changes. The last triple has a+b−c=16. The lost sign setting makes two otherwise identical launches cancel.

    Full        1 0 0 0
    Four        1 1 1 0
    Six         1 1 0 0
    16 sites    1 0 0 1
    Lost sign   0 0 0 0

4. Check the uniform error, launch, timing and gap inequalities with exact fractions. Generate every cubic exponent, verify cancellation under the chosen weights and verify the frequency difference claims used for the lower bound.

Reject each numerical prediction separately on a miss. Keep all rows. Grid agreement alone provides no rigorous continuum error estimate. The uniform claim follows from the cone and spatial mean argument.
