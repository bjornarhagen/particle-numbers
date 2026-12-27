# 301 · Can another wave carry the remainder around the ring?

An existing ring has unit arrows exp(iφ(θ)) where θ is position in radians and the continuous phase increases by 2πn in one lap. Allow any integer n and both directions of motion. The observer wants n modulo q, with q an integer ≥2.

**Predictions.** One auxiliary wave always gives parity from sufficiently resolved arrows. At q>2 one wave can give the remainder to useful accuracy with a smoothness bound and dense sampling. Without that bound, even a full complex reading can fail at four sites with all true changes strictly below half a turn. We predict an exact threshold for several different projection settings.

## The instrument

Take N≥1 ordered sites. Write Δⱼ for the true phase increments around the loop, including the last step back to the first. Set a weight 0<p≤1/2, usually p=1/q. At each site use the local arrow to define a unit vector

    vⱼ = (√(1−p), √p exp(iφⱼ)).

Start the auxiliary wave at v₀. Apply the orthogonal projectors vⱼvⱼ* in order for j=1,…,N with v_N=v₀. Keep the attenuated amplitude. Each step multiplies it by the inner product of the new vector with the old. Report the conjugate of the final complex amplitude along v₀ so that

    Aₚ = ∏ⱼ (1−p + p exp(iΔⱼ)).

The sign convention matters for q>2. Reverse the path to conjugate the reading. To see both components, keep a coherent reference along v₀ and compare output powers after adding and subtracting that reference and its quarter-turn copy. Each difference divided by four gives a component before conjugation. Power of the output alone loses the phase.

This is a supplied two-component device. [Facchi, Klein, Pascazio and Schulman, equations 2.1–2.3](https://arxiv.org/pdf/quant-ph/9903102#page=3) use successive projections to generate a geometric phase. As in [164](../164-spin/), the scalar field alone supplies no such device. The model assumes no other phase change or gain between sites.

## One setting

At p=1/2 each factor equals exp(iΔⱼ/2) cos(Δⱼ/2). Thus

    A₁⁄₂ = (−1)ⁿ ∏ⱼ cos(Δⱼ/2).

For |Δⱼ|<π the sign is always correct. A step of π can erase the signal. Without a bound, even the original arrows can hide extra whole turns between sites. For fixed N,n under this strict bound, uniform steps maximize the magnitude since log cos(x/2) is strictly concave. The maximum is cos(πn/N)ᴺ. With per-site angular errors at most η and the first setting reused at closure, the changes in individual steps are at most 2η and sum to zero. If |Δⱼ|≤β and β+2η<π then parity is still exact before readout noise and the amplitude is at least cos((β+2η)/2)ᴺ.

For every p, the squared magnitude is the product of 1−4p(1−p)sin²(Δⱼ/2), with the actual setting errors included in the increments. Even on a flat ring, alternating errors ±η for even N leave magnitude (1−4p(1−p)sin²η)^(N/2). More observations can cost signal.

For equally spaced samples of an absolutely continuous lift with mean φ′²≤S, Cauchy–Schwarz gives ΣΔⱼ²≤4π²S/N. With errors bounded as above the Euclidean length of the step vector is at most 2π√(S/N)+2η√N. For a step y, multiply its factor by exp(−ipy). The resulting weighted sum of two exponentials has zero linear term. Bounding each Taylor remainder by half the squared argument bounds the departure from one by p(1−p)y²/2. Telescope the product, using magnitudes at most one. Thus

    |Aₚ − exp(2πipn)| ≤ D = 2p(1−p)(π√(S/N)+η√N)².

For p=1/q choose the nearest qth root of unity. This works with additional absolute complex error ε whenever D+ε<sin(π/q). With no setting errors this gives convergence as N grows. A prior bound on S restricts the winding because n²≤S. The direction of any nonzero output can be measured in principle, but a tiny amplitude makes the decision sensitive to additive errors.

An exact counterexample at p=1/3 uses N=12 and uniform winding 4 or −4. Each factor is 1/2 ± i√3/6. Both products equal 1/729, despite different remainders. Every increment has magnitude 2π/3 and the original arrows resolve the winding.

## How many exact settings suffice?

Fix N and assume |Δⱼ|<π. Use only full complex cyclic outputs at m distinct **fixed** weights in (0,1/2), excluding the parity setting. No measurement errors here. The observer receives no individual arrows or partial products.

For N=1,2 the only possible winding is zero. For N≥3 we predict **⌊N/2⌋ settings are necessary and sufficient**, even for just one requested remainder modulo any q≥2.

Package all the readings in a real polynomial of degree at most N,

    F(x) = (−1)ⁿ ∏ⱼ [cos(Δⱼ/2) + x sin(Δⱼ/2)].

Then F(i)=F(−i)=1 and Aₚ=F(−i(1−2p)). Conjugation gives the other value at i(1−2p). At m=⌊N/2⌋ this gives at least N+1 distinct interpolation points. The finite roots −cot(Δⱼ/2) give the nonzero principal steps, with missing degrees representing zero steps. Their sum divided by 2π gives the entire winding. The order of the steps is lost.

Conversely any such real polynomial with F(±i)=1 and all roots real and nonzero is valid. Use Δ=2 arctan(−1/root) in (−π,π) for each root. Fill the remaining slots with zeros. These real factors recover the polynomial up to a real constant. At i each factor has modulus one. Hence the constant is ±1, and the sum of the steps is an integer multiple of 2π with the prescribed parity.

For fewer settings start with a polynomial F₀ having a simple root at zero. Use

    −2x(x+2)(x+1/2)/5                for odd N,
    −x(x+1)(x+2)(x+3)/10             for even N.

Multiply by (r²−x²)/(r²+1) for consecutive r=4,5,… until reaching degree N. All roots are simple, real, and F₀(±i)=1. The nonzero roots give steps summing to π. The added pairs cancel and the base negative roots give positive steps summing to π by the inverse tangent addition rule.

For the chosen weights pⱼ let

    D₀(x) = (1+x²) ∏ⱼ [x²+(1−2pⱼ)²].

Its degree is at most N. The polynomials F₀±tD₀ have all the same measured values for any real t. For sufficiently small positive t both have one real root near each original root by opposite signs at disjoint interval endpoints. This accounts for every root. Neither polynomial vanishes at zero. The slopes at the crossing come from F₀′(0)<0 and D₀(0)>0. The root near zero therefore moves to the positive side for the plus sign and to the negative side for the minus sign. Its step approaches −π or +π respectively. The total step is an integer multiple of 2π by normalization. The totals consequently equal 0 and 2π. This gives indistinguishable windings **zero and one**, with every step admissible.

Even with more settings there is no uniform positive additive tolerance for the unbounded closeness to a half-turn allowed here. Take t arbitrarily small and all finitely many outputs approach common limits, including the parity output if added.

## Tests and rejection

Only hand calculations and the exact examples above preceded these forecasts. Use standard Python with separate driver and checker.

1. In `contrast.csv` try N=12,48,192,768,3072 and q=2,3,5. Take φ=nθ or nθ+sin(3θ), n=−4,1,4,7,13, with and without alternating offsets ±1/16 radian starting positive. Use S=n² or n²+9/2 respectively. For each N,q,error group summarize ten trials. Save the least and greatest amplitude, counts correct and ambiguous before readout noise, and number guaranteed for additional complex error ≤.01. For w=Aₚ exp(−2πin/q) the signed margin is

       Re(w) sin(π/q) − |Im(w)| cos(π/q).

   Positive means correct. A margin above .01 protects against the full readout error. Count signed margins within 10⁻¹⁰ of a threshold as unresolved for that threshold. Keep unresolved and failed cases identifiable. Check parity whenever every actual step lies strictly inside (−π,π), with a separate flag for numerically unresolved readings.

2. Predict no failed guarantee where D+.01<sin(π/q), including all exact settings at N=3072. At N=192 predict every |n|≤4 parity reading with alternating offsets still clears .01. At N=3072 predict **none** of the alternating parity readings clear .01 despite correct signs. Indeed |cos(y/2)|≤exp(−y²/8) for |y|<π. The alternating errors are orthogonal to the uniform and third-harmonic step vectors here, giving amplitude at most exp(−6). Check the analytic maximum parity amplitude for pure inputs under the step condition. Include the exact N=12 alias above and a flat ring with alternating errors as controls.
3. In `controls.csv` try each N from 3 through 12 and weights 1/3,1/4,… up to m=⌊N/2⌋−1 terms. Use the two polynomials above. Find the first j=0,…,80 with t=2⁻ʲ such that F₀ dominates |tD₀| strictly at both endpoints of each interval of radius 1/8 around a root. Require all ten searches to succeed. Save j and the exact separation at the next weight 1/(m+3). Require equality at the original settings and nonzero separation at that next weight. Verify the polynomial values and root brackets by exact rational arithmetic. The sign test holds also for every smaller positive t, so the winding labels extend by continuity.
4. Compare direct two-component projections and reference measurements with the scalar product formula to absolute tolerance 10⁻¹⁰. Check the attenuation formula, reversal, and the uniform bound D. Independently check the exact polynomials by evaluating products and interpolation or equivalent exact identities. Retain any failed predictions separately. Distinguish detector error from setting error and the strict step prior from what the data establish.
