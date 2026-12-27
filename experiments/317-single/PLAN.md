# 317 · A sum test with one release

Can we replace the eight launches of [314](../314-add/) by one? Keep its damped nonlinear ring, x modulo 8π, θ=x/4, and three input waves of amplitude 1/3. They make a,b,c turns respectively with independent unknown phase offsets. Counts are signed integers, possibly zero or repeated.

**Prediction.** Repeat each input eight times around the ring, then add one, three and four turns respectively. Superpose and release once. Collect the complex spatial mean at time T=1/16 and read only the power in this mode. One threshold decides a+b=c for all counts. Eight is the minimum repetition number for this family of preparations and thresholds on the mean.

## Spatial phase shifts

For now assume uniform turning. Write q for the repetition count and s,r,u for three fixed integer shifts. The resulting frequencies and initial displacement are

    A=qa+s,      B=qb+r,      C=qc+u,
    F = [exp(i(Aθ+α))+exp(i(Bθ+β))+exp(i(Cθ+γ))]/3.

Use the symbol v for the released wave. Set v(0)=F, v_t(0)=−F/4 and

    v_tt+v_t/2 = v_xx+(1−|v|²)v.

Take (q,s,r,u)=(8,1,3,4). Translation by a fraction 1/8 of the ring multiplies the three components by the corresponding eighth roots with exponents 1,3,4. Averaging over these eight translations kills all linear terms. In |F|²F it kills every term except twice the first component times the second times the conjugate of the third. Indeed of the residues i+j−k for i,j,k in {1,3,4} only 1+3−4 and 3+1−4 vanish modulo eight.

This also holds for the three components of the free wave V of y=exp(t/4)v. These acquire factors cos(At/4), cos(Bt/4), cos(Ct/4). The wave propagation kernel commutes with translations. Thus the same cancellation works **inside** the first forcing integral in [314](../314-add/PLAN.md#error-uniformly-in-the-three-counts). The surviving term has frequency A+B−C=8(a+b−c). It contributes to the full mean only for a match. The spatial phase shifts provide a different eight-setting filter from the one in 314.

Write M(t) for the complex spatial mean. By the same cone estimates, for 1/20≤t≤1/16 the omitted nonlinear corrections cost less than 6.7 millionths in M. On a match the leading signal has phase α+β−γ+π and magnitude above 22 millionths by the positive cosine integral in 314 with frequencies A,B,C. Otherwise its magnitude is zero. No preliminary phase measurements are needed.

Say yes when **|M|²>121×10⁻¹²**. This works equally for a common exposure within this window, either averaging M before squaring or averaging its power. A coherent collector must first combine fields around the ring. Squaring at each point before combining would measure a different quantity. For instance the mean local intensity at release is 1/3 in both cases by distinct residues.

## Why seven repetitions do not suffice

Fix any q≥1 and integer shifts. Ask for a threshold declaring yes above it at T, with no promise on any of the three signed counts or phase offsets.

**Wrong shift on the third input.** If d=s+r−u≠0, choose a positive integer L with qL−1>|d|. Set a=L(r−u), b=L(s−u), c=a+b. Each frequency A,B,C equals d modulo qL−1. Translating by 1/(qL−1) of the ring multiplies the entire solution by the same nontrivial phase throughout its lifetime. This follows from the initial data, phase symmetry and uniqueness. The spatial mean vanishes exactly on this true match. An increasing threshold accepting zero accepts all nonnegative powers.

**Now set u=s+r.** If q<8 there is an unwanted linear or cubic term with residue zero. Indeed otherwise averaging over q translations would give exact cubic isolation with total absolute weights one, contradicting the [eight-setting lower bound](../314-add/PLAN.md#could-fewer-releases-isolate-this-term). Here we need the further step that such a leak defeats every increasing threshold.

* If any residue is zero choose that frequency zero and the others nonzero in their prescribed classes so A+B≠C. Take all phases zero. The initial mean is 1/3. The free mean in y stays 1/3. The bound B₀T²/2 from 314 on the entire forcing leaves the final magnitude above 1/4.
* Otherwise a spurious relation is of type 2A=B up to relabeling, or A+C=B or B+C=A. Realize that relation exactly with |A|,|B|,|C|≤6. For a double choose the repeated frequency of smallest magnitude, at most three, and its double. Choose the unused frequency of either sign in its class, avoiding the one value giving A+B=C. Both choices exist within ±6 because q≤7 and all residues are nonzero. For a sum choose its two summands of smallest magnitude. Simultaneous satisfaction of the intended sum would force one of them to be zero. Again take phases zero. All contributing cosines are above .99 throughout [0,T]. The leading terms therefore add with the same sign. Even a single cubic monomial, of coefficient 1/27, gives

      |M(T)| ≥ (1−3T/4) .99³ T²/54 − 6.7×10⁻⁶ > 58×10⁻⁶.

* In contrast take a=5K,b=7K,c=12K for large positive integers K. This is a match. Eventually the only linear or cubic contribution to the spatial mean is the desired cubic term. Its three cosine integrals with nonzero frequencies in 314 tend to zero by integration by parts. The remaining constant part is at most T²/108. Including the remainder gives |M(T)|<44×10⁻⁶ for all sufficiently large K. This is below the false signal.

For example at q=7 and shifts 1,3,4 the false triple (−1,−1,−1) produces frequencies −6,−4,−3 and the relation 2C=A. This optimality argument concerns a single threshold on the ordinary spatial mean power at T under the stated tagging rule. We make no claim of minimality for other detectors.

## Distortions and pixels at q=8

Before repeating, allow arbitrary smooth periodic angular errors on the three input waves with RMS sizes e₁,e₂,e₃ in radians. A repeated error keeps its RMS size. Each component of the free wave still transforms under the same eighth root, since each distorted pattern repeats exactly. Each has magnitude ≤1/3 and its mean absolute difference from the ideal free component is at most eⱼ/3 by averaging the two traveling copies.

Now collect with nonnegative spatial sensitivity W of mean one, periodic under the same 1/8 rotation. Let η be the mean of |W−1|. The power detector still follows this weighted **field** average. The change in the leading term at time t is at most

    (e₁+e₂+e₃+η)t²/27.

First compare the distorted and perfect waves under uniform collection. The three-term product difference after residue selection has mean absolute value at most 2(e₁+e₂+e₃)/27 by changing the factors one at a time. Next change the collector for the distorted field. The surviving product has magnitude at most 2/27 and the weight error integrates to η. All these estimates are preserved by spatial translations inside the forcing integral. The time kernel costs at most t²/2. The bound of 6.7 millionths for the remaining nonlinear response still holds because the free field is bounded by one and collection has unit mass.

Arbitrary errors **after** repetition can introduce a constant field directly. Include an extra displacement error up to ε in maximum norm with the corresponding velocity −1/4 times that error. As in 314 it costs ≤1.01ε for ε≤1/64. For example use simultaneously

    eⱼ≤1/512,      η≤.002,      ε≤.8×10⁻⁶.

The extra amplitude error is below two millionths. Thus the power threshold still works under additional absolute power error up to 40×10⁻¹², since 8.7²+40<121<13.3²−40.

Eight equal pixels covering the whole ring give exactly M if each returns the average field over its area and we average those complex values before squaring. Repeating gaps omitting one part in a thousand of each pixel give η=.002 after gain correction. Point sampling can fail. At (0,0,−1) the frequencies are 1,3,−4, so the surviving cubic harmonic has frequency eight. At eight equally spaced points from θ=0 it looks constant. In the first forcing integral the spatial kernel for this harmonic is sin(2(T−s))/2 instead of T−s, by integrating the exponential across the cone. It is at least .99(T−s) by the sine series. The three cosine factors again exceed .99. Thus the eight-point signal exceeds 120 millionths at T by the same bound as for the false double above, using coefficient 2/27 and one more factor of .99.

One launch still needs **spatial** resources. Prepare eight compressed copies of each input plus three prescribed phase shifts varying with position. The average launch gradient energy density is (A²+B²+C²)/288 for the ideal tagged pure waves by orthogonality. It grows with the frequencies, as does the resolution needed to prepare them. The detector requires coherent collection around the ring, though a phase reference at the final power readout is unnecessary. As in 314, direct multiplication of the original complex fields followed by averaging would be simpler if available. Given integers, ordinary addition suffices.

## Tests before scoring

No numerical pilot. The earlier results in 314 and the explicit residue calculations above motivate the choices. Use Python with NumPy.

1. In `tags.csv` keep the 8,1,3,4 settings. Take offsets π(1/2,1/7,1/3) on each of

       (3,4,7), (3,7,4), (7,3,4), (0,0,−1),
       (0,0,0), (−7,3,−4), (40,56,96), (−1,−1,−1).

   Use both perfect preparation and a perturbed version with pre-repetition angle errors sin(2θ)/512, cos(θ)/512, sin(3θ)/512. In the latter also add constant displacement 8×10⁻⁷ and use W=1+cos(8θ)/512. Use the specified velocity in both. At times 1/20 and 1/16 record the real and imaginary parts of the collected mean and its power. Require every decision correct with power clearance above 40×10⁻¹².
2. For `controls.csv` use zero phases and perfect preparation at T on the finer grid, except where specified. Save mean magnitude and power for each case below.
   * With q=7 and shifts 1,3,4 require (−1,−1,−1) above 58 millionths in magnitude and (40,56,96) below 50 millionths. This finite upper cutoff is a guess.
   * With q=8 and shifts 1,3,5 use L=1 in the wrong shift construction. Require zero mean within numerical tolerance for this true match.
   * At 8,1,3,4 take (0,0,−1). Group consecutive grid samples into eight equal groups. Average the field within each group, then average all eight complex values. Require the correct rejection. Taking only the first sample of each group must instead give above 120 millionths. Also try the complete field average with a constant displacement error 2×10⁻⁴ after repetition. Predict a false signal above 150 millionths.
3. Check all residues for q=1,…,8 and s,r modulo q with u=s+r. Require zero admissible pairs below eight and at least the pair 1,3 for eight. Use exact fractions to check the numerical proof margins.

Use the split method of [314](../314-add/PLAN.md#checks-before-scoring) in `single.py` with 2048 and 4096 spatial samples and respectively 80 and 160 steps. Independently in `check.py` use fourth order Runge–Kutta on the original equation with 3072 sites and 240 steps. Require agreement within 10⁻⁸ on complex amplitudes or magnitudes and 10⁻¹¹ on powers. Flag a failed comparison or a decision within the relevant numerical tolerance as unresolved. Keep all misses. The simulation checks finite instances and does not certify continuum errors. The analytic arguments supply the uniform claims.
