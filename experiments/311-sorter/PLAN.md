# 311 · What if a detector sorts all the frequencies?

Take the same circle of arrows as in [300](../300-aperture/), with x in turns and eₖ(x)=exp(2πikx). Imagine routing each spatial harmonic into its own channel. Put channels with selected labels in one port and all others in a second port. Read just the fraction of power reaching the first port. Can this one reading identify a prime, a Fibonacci number, or any other set of labels?

**Prediction.** Yes, for an ideal sorter. The prescribed routing already contains the answers. The distinction from 300 is mathematical as well as physical. A bounded projection on waves need not come from a spatial mixing weight of finite total variation, even when one detector can collect all its output.

## One reading and many modes

Normalize spatial power by averaging around the ring. Fix a set S of integers. For any nonzero square-integrable complex field f use

    cₖ = ∫ f(x) conj(eₖ(x)) dx,
    Πf = Σ_{k in S} cₖ eₖ,     Q(f) = ‖Πf‖² / ‖f‖².

The series converges in mean square by orthogonality. Π keeps the selected components and removes the rest. Normalize each input or measure the total power separately. Q on any unit pure mode, including an unknown constant phase, is exactly its membership bit. The output port must preserve orthogonality. Adding complex amplitudes in a single mode before squaring can cancel two selected channels.

Suppose the nominal input is one unit pure mode. Let f include an arbitrary additive field error of L² norm ≤ε<1. Also allow final additive error ≤δ in Q. With at least one mode in each port, the threshold Q>1/2 works uniformly precisely when

    ε²+δ < 1/2.

Indeed the distance from the original mode to the complex line through f is at most ε. By orthogonal projection the squared fraction of f in the original mode is at least 1−ε². For sharpness use

    f=(1−r²)eₙ + r√(1−r²)eₘ,

where n,m have opposite labels and r=min(ε,1/√2). The disturbance has norm r and the power fractions are 1−r² and r². Exchange n,m. Once ε²+δ≥1/2 both reports can be 1/2. At ε≥1/√2 the same field fits both original modes. These statements assume power calibration and the two-port readout specified here.

### Resources hidden by the detector count

Restrict to N known consecutive modes with m selected, 0<m<N.

* Suppose a linear network A sends its input to b complex amplitudes, then one detector reads their combined power. If its norm is at most G and the reading is ≥p on every selected pure unit mode, then bG²≥mp. Sum the squared norms over all N input basis vectors. This sum is also the sum of squared row norms, each ≤G². For lossless routing into the selected port G=p=1 hence b≥m. A single physical port may carry many orthogonal spatial modes. One can equally measure the rejected port and subtract from known total power.
* A distinct question is exact majority Q>1/2 on **arbitrary mixtures** with unknown amplitude. Suppose all data come from fixed complex linear readings with no separate total power. Their map must have rank N. Otherwise take a nonzero v in its kernel and put J=2Π−Id. The desired sign is that of ⟨f,Jf⟩. If ⟨v,Jv⟩ is nonzero, start with a mode of opposite sign and add a sufficiently large multiple of v. The sign changes invisibly. If zero, the two fields Jv±v have opposite strict signs and identical readings. Equally spaced N samples suffice by Fourier orthogonality.
* The rank claim does not apply to a guaranteed single pure arrow. Two sites separated by 1/N turn suffice there with noiseless phases. The possible phase differences are only 1/N turn apart. The N sites j/N give identical samples whenever counts differ by N. Removing the frequency promise introduces aliases.

## Where the camera model ends

For finitely many selected frequencies the output power is itself a measurement of the type in 300,

    ‖Πf‖² = ∫∫ f(x) conj(f(y)) K(x−y) dx dy,
    K(t) = Σ_{k in S} e₋ₖ(t).

This is a complex weight of finite total variation ∫|K|. On a pure mode, pushing any such weight onto the difference t=x−y leaves a finite measure with the same response ∫eₙ(t) dμ(t). The same reduction works for a fixed product of any number of arrows and conjugates. The usual port power uses a quadratic product. Its norm as an operator on waves is at most one for **every** S.

For a prime port no sequence of these weights can give even a fixed positive margin about 1/2 for n=2,…,N with uniformly bounded total variation as N grows. Otherwise take a subsequence along which the integrals of every integer harmonic converge by diagonal selection. The limits define a bounded linear functional on trigonometric polynomials in the uniform norm. Density extends it to continuous functions and the Riesz representation theorem gives a finite complex measure. Its real readings keep the same margin for every positive count ≥2, contradicting [300](../300-aperture/PLAN.md). This rules out bounded weight even when allowing arbitrary continuation above N. It uses 300's unbounded-input result. We do not claim a quantitative rate for prime labels.

Finite variation is a restriction on the total absolute mixing weight. Large variation increases the possible error from arbitrary bounded errors in the **products** being integrated. Errors from perturbing a single incident field are more structured. The ideal port's field error bound can stay uniform even as this mixing cost grows.

### A quantitative example

Take S to be the distinct positive Fibonacci counts 1,2,3,5,8,… formed by adding the previous two. Require exact outputs for **signed** inputs −N,…,N, rejecting zero and all negatives. Suppose the real part of ∫eₖ dμ gives these bits. First average μ with its conjugated reflection. This keeps those real parts and does not increase total variation.

Convolve this measure with the nonnegative kernel

    |Σ_{j=0}^N eⱼ|²/(N+1).

It integrates to one. Expanding the square gives the resulting polynomial

    V = Σ_{k in S, k≤N} wₖ e₋ₖ,     wₖ=1−k/(N+1).

The integral of |V| is at most the original total variation by the triangle inequality. Set

    P₂ = ∫|V|² = Σ wₖ²,
    P₄ = ∫|V|⁴ = Σₛ (Σ_{j+k=s} wⱼ wₖ)².

By Hölder, P₂≤(∫|V|)^(2/3) P₄^(1/3), so variation squared is at least P₂³/P₄. If m counts are selected then P₂≥(m−2)/4. Indeed each Fibonacci number from the third onward exceeds twice its predecessor two places back, so at most two are in (N/2,N]. Also P₄≤4m². In any sum s=j+k the larger summand lies in [s/2,s], with at most two possible Fibonacci numbers, hence at most four ordered representations. Summing their squared multiplicities gives the bound. Thus even the best exact mixing weight has variation growing at least as a constant times √m. The truncated K above costs at most √m by Cauchy–Schwarz.

This claim requires exact outputs on the signed range. It gives no impossibility for approximate Fibonacci classification. For comparison a fixed finite weight already sorts odd from even exactly, by weighting displacements 0 and 1/2 with 1/2 and −1/2.

## Checks before scoring

Use standard Python. No numerical pilot. The labels are supplied, including a fixed classroom list of primes through 64.

1. On the positive band 1,…,N take N=8,16,32,64 and use prime and Fibonacci ports. In `powers.csv` test both directions n,m=3,4 and 4,3 using the two-mode perturbation above with r²=0,1/4,3/8,1/2,9/16. Save both normalized powers and the number of selected bins. Require the readings 1−r² and r². Allow ±1/8 final error. Require robust separation at the specified threshold exactly for the first two settings. At r²=3/8 reports can meet exactly. At r²=1/2 the fields themselves coincide. These comparisons use the known exact fractions at the boundaries.
   At 9/16 continue the field formula past the point of coincidence.
2. For every band and label set include the following controls. On N sites j/N the count 3−N aliases to 3, so the sorter accepts the negative input even though the full signed port would reject it. For e₂−e₃ require full selected power and zero coherent sum of selected amplitudes. To illustrate losing just one sample put v=Σₖ eₖ over the band. Compare Πv with −(Id−Π)v. Require identical values at every site except j=0 and opposite strict port decisions. These fields have no common amplitude promise.
3. In `costs.csv` use the signed Fibonacci test with m=4,6,8,10,12,14 and N the mth selected count. Save N,m,P₂,P₄,P₂³/P₄ and the maximum number of ordered representations. Check the bounds above, including P₂³/P₄≤m. Predict the squared lower bound grows at each listed size and exceeds three at the last. These last comparisons are guesses.

In `sorter.py` evaluate complex samples and take the individual Fourier overlaps. In `check.py` apply the two-position kernel directly and separately check the known pure-mode fractions. Use 10⁻⁹ absolute tolerance or better. For exact costs use sums of indices in the driver and differences in the checker. Reject each miss independently and retain every row. The tests cover the finite apparatus. The claims about unbounded inputs require the mathematical arguments above.
