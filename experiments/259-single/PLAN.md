# 259 · Four costs with one unknown calibration

This tests the missing middle case of [249](../249-calibrated/). Use the [245 wave family and observation rules](../245-five/PLAN.md#what-the-observer-knows), but observe only four consecutive costs. There are two instruments to test separately.

* **Offset unknown.** The scale is one. Observe u+L_{N+j}+e_j with one unknown real u.
* **Scale unknown.** The offset is zero. Observe v(L_{N+j}+e_j) with one unknown v>0.

In both cases j=0,1,2,3 and |e_j|≤ε in original units. At B_{N+j}=0 allow an arbitrary real value or erasure. There are no other erasures. The observer knows which instrument, all frequency labels, and the family of limiting costs. Each cost is taken at fixed frequency before comparing frequencies. The unknown reference time is T=4πλ. Work on a sufficiently small closed interval around λ₀=T(0)/(4π). Use as uncertainty U_N(ε) the supremum of diameters of sets of compatible λ for a single list.

## Predictions

For each instrument predict that **four are necessary and sufficient at zero error** for sufficiently large N. The lower bound comes from 249. We also predict there are fixed constants c,C>0, c<C, such that for all sufficiently large N

    0≤ε≤c/N²        U_N(ε) is of order ε, including zero at ε=0.
    ε≥C/N²          U_N(ε) is of order min(1,N ε).

Each order means upper and lower bounds by positive constants times that expression. The transition between these scales is left open. In particular no exact critical error coefficient or starting index is claimed.

The earlier [245 exceptions](../245-five/PLAN.md#four-genuine-costs-can-be-indistinguishable), [249 pilot](../249-calibrated/PLAN.md#prior-calibration), and 250–251 results informed this plan. The coefficient checks use [258](../258-amplitude/) after its full replay. We formulated the integer exclusions before scoring that comparison.

## What two explanations have to share

Apply f(t)=t for unknown offset and f(t)=log t for unknown scale wherever the original costs are bounded above and away from zero. At ordinary positions this condition holds uniformly. Candidate gains need no bounds. Subtracting two f readings removes the calibration and leaves an error O(ε) when ε tends to zero. For the log we use the positive costs plus errors before applying the gain.

Put α=πλ, t_j=cot(π(N+j)λ). At positions where (N+j)λ stays at a fixed positive distance from integers, the [242 expansion](../242-trace/PLAN.md#the-exact-traces-give-one-more-order) gives

    f(L_{N+j}) = g + A t_j/(N+j)+(b_f+A η t_j²)/(N+j)² + O(N⁻³).
    g=f(L_g),    A=f′(L_g) a>0,    κ_f=d(log A)/dλ,
    η=c₂/a                    for offset,
    η=c₂/a−a/(2L_g)           for scale.

Here b_f is smooth and independent of j, a,c₂ have the 242 definitions, κ_f equals κ_o or κ_s of 258. These are uniform expansions locally for any fixed ordinary distance. Keep λ in (.387,.388) so mλ is separated from integers for m=1,…,4.

We prove two local consequences by examining **every sequence** of compatible candidate pairs λ,λ′ tending to λ₀, with N tending to infinity.

1. If Nε→0, the difference λ−λ′ is O(Nε+1/N).
2. If N²ε→0, then N(λ−λ′)→0.

Take subsequences with Nλ and Nλ′ tending to p,q modulo one. Say a position is exceptional in the limit p if p+jλ₀ is integral, and similarly for q. Each list has at most one. All others are ordinary on this subsequence. On any two common ordinary positions i,j, subtracting and multiplying by N gives the same limiting cotangent difference for both lists, since A has the same positive limit. As in 249, at p≠q this forces

    p+q+(i+j)λ₀=0 modulo one.

Indeed the two cotangent differences have equal nonzero numerator sin((j−i)πλ₀) so the products of sines in their denominators agree. Three common ordinary positions would then contradict the short spacings. Thus with at least three common ordinary positions p=q.

### Four common ordinary positions

Take the logarithm of the absolute cross ratio of the four f readings in the order of 242. For each candidate with its own calibration removed, subtract g and scale by N/A. Then the four entries are

    t_j + [−j t_j+b_f/A+η t_j²]/N + O(N⁻²+Nε).

The cotangent differences are uniformly separated from zero on the subsequence. The leading log cross ratio is −log(4 cos²α), with nonzero derivative. Thus equality gives the first consequence. For N²ε→0 the errors are o(1/N). The first Taylor correction to the log cross ratio is 1/N times a continuous function of λ and the starting phase near these limits. These coefficients approach the same value because p=q. Hence the two leading log cross ratios differ by o(1/N), giving the second consequence.

### Three common ordinary positions

Both lists are exceptional at the same r. Put m=j−r on the other three positions and use θ=(N+r)λ modulo one, represented near zero. Multiply each f difference by N. The two differences against a fixed member have leading vector formed by differencing

    A(λ) cot(π(θ+mλ))

at those three values of m. The next term is a smooth vector divided by N from the same expansion. At (λ₀,0) put t_m=cot(mπλ₀), h_m=1+t_m². The two Jacobian columns, up to common positive A and differencing, are

    κ_f t_m−π m h_m,       −π h_m.

If the three remaining m are a,b,c in increasing order use weights w=(h_b−h_c,h_c−h_a,h_a−h_b). These annihilate the constant and h columns. Check that Σw_m t_m≠0 and

    κ_f ≠ π Σ w_m m h_m / Σ w_m t_m.                      (1)

Thus the two differences are locally invertible with Lipschitz inverse. Since the first correction is smooth, its difference divided by N can be absorbed in this estimate for large N. The separation of the two input pairs (λ,θ) is O(Nε+N⁻²). Both consequences follow.

### Two common ordinary positions

This time p≠q. Order the two exceptional positions as r<s after exchanging candidates if necessary. Then p=−rλ₀ and q=−sλ₀ modulo one. For the remaining i<j the congruence implies i+j=r+s=3 by the short spacings. Thus (r,s) is (0,3) or (1,2).

**Which near-node positions remain possible?** At the first exceptional index n=N+r let w=n tan(π nλ)/4. Pass to subsequences according as the cost is defined or replaced. If replaced, B_n=0 forces w→−β by the [230 response expansion](../230-resonance/PLAN.md#a-two-term-expansion), with β=b₂/b₁ at λ₀. An erasure here cannot match the other list's ordinary value. If defined, compare with common index i. The corresponding other-list readings are both ordinary. With unknown offset this gives L_n−L_g(λ)=O(1/N). With unknown scale the ratio of the two readings tends to one with error O(1/N) by ordinariness and Nε→0. The same cost bound follows before applying the scale. This step uses no logarithm of a possible replacement.

If |w|→∞, then I_n/B_n=G+Δ/w+o(1/|w|) by dividing the two response expansions after scaling by (n/4)²/cos(π nλ). Here G,Δ are at the moving λ. Since w=o(n) and the scalar cost has strictly positive derivative at G, this contradicts the bound just obtained. Thus w stays bounded. For finite limiting w the ratio limit is G+Δ/(w+β) when w≠−β, this time with coefficients at λ₀. At w=−β the defined cost would tend to zero because the numerator stays nonzero after scaling. The [232 profile](../232-subsequences/PLAN.md#the-cost-as-a-function-of-phase) returns to L_g at just one finite value. Hence, using E★=Δ/(2D★) from 258, the only possible limits w_A,w_B of the two exceptional displacements are

    −β       at a replacement,
    E★−β    at a genuine defined cost.

This distinction matters. We must test both possibilities even if a real experiment would never report an invented value.

**The two common values constrain an integer.** Write t= cot((i−r)πλ), u= cot((j−r)πλ) and d(λ)=A(λ)(t−u). For the second list the corresponding cotangents with s in place of r are −u,−t evaluated at λ′. Both have the same leading d function. Require d(λ₀)≠0 and

    ω=d′/d=κ_f+π [−(i−r)(1+t²)+(j−r)(1+u²)]/(t−u) ≠ 0       (2)

at λ₀. The actual phases include displacements 4w_A/N+o(1/N), 4w_B/N+o(1/N) in radians. Thus N times the difference of true transformed costs at i,j is d(λ)+O(1/N) and d(λ′)+O(1/N) respectively. This proves the first consequence by (2).

Now suppose N²ε→0. Pass to a limit h of the bounded N(λ−λ′). The two phases give h∈ℤ+(s−r)λ₀. On the first list the term of order 1/N after d(λ) has coefficient

    A[−i t+j u+(η−4w_A)(t²−u²)]

evaluated at λ₀. This uses the derivative of cotangent, with the constant in 1+cot² cancelling between the two positions. For the second use −u,−t and w_B. The error from the observations at this scale is o(1/N). Subtracting and using the mean value theorem forces

    h=−(t+u)[(j−i)/(t−u)+2η−4(w_A+w_B)]/ω.                    (3)

Let m=0,1,2 count genuine finite returns among the two exceptions. By the 242 expression for c₂/a and [258](../258-amplitude/),

    2η−4(w_A+w_B)=4E★(4−6J★−m)    for unknown offset,
                   =4E★(2−4J★−m)    for unknown scale.

In particular β cancels. Our decisive prediction is that (3) **misses every allowed integer shift** for both instruments, both exceptional pairs and all three m. This would rule out distinct exceptions when N²ε→0.

## Make the bounds uniform

The sequence arguments give uniform local constants. For example, failure of the first bound for all sufficiently large N on every small interval would give pairs shrinking to λ₀ with |λ−λ′|/(Nε+1/N) diverging and hence Nε→0. A subsequence with the limiting phases above contradicts the corresponding bound. Thus for some fixed interval,

    U_N(ε) ≤ C₁ min(1,Nε+1/N)

where the fixed diameter supplies the constant cap. For the second consequence choose δ=1/50 as in 245. By the same contradiction, possibly shrinking the fixed interval again, some c>0 and all sufficiently large N give N|λ−λ′|<δ/4 whenever ε≤c/N². Otherwise let c tend to zero while N grows and the interval shrinks. Three indices are at least δ from nodes for the first candidate, and their phases stay at least δ/2 from nodes on the whole segment between candidates. The exact [245 ratio derivative](../245-five/PLAN.md#the-last-comparison-including-zero-noise) for that triple has constant sign and magnitude at least a fixed multiple of N. The reported ratio differs from the model by O(Nε). The mean value theorem gives |λ−λ′|=O(ε). This last test can use the original readings for either instrument.

For a matching fine-error lower bound choose λ near λ₀ with Nλ=1/10 modulo one. Then all four positions stay ordinary. By [239](../239-unwrap/PLAN.md#uniform-identification-on-the-correct-branch) their derivatives are uniformly bounded on a small segment of length proportional to ε for ε≤c/N². Take identical calibrations and report midpoints for two such parameters, choosing the proportionality constant small enough for errors ≤ε.

## Why larger errors can be more costly

We predict a lower bound of order min(1,Nε) once ε≥C/N² for some fixed C. Put the first target at λ₀ and the second at λ₀+h min(1,Nε), for small fixed h>0. Use the [245 endpoint paths](../245-five/PLAN.md#four-genuine-costs-can-be-indistinguishable) at positions 0 and 3 respectively,

    λ_{X,N}(w)=floor(n_X λ_X)/n_X+4w/(π n_X²),   n_A=N, n_B=N+3.

Use the compact w intervals of 245 centered at the genuine returns for each target. The special costs cross the respective L_g in the limit with positive derivative. Both ends and all intermediate points have positive defined costs on the paths for sufficiently large N. All these statements are uniform over targets in a sufficiently small fixed closed interval by the same C¹ bounds and strict margins.

Subtract the transformed reading f(L_{N+1}) within each list. The index 1 now agrees. The transformed difference at the first special index has a strictly increasing limit straddling zero on A and tends to zero on B. Match it uniquely in w_A for each w_B. The remaining endpoint difference changes sign between the two ends of the B interval, so by continuity match that one too. This yields exact agreement at indices 0,1,3 with a common shift of the transformed readings. The required calibration stays arbitrarily close to the identity if h is sufficiently small.

At index 2 the remaining discrepancy in transformed units is bounded by

    C₂ (h min(1,Nε)/N + N⁻²).

Indeed the ordinary difference between indices 1 and 2 is d(λ_X)/N+O(N⁻²) on each list with the same d from (2) for r=0. Actual and target parameters differ by at most C₃/N, uniformly. The d function is smooth. The discrepancy can be absorbed by one error in original units at index 2 under the first calibration. In the scale case this uses that exp has bounded derivative on the compact range of these log costs with the small shifts. Choose h sufficiently small then C sufficiently large so this error is at most ε. Take C also large enough that moving the two targets by at most C₃/N each still leaves at least half their separation for all sufficiently large N. This follows from N min(1,Nε)≥min(N,C). These lower examples need neither replacements nor erasures.

## Arithmetic checks and withdrawal rules

Use λ₀ and β from [232](../232-subsequences/constants.csv), sin α, cos α from [236](../236-ordinal/constants.csv), κ_o,κ_s,E★,J★ from [258](../258-amplitude/), and 3.14159<π<3.14160. Require all previous proof checks. Use two rational implementations with independent trigonometric recurrences, outward saved bounds at spacing 2⁻⁸⁰. Record intervals and integer choices in `constants.csv`, margins and misses in `controls.csv`.

1. Check the stated λ interval, spacing >5δ for m=1,…,4 and the four 1/10 phases at distance >δ. Test E★>1/2 and 0<J★<1. Verify the two β cancellations by overlap with direct substitution of c₂/a=4[−β+E★(2−3J★)] and a/L_g=8E★(1−J★).
2. For all four r and both instruments check (1), predicting a gap exceeding 1. Require the two d/A factors positive and check all four ω, predicting magnitudes above 2.
3. Evaluate (3) for every case, six per instrument. Test whether h−(s−r)λ₀ lies strictly between adjacent integers. Predict all twelve gaps to the nearest integer exceed .01, with at least one below .1. As a negative control replace κ_f in (2) by the value making (3) hold at a nearest lattice point to the interval midpoint. Require that direct substitution into the undivided equation admits zero. Predict that in at least one case this hypothetical κ differs from the actual one by less than .5. This artificial change challenges the margin. It is not a new launch or a claim that changing this scalar gives exact aliases.
4. Hold back any dependent fine-error claims if (1), (2) or even one integer exclusion fails for the relevant instrument. Coarse upper bounds need (1) and (2), not the integer exclusions. The endpoint lower examples do not rely on these numerical margins. A miss of a stronger magnitude forecast alone leaves any verified strict inequality intact. Retain every miss, including one affecting only the replacement convention.
