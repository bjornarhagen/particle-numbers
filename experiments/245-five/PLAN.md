# 245 · How few consecutive costs suffice without a calibrated scale or zero?

We predict a sharp difference between **four and five** consecutive measurements in the [232](../232-subsequences/) wave family. A group of five should identify the crossing time exactly from exact data even if the observer does not know the common positive scale or additive offset. Four should admit two different crossing times a fixed distance apart that agree in every reading after such a change of calibration. The proposed counterexample uses four genuine, defined limiting costs on both launches. It does not require blanks or replacements.

## What the observer knows

Start with the constant field 1 on the 8π ring and the [156 wave equation](../156-persist/) with velocity i[(2+c) sin(x/4)+sin(x/2)]. Work on some sufficiently small fixed closed neighborhood of c=0. The unknown is λ=T(c)/(4π), where T is the crossing time. By [232](../232-subsequences/PLAN.md#why-varying-the-amplitude-is-legitimate) λ is a smooth local coordinate. Write λ₀ for the unmodified value and α=πλ.

For each fixed integer n use the [226 limiting cost](../226-restricted/) L_n with a further vertical change of velocity. It is the limit of the least peak times the RMS allowance outside frequency n needed to reach winding below −2. The total RMS allowance tends to zero, with the outside allowance positive and vanishing faster. Compare different n only **after** taking this limit. We assume access to the exact model and observations of the form

    y_j=u+v[L_{N+j}(λ)+e_j],       u real, v>0, |e_j|≤ε_N≤1/N².

The frequency labels are known. The same pair u,v applies to every observation in the list. Neither is given to the observer. Different explanations of the same list may have different calibrations. The error budget is in original cost units, before scaling. An absolute error in reported units with v allowed to approach zero would be a different problem. At B_{N+j}=0 we allow an arbitrary real number or erasure as in [239](../239-unwrap/). No other entry may be erased.

For all sufficiently large integers N predict the following.

* With j=0,…,4 the worst possible uncertainty in λ is O(ε_N), including exact identification when ε_N=0. For ε_N>0 the order is sharp by the [full-band argument of 239](../239-unwrap/README.md#further-deduction-after-the-plan-was-frozen), taking identical calibration for both candidates there.
* With j=0,…,3 even at ε_N=0 the worst possible uncertainty stays bounded below by a positive constant depending on the parameter interval. This holds even with the calibration confined to any fixed open neighborhood of (0,1), shrinking the separation constant as needed. A separate sequence with times converging to the same reference will allow the calibration discrepancy to vanish.

Uncertainty here means the largest diameter of the set of parameters compatible with one observation list. Half that diameter lower bounds the worst possible absolute error of any estimator on that list. Any compatible parameter gives an upper bound of the same order. This is an existence argument. No starting N, feasible search over exact costs or finite procedure for measuring them is assumed. This comparison is about consecutive labels. It leaves open how many readings suffice with known scale and offset.

## Two candidates must share four ordinary positions

Use the [242 expansion](../242-trace/PLAN.md#the-exact-traces-give-one-more-order) and [239 derivative estimate](../239-unwrap/PLAN.md#uniform-identification-on-the-correct-branch). For a fixed small δ>0 call j ordinary if (N+j)λ is at least δ from an integer. On ordinary positions put t_j=cot(π(N+j)λ). Uniformly,

    L_{N+j}=L_g + a t_j/(N+j)+(b+c₂ t_j²)/(N+j)²+O(N⁻³),
    ∂λ L_{N+j}=∂λ L_g − π a csc²(π(N+j)λ)+O(N⁻¹).

All smooth coefficients refer to the chosen λ, with a>0. Use an initial closed interval about λ₀ inside (.387,.388). Take δ=1/50 so that mλ stays more than 5δ from an integer for m=1,…,4. There is at most one nonordinary position among five. Ordinary costs are defined for large N by the lower bound on the leading B coefficient.

Suppose two candidates λ and λ′, with possibly different calibrations, give the same observations within the allowed errors. At least three indices i<j<k are ordinary for both. For either candidate, differences before calibration have leading terms a(t_i−t_j)/N, with |t_i−t_j|≥|sin((j−i)α)|. All these sine magnitudes have fixed positive lower bounds. A ratio of measured differences gives

    (y_i−y_j)/(y_j−y_k)
      = sin((j−i)α)/sin((k−j)α) · [cos((k−i)α)+t_i sin((k−i)α)] + O(1/N).

Solving the two formulas for t_i gives a difference O(|λ−λ′|+1/N), since the ordinates and their ratios are bounded on these ordinary sets. Taking arccotangent and subtracting iλ bounds the distance of N(λ−λ′) to an integer by the same order. Constants are uniform on our initial interval.

Now shrink that interval once so that this distance is <δ for all sufficiently large N and 4|λ−λ′|<δ. If position i is nonordinary for λ and a *different* position j nonordinary for λ′, then (i−j)λ is within 4δ of an integer, a contradiction. Hence at least four positions are ordinary for both. This uses only the common observed triple. It makes no assumption about a near-node response on either list.

## The four shared positions fix the integer

Choose any four such positions i<j<k<l with gaps d=(j−i,k−j,l−k). For their entries x define

    r(x)=(x_i−x_j)(x_k−x_l)/[(x_i−x_k)(x_j−x_l)],
    ψ_d(λ)=log|sin(d₁α) sin(d₃α)/[sin((d₁+d₂)α) sin((d₂+d₃)α)]|.

Differences of cotangents give log|r(t)|=ψ_d(λ). The absolute value matters for the gaps 112 and 211. The derivative magnitudes are

    111        2π tan α,
    112,211    π |cot α−3 cot(3α)|,
    121        2π |cot α−3 cot(3α)|.

All are bounded away from zero here. As before, the observed differences give log|r(y)|=ψ_d(λ)+O(1/N) for either candidate. Thus |λ−λ′|=O(1/N), by the mean value theorem. The preceding triple estimate now gives distance O(1/N) to an integer for N(λ−λ′), and t_j−t′_j=O(1/N) for every shared ordinary position.

For the comparison express the same data in the first candidate's units,

    y*_j=L_{N+j}(λ)+e_j=U+V[L_{N+j}(λ′)+e′_j].

One ordinary pair of differences gives V=1+O(1/N), since a′=a(λ′) differs from a=a(λ) by O(1/N) and the leading cotangent differences are close and bounded away from zero. Hence any ordinary reading gives

    B=U+V L_g(λ′)−L_g(λ)=O(1/N²).

Use the **same four** corrected data z_j=(N+j)[y*_j−L_g(λ)] in both expansions. This proof can use the first candidate's calibration without giving it to the observer. The second candidate gives

    z_j/(V a′)=t′_j+(b′+c₂′ t′_j²)/(N a′)+NB/(V a′)
                    +(N+j)e′_j/a′+O(N⁻²).

Here jB/(V a′)=O(N⁻²). The first candidate gives the same formula without primes, with V=1 and B=0. The first variation of log|r| at four distinct ordinates t is the sum of the four divided differences with signs +,+,−,− in the order of r. It vanishes on **every quadratic polynomial in t**, including constants, as in [242](../242-trace/PLAN.md#which-part-of-the-bias-survives). Thus the signed errors are the only first-order contribution. Using the same lower bounds on ordinate differences gives, for either candidate,

    |log|r(z)|−ψ_d(λ)| ≤ M_d(λ)/(a N) + O(N⁻²),
    M_d=2 Σ 1/|sin(mα)|,   m=d₁,d₃,d₁+d₂,d₂+d₃ with multiplicity.

The Taylor remainder is uniform since all ordinary ordinates are bounded and separated. We predict strict bounds at λ₀ for all four gap patterns,

    2 M_d/(a |ψ_d′|) < .8.

By shrinking the fixed interval further, twice the maximum M_d divided by the product of the minimum a and the minimum derivative magnitude is <.85 for each pattern. Apply the mean value theorem to ψ_d once more. The two expansions of z give N|λ−λ′|<.9 eventually. Since that signed difference times N was within O(1/N) of an integer, the integer must be zero. Hence |λ−λ′|=O(1/N²).

## The last comparison, including zero noise

Choose any shared ordinary triple i<j<k. Its phases stay at least δ/2 from integers throughout the interval between the two candidates for large N. For the exact ratio R=(L_{N+i}−L_{N+j})/(L_{N+j}−L_{N+k}) the same expansions give

    ∂λ R=−π(N+i) sin((j−i)α) sin((k−i)α)
                         · csc²(π(N+i)λ)/sin((k−j)α) + O(1).

Indeed in the derivative of the quotient one may use the leading differences a(t_i−t_j)/N and their derivatives. Each value error is O(N⁻²), each derivative error O(N⁻¹), and the denominator has magnitude at least a constant times 1/N. This costs O(1) in the derivative of the quotient. In the leading triple formula only differentiating t_i gives a factor of order N.

The derivative consequently has constant sign with magnitude at least a fixed positive multiple of N. For each candidate the observed ratio differs from its exact one by O(N ε_N), since each difference before applying the scale is of order 1/N and the offset cancels. The mean value theorem now gives |λ−λ′|=O(ε_N), including equality at zero noise.

## Four genuine costs can be indistinguishable

Take any two interior targets λ_A,λ_B sufficiently near λ₀. They can be fixed and distinct. For a target λ_X use the coefficients at that target, writing L_X for L_g there. From [232](../232-subsequences/PLAN.md#the-cost-as-a-function-of-phase) the limiting cost at a near-node displacement z is

    H_X(z)=K/√[S₀²+A²(Δ/(z+β)−D)²].

In this formula A=‖B‖* is the response norm of 232. Both D and Δ are positive. Thus H_X(z)=L_X at the finite point z_X=Δ/(2D)−β. There H_X is strictly increasing. Take the compact interval J_X=[z_X−1/4,z_X+1/4]. We will check that Δ/(2D)>1/2 strictly at the center launch, hence also at both targets. This puts J_X strictly between the zero at −β and the maximum at Δ/D−β. In particular the entire interval avoids the pole of the ratio I_n/B_n.

For X=A,B take n_A=N, n_B=N+3, k_X=floor(n_X λ_X) and vary the actual crossing parameter as

    λ_{X,N}(w)=k_X/n_X+4w/(π n_X²),      w∈J_X.

An integer shift of k_X bounded independently of N also works. All these parameters correspond to actual launches in the interval for large N. At the special index n_X the scaled tangent (n_X/4)tan(π n_X λ_{X,N}) converges to w in C¹ with respect to w. By 232 the corresponding responses times (n_X/4)²/cos(π n_X λ_{X,N}) satisfy

    (n_X/4)² (B_{n_X}, I_{n_X})/cos(π n_X λ_{X,N})
      → (b₁ w+b₂, i₁ w+i₂)

uniformly on J_X, with coefficients at the target. This convergence holds in C¹. Indeed [239](../239-unwrap/PLAN.md#differentiating-the-wave-estimate) gives O(n_X⁻²) for the λ derivative of the O(n_X⁻³) remainder before scaling. The w derivative multiplies by O(n_X⁻²), and the cosine denominator stays separated from zero with bounded w derivative. All coefficient functions are smooth. Since b₁(w+β)>0 on J_X, B_{n_X} stays nonzero and the special cost converges in C¹ to H_X. The other three indices are ordinary.

Write L_j^X for the actual cost at N+j on this path and t_m^X=cot(mπλ_X) for m≠0, |m|≤4. In both lists

    N(L₁^X−L₂^X) → d_X=a(λ_X)(t₁^X−t₂^X)>0

in C¹. Indeed the two middle cotangents tend to t₁^A,t₂^A for the first list and to −t₂^B,−t₁^B for the second. Each ordinary cost has bounded λ derivative so its w derivative is O(1/N²).

Normalize each list by its own two middle entries to set those entries to 1,0,

    R_j^X(w)=(L_j^X−L₂^X)/(L₁^X−L₂^X).

The two regular endpoints R₃^A,R₀^B stay bounded. The other endpoints satisfy

    R₀^A(w)/N → (H_A(w)−L_A)/d_A,
    R₃^B(w)/N → (H_B(w)−L_B)/d_B

in C¹ on their respective intervals. Each limit has strictly positive derivative and opposite signs on its two faces. For each w_B∈J_B there is therefore a unique w_A∈J_A with R₀^A(w_A)=R₀^B(w_B) for sufficiently large N. The solution varies continuously with w_B by strict monotonicity. Now R₃^B(w_B)−R₃^A(w_A(w_B)) changes sign between the two endpoints of J_B. At an intermediate value the entire normalized lists coincide exactly.

This gives the same four measurements by leaving the first calibration at (0,1) and setting the second to

    V=(L₁^A−L₂^A)/(L₁^B−L₂^B),      U=L₂^A−V L₂^B.

Here V>0 and (U,V)→(L_A−d_A L_B/d_B,d_A/d_B). Choosing distinct targets arbitrarily close to λ₀ keeps this limit arbitrarily close to (0,1) while the separation of the two actual times tends to the fixed positive number 4π|λ_A−λ_B|. There are no errors, erasures or invented near-node readings in this argument.

For the second test set both targets to λ₀ with k_A=floor(Nλ₀), k_B=k_A+1. Then the calibration tends to (0,1) and N(λ_{B,N}−λ_{A,N})→1−3λ₀≠0. This allows a direct check of **what the fifth reading would add**. Normalize the new reading using the original two middle costs. It is ordinary on both paths, with limiting cotangent t₄ on A and t₁ on B, using t_m=cot(mπλ₀). Hence

    R₄^A−R₄^B → (t₄−t₂−2t₁)/(t₁−t₂)
              = [−1/sin(4πλ₀)−2t₁]/(t₁−t₂).

Predict that the right side exceeds .15. This check is separate from the general five-reading argument.

## Numerical checks and stress tests

The predictions above are asymptotic results conditional on the previous continuum certificates. The finite checks concern coefficient inequalities and algebra. They do not sample high-frequency PDE costs. Use independent rational implementations, exact fractions except for output intervals rounded outward at spacing 2⁻⁸⁰. Save interval records in `constants.csv` and comparisons with margins in `controls.csv`. Preserve every miss.

1. Take λ₀,β,D,Δ from [232](../232-subsequences/constants.csv) and sin α, cos α, a, the second root and pole from [236](../236-ordinal/constants.csv). Use 3.14<π<22/7. Check the interval (.387,.388), 5δ phase spacing for 1,…,4, positivity of a,D,Δ and Δ/(2D)>1/2. Check overlap of z_X and −β recalculated at λ₀ with the 236 bounds and separation of the entire proposed interval from the pole. Calculate 1−3λ₀ and the limiting normalized fifth difference. Test the strict sign and .15 bound.
2. Use double and triple angles and sin(4α)=2sin(2α)cos(2α). Verify signs of the sine factors, signs of the cross ratios and nonzero derivatives in all four gap patterns. Check each 2M_d/(a|ψ_d′|)<.8. As a noise stress test predict that multiplying these **upper endpoints** by two takes at least one above 1. This would show a limitation of this estimate at twice the noise, without implying ambiguity.
3. In `aliases.csv` build a synthetic check of the endpoint alignment and an extra-index challenge. Use N=4096 and 2²⁴, and all ordered pairs of cotangents v_A,v_B from {1/3,3/8}. Compute each list's t_m by t₁=v_X, t_{m+1}=(v_X t_m−1)/(v_X+t_m), and t_{−m}=−t_m. Set the ordinary entries to

       L_j^X=1/3 + (9/4) t_{j−s_X}^X/(N+j),       s_A=0, s_B=3,

   for 0≤j≤4 excluding s_X. Give the two special entries linear profiles L₀^A=1/3+w_A and L₃^B=1/3+2w_B. These offsets w_X in the synthetic test are measured from their profile centers. Solve for U,V from indices 1,2, then w_A,w_B from 0,3. Predict V>0, both |w_X|<1/4, exact affine agreement at all four positions, and disagreement in at least one raw entry at the same calibration. Predict the extra normalized difference R₄^A−R₄^B>.10 in every case. Keep the full values and calibration. If an endpoint cannot be aligned or a denominator vanishes record a miss.
4. A failure of ordinary spacing or of the differentiated bounds withdraws the dependent analytic conclusion. Failure of the .8 forecast still permits the five-reading bound if all four strict estimates are below one with a revised margin. An actual match with known calibration is not predicted. The synthetic endpoint profiles test the algebra only. The near-node response and the use of a genuine, finite return to L_g in the proof are indispensable to the four-cost conclusion.
