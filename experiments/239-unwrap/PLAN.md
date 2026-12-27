# 239 · Can two short groups of costs identify the time exactly?

[236](../236-ordinal/) recovered an event time with O(1/N) error from twelve costs at high frequencies. We predict that **two groups of twelve** give O(1/N²) error even without knowing the cost scale. With the actual family of waves known we will also test a stronger conclusion, local model identification with error proportional to the measurement error all the way to zero.

Use exactly the [232](../232-subsequences/) continuum family, including the order of limits. The launch velocity is i[(2+c) sin(x/4)+sin(x/2)]. Vary c in some sufficiently small closed neighborhood of zero. For each fixed parameter and integer n the measured quantity L_n is the limiting least peak times residual RMS budget for a winding below −2 with extra RMS allowed at n. Use it at all indices with B_n≠0. Allow arbitrary real numbers or erasures at B_n=0. T is the crossing time **before** the further change in the launch. The goal is to recover λ=T/(4π).

These are statements about ideal limiting costs. There is no proposed direct measurement of T from physical frequencies, and no algorithm for approximately measuring L_n by trying finitely many launches.

## Three predictions

Let s=floor(√N). Use the indices

    N,…,N+11      and      N+s,…,N+s+11.

Assume errors in each defined cost have magnitude at most ε_N≤1/N², possibly zero. The following statements concern sufficiently large N.

1. There is a direct estimator with uniform error O(1/N²) in λ. It uses the branch 0<λ<1/2, the sign of the leading cost coefficient, and the spacing of these indices. It does not require the numerical crossing time, ordinary cost, or amplitude as calibration. Its proof uses uniform asymptotics on the family.
2. No fixed finite number of **nonadaptive** indices in [N,2N], even chosen as functions of N, can guarantee error o(1/N²) throughout this family when ε_N=1/N². This also applies to estimators with full model knowledge.
3. Subject to a stronger derivative estimate, known model data give exact injectivity at ε_N=0 and minimax error of order ε_N for any positive ε_N≤1/N². This is an existence claim for estimation by the set of compatible parameters. It may require evaluating the exact cost map. That extra assertion will be kept separate.

Here minimax means worst error over both the allowed parameter interval and the allowed observations, minimized over estimators. Indices of the two-window method are in [N,2N] for large N. Constants may depend on the chosen small parameter interval and, in the lower bound, the maximum number of indices.

## A direct estimator

By [232](../232-subsequences/PLAN.md#why-varying-the-amplitude-is-legitimate) λ is a smooth local coordinate near c=0. Shrink the interval as needed. All the strict sign assumptions of 230–236 persist. In particular λ∈(.387,.388), and mλ stays a fixed positive distance from integers for 1≤m≤11. Fix δ>0 so those distances are all at least 3δ. Each group of twelve has at most one index at distance <δ from a node. At every other index, called ordinary here, the [236 expansion](../236-ordinal/PLAN.md#ordinary-indices) gives

    L_n=L_g+(a/n) cot(πnλ)+O(1/n²),      a>0.

The error is uniform since the smooth field derivatives are bounded over the compact parameter and time sets, the ordinary phases stay away from poles and all leading denominators stay bounded away from zero after the normalization of 230. The 232 continuity argument bounds L_g and a and bounds a away from zero.

At either starting index m=N,N+s, take the three disjoint groups of four. For each compute the 236 cross ratio using the observed values y₀,…,y₃ local to that group,

    r_j=(y₀−y₁)(y₂−y₃)/[(y₀−y₂)(y₁−y₃)],       j=0,4,8.

Use zero if any value is missing or the denominator vanishes. By 236 the median r across the three groups gives

    r=1/[4 cos²(πλ)] + O(1/N).
    u=√(4r−1),       E_m=acot(1/u)/π=λ+O(1/N),

where acot takes values in (0,π). Here r>1/4 uniformly for large N. In each good group the ratio of consecutive differences gives more information. Write θ=π(m+j)λ and α=πλ. Then

    R_j=(y₀−y₁)/(y₁−y₂)=sin(θ+2α)/sin θ+O(1/N)
                            =cos(2α)+cot θ sin(2α)+O(1/N).

This follows by scaling the differences by m/a, as for the cross ratio. Their leading terms have magnitudes at least sin α. Thus

    p_j=acot((2r R_j+2r−1)/u)/π − j E_m

is within O(1/N) **modulo one** of mλ, using cos(2α)=1/(2r)−1 and sin(2α)=u/(2r) up to O(1/N). Assign p_j=0 for missing inputs or a zero denominator. Reduce p_j modulo one to [0,1). Choose p_m from the three values minimizing the sum of its two circular distances to the others, with ties broken by lowest group index. If the bad one is chosen, each distance from it to the two good ones is no greater than the distance between the good ones, by comparison of the three sums. Thus p_m still differs from mλ by an integer plus O(1/N).

Restore the missing integers by rounding to nearest, breaking ties upward,

    v=p_{N+s}−p_N,
    E′=[v+round(s E_N−v)]/s,
    E″=[p_N+round(N E′−p_N)]/N.

Indeed s(E_N−λ)=O(N⁻¹ᐟ²), so the first rounding selects the integer with error O(1/N) before dividing by s. Now E′−λ=O(N⁻³ᐟ²) and N(E′−λ)=O(N⁻¹ᐟ²), so the last rounding selects the right integer as well. This gives **E″−λ=O(N⁻²)**. One cannot just multiply the initial E_N error by N and assume it stays below one half.

## Smooth scalar costs on the varying family

The lower and model-aware arguments need smoothness of the scalar factors. Dependence on a moving support need not be differentiable in the norm of the individual functionals. We instead examine their Gram matrix, the integrals of pairwise products of their representing functions.

Use the [221 Green identity](../221-adjoint/PLAN.md#characteristic-coordinates-and-greens-identity) in scaled coordinates on the fixed triangle h,k≥0, h+k≤1 with t=T(1−h−k), x=T(k−h). This uses D=1 and the scale T in place of D,λ in that study. For each response solve **exactly** the backward equation

    R_hk=T² A(u) R,      A(u)=1/16+Df(u),

where f(u)=(1−|u|²)u. Use the corner value and tangential edge derivatives of 221 with that scale. All field, event and edge data vary smoothly with the parameter. Integrating twice gives the prescribed corner and edge primitives plus a rectangular integral of T² A R. Its iterates are bounded in sup norm by C^j/(j!)² on the unit triangle. For the parameter derivative the same bound applies with an extra factor at most j+1 and an enlarged C, by differentiating one factor in each product. These estimates also hold at higher fixed orders with polynomial losses. Thus the exact solutions and their parameter derivatives are continuous and uniformly bounded. The integral equation gives the spatial regularity needed by Green's identity.

The response to p is (T/2) times the integral from −1 to 1 of the second trace component times p(Tz), with the trace on h=(1−z)/2, k=(1+z)/2. Since 2T<8π, changing variables in the RMS dual product gives **2π T** times the integral of the two trace components multiplied together. In particular the moving endpoints are the same for both responses. This proves smoothness of the Gram entries, including for the linear combinations B and I. It proves smoothness of their nondegenerate scalar projections and norms in 226, and hence of L_g and a. Here and below smooth dependence of the background on compact times is as in 199 and 232.

## A lower bound without differentiating the spectral error

Fix any list of at most M selected indices in [N,2N] before observing data, for a fixed positive M. In the parameter interval choose a subinterval of λ of length 1/N. For a given selected index the phase nλ traverses between one and two cycles. The fraction of this interval within distance 2δ′ of a node is at most 12δ′, by covering with at most three whole periods. Choose 0<δ′<1/(12M). The union bound gives a point where all selected phases are at least 2δ′ away from nodes. We may start in the interior of the parameter range so that a further λ interval of length 1/N² fits next to the point. All its selected phases stay at distance at least δ′ for sufficiently large N.

On that interval all selected costs are defined. The leading expression L_g+(a/n)cot(πnλ) has uniformly bounded derivative, and the absolute error in it is O(1/N²). Thus each selected cost ranges over an interval of length at most C₁/N² for a constant independent of the list. Divide each such coordinate range into at most 1+ceil(C₁) intervals of length at most 2/N². Take (1+ceil(C₁))^M+1 equally spaced λ values over the interval. Two response vectors must be in a common box. Their midpoint is admissible under errors 1/N² for either parameter, while their λ values differ by at least a fixed positive multiple of 1/N². This proves the second prediction. The same argument works for errors c₀/N² for any fixed c₀>0 with a changed packing constant.

## Stronger result using parameter derivatives

We give the details for the extra assertion separately. A dot now means differentiation in λ, holding physical coordinates fixed unless an evaluation point is specified. For n large, q=n/4, the two response expansions from 230 are

    B_n=b₁ sin(πnλ)/q+b₂ cos(πnλ)/q²+O(q⁻³),
    I_n=i₁ sin(πnλ)/q+i₂ cos(πnλ)/q²+O(q⁻³).

We need the derivatives of the two remainder functions to be O(q⁻²). This does not follow just from their sizes.

### Differentiating the wave estimate

Use the notation of [230](../230-resonance/PLAN.md#a-two-term-expansion) and write ζ=ζ₀+ζ₁+w, where ζ₁ is the explicit q⁻² correction in equation (1) there. Work on a fixed slightly longer compact time interval containing every T. With V the wave cone integral, put

    e=V[Aζ₀]−ζ₁+V[Aζ₁],       w=e+V[Aw].

At fixed t,x both e and its parameter derivative are O(q⁻³). Indeed the integrations by parts giving this bound use only uniformly bounded smooth coefficients and no λ-dependent phase before evaluating at the event. They apply term by term with the coefficient derivatives. More explicitly, in V[Aζ₀] the two spatial integrations give the leading endpoints, q⁻³ endpoint terms and a q⁻³ double integral. The oscillating part of the leading endpoints also has a q⁻³ representation by one time integration by parts. In V[Aζ₁] use one spatial integration by parts to get q⁻³ throughout. In all these representations one t or x derivative costs at most one factor of q, from a phase, or produces an endpoint value from an integral with smooth limits. Thus e_t,e_x=O(q⁻²). The original Volterra inequality gives w=O(q⁻³). Applying it to

    ẇ=ė+V[Ȧw+A ẇ]

gives ẇ=O(q⁻³). The two cone endpoint formulas now give w_t,w_x=O(q⁻²). Smooth dependence at each fixed frequency follows either by differentiating the integral equation or smooth dependence for the tangent system on compact time intervals.

In X_n use the evaluation at (T,0), where varying the evaluation time therefore costs at most O(q⁻²) in the remainder derivative. In Y_n,U_n use the differentiated-cone and conversion **integral** formulas in 230, with no derivative of w inside either. Moving the ray and the endpoint similarly costs O(q⁻²) in the derivative of terms containing w. For the remaining oscillatory terms from ζ₀,ζ₁ use the same integrations by parts as in 230. After subtracting the displayed leading terms each is q⁻³ times endpoint or integral expressions with smooth amplitudes and phases of the form q(2t−T) or ±qT. Their parameter derivatives cost at most one q. The boundary identities J(0)=J(T)=0, u(0)=1 and u(T,0)=0 along the ray hold for every reference in the family. This accounts for the boundary terms under differentiation. The smooth multipliers combining X,Y,U into B,I preserve the required derivative estimate.

### Uniform identification on the correct branch

On any fixed ordinary region divide the B,I expansions by sin(πnλ)/q. The two remainder terms are now O(1/n²) with derivatives O(1/n), since the derivative of the normalizing factor costs at most one extra n there. The normalized denominator stays bounded away from zero. Expanding the quotient and smooth cost once uses increments O(1/n) with derivatives O(1), so the error after differentiation is O(1/n). Hence

    L̇_n = L̇_g − π a csc²(πnλ) + O(1/n).

This gives an upper Lipschitz bound on any interval where all relevant phases are ordinary. In particular, in the lower-bound construction we can now take λ separation a fixed sufficiently small multiple of ε_N≤1/N² so that the two response vectors differ by at most 2ε_N everywhere selected. The midpoint proves a uniform lower bound of order ε_N for positive ε_N.

For the upper bound suppose two possible parameters explain the same observations within ε_N. The direct estimator puts them within O(1/N²) of each other, uniformly. Pick one of the ordinary groups of four for the first parameter in the first window. All its phases stay at least δ/2 from nodes on the whole interval between the two parameters, since the total change in each is O(1/N). Thus all four costs are defined there, so the arbitrary-observation rule at B_n=0 cannot help on this group.

Among three consecutive such phases the values of csc² differ by at least a fixed positive amount in range. Otherwise by compactness of the starting phase and parameter ranges there would be three distinct points modulo one with equal sine squared. Each value has at most two such preimages. Thus among the first three cost derivatives at the first parameter, some derivative has magnitude at least a fixed positive constant. On the small interval between parameters its leading expression changes by o(1), by continuity of L̇_g and a and the O(1/N) phase shifts. The O(1/n) remainder stays uniformly small. Consequently the same derivative is bounded away from zero with constant sign throughout. The mean value theorem bounds the parameter difference by a constant times the difference of that cost, at most a constant times 2ε_N. This proves the upper bound and exact injectivity in the error-free case.

The direct formulas alone still have a truncation error at zero observation error. Exact recovery in the last paragraph uses the constraints of the full model and an unspecified sufficiently small parameter neighborhood. No algorithm for evaluating the complete nonlinear inverse map is inferred.

## Tests and rejection

The arithmetic checks below will use two independent implementations. The prior calibration is explicit. We know the original time and response bounds from 183, 232 and 236. The estimator receives neither the time nor its narrow interval. We selected the **synthetic** rational angles near the known branch. The tests exercise the leading formula and integer ambiguities. They do not compute new costs for the actual nonlinear wave. There has been no numerical pilot of these windows.

1. In `constants.csv` use the sine and cosine of α, the coefficient a and the spacing from [236](../236-ordinal/constants.csv), and λ from [232](../232-subsequences/constants.csv). Verify the branch and separately recompute the minimum distance through 11. Predict it exceeds .05. Test a sharper leading derivative bound at the original parameter. For three ordinary points the two adjacent differences of sine squared have magnitudes sin α times |sin v| and |sin(v+2α)| for some v. At least one latter factor is ≥|sin(2α)|/2 by the sine subtraction formula. Thus the range of csc² is at least sin² α cos α. Predict the largest absolute leading derivative is bounded below by **more than 1**, using π a sin² α cos α/2. This concerns the leading expression alone.
2. For `trials.csv` take λ=31/80,37/96,8/21 and N=256,4096,53760,1048576. All are synthetic, potentially outside the unknown neighborhood. Check the distance bound through 11 exceeds .04 for each synthetic λ. At every nonnode use the surrogate

       y_n=1/3+3 cot(π nλ)/n + e (−1)^n/n²

   for e=0,1. If nodes occur at any sampled index, test both missing and replacement by 10⁶. Otherwise one trial per e suffices. Include the test at 53760 to exercise nodes at window starts. No proof of the uniform derivative result uses these mock observations.
3. Record the initial and refined estimates E_N,E′,E″ and both phase residues. In `controls.csv` check each integer step by testing s|E′−λ|<1/2 and N|E″−λ|<1/2. A pass in the second test alone does not certify the first. Predict both pass for every ordinary synthetic trial with N≥4096. Predict N²|E″−λ|<100 in these same trials. Keep every small-index failure. As a control try the direct last rounding using E_N in place of E′ and predict at least one failure of N times the final error <1/2 across the whole sweep.
4. Test a larger uncertainty using λ=31/80, N=s²+1 with s=320,1280. Compare the noise-free surrogate with that for λ′=λ+1/N. The first phases advance by just j/N modulo one, the second by (s+j)/N. All phases stay separated from nodes for large s since s is divisible by 80 and the base phases use multiples 1 to 12 of 31/80. Thus corresponding observations differ by O(N⁻³ᐟ²) by the cotangent derivative. Use the λ′ observations while scoring against λ. Predict that N s times the largest observation difference is below 1000 yet N|E″−λ|>1/2, while N²|E″−λ′|<100. This is a stress test of branch ambiguity for a synthetic law with the same constant offset and scale, not a lower bound with a variable L_g.

### Numerical conventions

Use exact rational arithmetic for the following deterministic approximations. Let π₋=3.14159265358979323846 and use π₋ and π₋+10⁻²⁰ to bracket π in the coefficient test as in 230. For the synthetic inputs reduce nλ to [−1/2,1/2) and evaluate the degree-32 sine and cosine Taylor sums at π₋ times this fraction. Use their quotient cosine over sine. Exact nodes are determined by rational divisibility first. Round the resulting y_n down at spacing 2⁻⁷². For the largest-frequency tests the input rounding is tiny compared with 1/N².

Use square roots rounded down to spacing 2⁻⁷² in the synthetic estimator. When r≤1/4 or u rounds to zero, use E_m=3/8 and p_m=0 as a fallback and flag the trial. For acot(t)/π use symmetry at negative t, namely 1 minus the value for |t|. For t≥0 use 1/2−atan(t)/π at t≤1 and atan(1/t)/π at t>1. Evaluate each atan(b)/π for 0≤b≤1 as

    (2/π₋) Σ_{j=0}^{35} (−1)^j z^(2j+1)/(2j+1),
    z=b/(1+sqrt(1+b²)).

Here z≤.415, so truncation of the alternating series costs less than 10⁻²⁷. Round each final acot fraction down at spacing 2⁻⁶⁰ before further use. Keep the phase and estimate arithmetic exact after that. Use only y₀,y₁,y₂ for R_j. Break ties in rounding and choosing the phase as stated above. The finite tests concern this specified arithmetic. The asymptotic theorem uses exact observations within the error limits and exact formulas, without a fixed numerical precision.

Record all rational values exactly except interval and control endpoints, which may be rounded out at spacing 2⁻⁸⁰. Require agreement of two implementations and keep all misses. Failure of the phase argument withdraws the direct result. The packing claim needs the smooth scalar analysis but no derivative of the spectral remainder. An error in the differentiated expansion withdraws only the stronger result. A numerical failure of an integer test indicates an alias or accuracy problem in that trial and cannot by itself decide the large-N theorem.
