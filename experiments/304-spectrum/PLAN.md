# 304 · Can a small wrinkle fool the square detector?

Use the quadratic reference wave of [297](../297-square/) with any M≥2, and promise 1≤n≤M². This time the input goes around unevenly. Does the one-point test still work? Compare it with collecting all the matched power around the reference ring.

**Forecast.** For the one-point reading a smooth change of direction can reverse the decision even when its maximum angle tends to zero. Its worst-case tolerance in root mean square angle should fall as 1/√M with the constant derived below. Collecting the power should allow an angle budget independent of M, at the price of spatial coverage and a small raw power signal.

## What we measure

Let e(x)=exp(2πix). Measure position and time in turns and cycles respectively. The distortion g is real, smooth and periodic. Measure g in radians and absorb its mean in an irrelevant phase. Write r²=∫g² over a cycle after removing that mean. Keep the input and reference amplitudes calibrated. For |aₖ|=1 use

    b(t) = e(−nt) exp(−ig(t)),
    R(x,t) = Σ_{k=1}^M aₖ e(kx−k²t) / √M,
    C(x) = ∫ conj(b(t)) R(x,t) dt.

Measure each **complex time overlap** first, for example with the four interference powers in 297. Let dₖ=k²−n and c_d=∫ exp(ig(t))e(−dt) dt. Compare

    X = √M |C(0)| = |Σ aₖ c_{dₖ}|,        square if X>2/π,
    Y = M ∫ |C(x)|² dx = Σ |c_{dₖ}|²,     square if Y>1/2.

The second identity follows by spatial orthogonality. M equally spaced sites on the reference ring suffice for that power average since all mode differences have magnitude below M. Squaring the original R or its instantaneous product with conj(b) first would remove all input phase information. With g=0 both X and Y give the indicator of a square. Raw |C(0)| has gap 1/√M and the raw mean power has gap 1/M. A guarantee on the scaled quantities assumes correspondingly precise raw data.

## A uniform bound for the power

For r≤π/4,

    |c₀| ≥ ∫ cos g ≥ cos r.

Indeed x ↦ cos √x is strictly convex through π² since sin t/t decreases for 0<t<π. Its tangent at r² stays below −1 beyond π². Integrate this supporting line at x=g². Equality in the second inequality requires constant g². For continuous mean-zero g that forces g=0.

If n is a square, Y includes |c₀|². Otherwise Y≤1−|c₀|² by orthogonality of the selected modes and c₀. Thus the midpoint threshold works even at r=π/4. Below it we have an absolute tolerance of any amount strictly below cos²r−1/2 on Y.

The endpoint has no uniform margin. At n=1 try

    g(t) = a tanh(K sin(2πM²t)).

This function has zero mean and |g|≤a. Only multiples of M² appear in exp(ig) because of its period. The only measured frequency among those is zero. By bounded convergence Y tends to cos²a as K increases. At a=π/4 this approaches the threshold. Taking any a slightly above it defeats this decision rule for sufficiently large K.

## A shrinking tolerance for one point

Write Z(t)=Σ aₖ e(−dₖt). Cauchy–Schwarz bounds the change in X from its undistorted value by √M r. For a sharp constant consider r≤c/√M with c fixed. Then uniformly in n,g and the reference phases

    ∫ Z exp(ig) = ∫ Z + i∫ Zg + o(1).

Here are two estimates proving this and bounding the linear term.

* We have ∫|Z|⁴ ≤ M²(1+8H_M) with H_M=Σ_{j=1}^M 1/j. Expanding the integral counts at most the solutions of j²−k²=l²−m² among indices 1 through M. Equality to zero contributes M². For positive differences write j−k=ua, l−m=ub for coprime a,b. Then j+k=vb, l+m=va. At h=max(a,b) there are at most 2h choices of a,b, at most M/h of u and at most 2M/h of v. Negative differences give the same bound. Since |exp(iy)−1−iy|≤min(y²/2,2|y|)≤|y|^(3/2), Hölder bounds the integrated remainder by M^(1/2)(1+8H_M)^(1/4) r^(3/2), tending to zero.
* Rotate ∫Zg to be real. Since g is real only the real part of the rotated Z enters. The integral of its square is at most (M+J)/2, where J counts ordered pairs j,k with j²+k²=2n. This follows by expanding the real part squared. We have J=O(M^(2/3)) uniformly. Order the J lattice points in the positive quadrant by their first coordinate. The consecutive chord slopes are strictly decreasing by strict concavity. Thus the integer displacement vectors are distinct. Their total length in the sum of absolute coordinates is ≤2M by monotonicity. At most h² have length ≤h and at most 2M/h have greater length. Take h=⌈M^(1/3)⌉. Cauchy–Schwarz now gives |∫Zg|≤r√((M+J)/2).

Consequently for every fixed c<√2(1−2/π), X works uniformly for r≤c/√M at all sufficiently large M. The square's initial clearance 1−2/π is the smaller of the two.

## Try to reverse the decisions

Keep all aₖ=1. Try n=1 and n=2, writing Z=V−iW with V,W real. The nonzero dₖ are distinct even in absolute value in each case. Hence ∫W²=(M−1)/2 at one and M/2 at two. Use a smooth phase

    g(t) = σ a W(t) / [ M (1+W(t)²/M^(3/2)) ],
    σ = −1 at n=1,     σ = +1 at n=2,     a>0.

It is odd, with r≤a/√(2M) and maximum absolute value ≤a/(2M^(1/4)). The Vg integral vanishes. The difference between ∫Wg and σ(a/M)∫W² has magnitude at most a∫W⁴/M^(5/2), tending to zero by the fourth-moment bound. Thus X tends to |1−a/2| at one and a/2 at two.

Taking a just above 2(1−2/π) proves sharpness of the **asymptotic** RMS constant for the 297 threshold. For a=2 both decisions eventually reverse. The same preparations have uniformly small angular errors and Y approaches the correct labels. These perturbations depend on the reference and the input. They can turn rapidly and need not preserve monotonicity.

## What if turning speed is controlled?

Let B²=∫(g′/(2π))². Integrating the Fourier coefficients of exp(ig) by parts and using orthogonality gives Σ d² |c_d|² ≤ B². The nonzero dₖ use distinct integers and Σ_{d≠0} 1/d²≤4 by comparison with an integral. Cauchy–Schwarz bounds the magnitude of their combined contribution to X by 2B. Also r≤B by the Fourier expansion of the mean-zero phase, and |c₀|≥1−r²/2 from cos y≥1−y²/2. At B≤1/6 the total error is at most 1/3+1/72, smaller than 1−2/π. Hence one coherent reading has a uniform guarantee with this stronger prior.

## Tests before scoring

Use exact quadratic frequencies, all reference phases aligned. Use N equally spaced **midpoints** t=(j+1/2)/N over a cycle. This is a sampled instrument. For N>2M² the unperturbed time modes, their differences used here and the fourth moment of Z have the needed orthogonality. Distortion can create additional harmonics. Compare two sample counts separately. No finite sample comparison proves the continuous limits.

1. In `contrasts.csv` take M=4,8,16,32,64 and n=1,2. For each use N=4M² and 8M². Use the signed perturbations above with a=1/2,1,2, plus g=0 and g=sin(2πt)/6. Save maximum and RMS phase size, X,Y and both decisions. Predict all Y decisions correct, and all X decisions correct for zero, sine and a=1/2. At a=2 predict both X decisions reversed from M=32 onward. At a=1 predict a miss at one and correct rejection of two for M=64. These finite cutoffs are guesses.
2. Require that doubling N changes X and Y by less than .01 each for M≥16, testing all ten settings per size. Keep the smaller sizes as controls. For the signed perturbations check the sampled maximum and RMS bounds. Check the Y bound from the measured RMS wherever it applies.
3. In `thresholds.csv` try the high-frequency tanh example at M=4, n=1, N=16M², K=2,16 and a=π/4 plus −.01,0,.01. Predict exactly one failure for Y, at the largest K and a. Check that the measured Y equals the squared magnitude of the sample mean of exp(ig). As a control require X²=Y in these six settings.

Use standard Python in `spectrum.py` to measure the time coefficients and recombine them at M spatial positions. Use an independent `check.py` with a different phase evaluation, direct coherent sum at one position and incoherent sum of squared coefficient lengths. Require 10⁻⁸ absolute agreement or better on recorded quantities. Flag any decision within 10⁻⁸ of its threshold as unresolved unless settled analytically. Keep every failed prediction. Compare the complete measurement costs with the supplied pure signal test and with ordinary integer arithmetic. No numerical pilot.
