# A candidate sharp constant for Gaussian recovery

Experimental proof for independent review · [Upper bound](TAIL_READING.md) · [Simpler lower bound](GAUSSIAN_COST.md) · [Moment lemma](MOMENT_MATRIX.md) · [Quadrature](gaussian_constant.py) · [Controls](cancel_check.py)

**Proposed result within this model.** For N independent readings of u=X+S, v=Y+bu with X standard normal independent of arbitrary (S,Y), |S|≤R, |Y|≤M for fixed positive R,M, let e(N) be the infimum over all estimators of the worst expected absolute error in b. We obtain

    lim (log N) e(N) = RM.

The disturbance law may depend on the hypothesis and N. Centering means E S=E Y=0 separately. The claim also holds with these two restrictions. The [score estimator](TAIL_READING.md) gives the upper bound. The [simple pair](GAUSSIAN_COST.md) already gives a lower constant RM/2 without any of the argument below. We give the extra steps separately since this is the part most in need of outside review. The limit concerns worst cases that can vary with N. It is unsuitable as a sample-size recommendation.

## Aim for a common observed law

Fix 0<c<λB<RM with 0<λ<R and 0<B<M. Let

    L=log N,     d=c/L,     p=L/√(log L),     K=floor(32L/log L),
    C=1+λ²,     τ²=(M−B)²/(16L).

As L grows, K/p→0. For sign σ use b=σd. Draw T with density w(y) proportional to sech(λy/(pd))ᵖ. Draw S conditional on T as described below. Draw an independent normal W of variance τ² and set

    Y=T+W−σdS,    so v=T+W+σdX.

All draws here are independent of X. Initially T,W are unbounded. They will be cut down after comparing the observed laws.

## Supply bounded conditional shifts

For each T=y seek moments of S through degree 2K+1 given by the derivatives at zero of

    Fᵧ(t)=exp(Ct²/(2p)) w(y+σdt)/w(y).

For complex t near zero choose the analytic branch continuous from zero. With q=λy/(pd), the log derivative is Ct/p−σλ tanh(q+σλt/p). The formal mean m is −σλ tanh q. The variance h² is (C−λ² sech² q)/p, between 1/p and C/p. The standardized series exp(−mt/h) Fᵧ(t/h) satisfies the [finite moment lemma](MOMENT_MATRIX.md) uniformly in y. Indeed tanh is bounded on the strip of imaginary part at most π/4 in absolute value. Its Taylor coefficients at real q are bounded by geometric powers by Cauchy's estimate. In the standardized log derivative the coefficient of degree r≥2 has an extra factor bounded by λ/h times (λ/(ph))ʳ. This is at most λ^(r+1) p^((1−r)/2).

Use that lemma to realize a conditional probability with

    |S|≤λ+5√(CK/p)<R

for sufficiently large N. The spectral choice is measurable and is reflected when y changes sign by symmetry of the moments. Equivalently choose it at positive y and reflect at negative y. Thus E S=0. The Gaussian W will remove any need to assume regularity of the conditional law in y.

## Compare characteristic functions before cutting

Let ξ,η be real frequencies for u,v. For |ξ|≤10√L the conditional mean of exp(iξS) differs from Fᵧ(iξ) by at most exp(−10L) for sufficiently large L, uniformly in y. On |t|=K both generating functions have modulus ≤exp(O(K)). This follows from bounded support for the actual law and the uniform log derivative bound for the formal series, since K/p→0. In particular the real part of cosh(q+σλt/p) stays positive throughout the disk for sufficiently large p. Cauchy's estimate on the matching Taylor expansions bounds the error by

    2 exp(O(K)) (10√L/K)^(2K+2) / (1−10√L/K).

Its log is at most (−32+o(1))L. Substitution for real t followed by analytic continuation to iξ gives

    ∫ w(y) exp(iηy) Fᵧ(iξ) dy
      = exp(−Cξ²/(2p)+σdξη) ŵ(η),

where ŵ uses the positive Fourier sign. The same uniform bound against w justifies continuation on the disk. The independent X gives the factor exp(−(ξ+σdη)²/2). Its cross term cancels. Thus the observed transform differs from the **same** function for both signs,

    exp(−[(1+C/p)ξ²+(d²+τ²)η²]/2) ŵ(η),

by at most exp(−10L) exp(−τ²η²/2) on this frequency range.

Outside it each actual transform is bounded by exp(−[(ξ+σdη)²+τ²η²]/2). Completing the square and integrating in η gives √(2π/(τ²+d²)) exp(−ξ²τ²/[2(τ²+d²)]), at most O(√L) exp(−ξ²/4) eventually. Both transforms are integrable. Fourier inversion bounds the uniform density difference by O(L exp(−10L)) including the high-frequency tail.

## Impose the height cap and compare whole samples

The probability of |T|>B is at most exp(−λB L/c+o(L)). Use sech q≤2 exp(−|q|), and bound the normalizing integral in q below by integrating on |q|≤1/p. The factor 2ᵖ contributes exp(o(L)). Also P(|W|>(M−B)/2)≤2 exp(−2L). Both probabilities are o(1/N). Outside the observation square [−L,L]² the total mass is o(1/N) by these bounds, |S|≤R and the Gaussian tail of X. Inside it the integrated density difference is o(1/N) by the uniform estimate. Hence the single-observation total variation distance is o(1/N).

Condition on |T|≤B and |W|≤(M−B)/2. This changes each law in total variation by at most the discarded probability. Centering and independence of X remain intact. Now |Y|≤B+(M−B)/2+dR≤M eventually. For N observations the total variation distance is at most N times the single distance, hence tends to zero. On the common mass the sum of the two errors is at least 2d. Thus liminf (log N) e(N)≥c. Let c approach RM by choosing λ and B arbitrarily close to their respective limits.

## Limits of the numerical evidence

At p=64, d=0.05, λ=0.5 the demo checks twelve frequency pairs using finite quadrature before cutting. Omitting the conditional correction gives a maximum gap around 0.042. Matching through degree nine makes those particular differences comparable to numerical precision. Agreement at finitely many frequencies cannot bound total variation. The separate control displays how slowly the sufficient support bound shrinks. These constants were chosen to simplify the proof. They do not describe a practical onset of the asymptotic regime.
